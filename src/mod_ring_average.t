!> Ring average beside a polar axis (Zhang et al. 2019, J. Comput. Phys. 376, 276,
!> doi:10.1016/j.jcp.2018.08.020).
!>
!> Near a polar axis the cells are narrow in phi. The ring average replaces the cells of
!> each row beside the axis by chunks of N_c cells in phi, so that the time-step limits
!> can be set by the chunk width N_c*ds_phi instead of the cell width.
!>
!> Chunks never cross a block: N_c divides the block's size in phi, so the averaging
!> needs no communication. Rows count from each pole and stop one short of the block's
!> size normal to the axis, so every face the averaging touches lies inside the block
!> on the pole.
!>
!> Geometry: the axis is found from poleB. Spherical runs have theta = 0 or pi (dimension
!> 2); polar and cylindrical runs have r = 0 (dimension 1). Phi must be a resolved
!> dimension.
!>
!> Parameters, in &ring_average_list:
!>   ring_average            master switch (default .false.)
!>   ring_average_chunks     'auto' (default): Zhang et al. eq. 8, the largest divisor N_c
!>                           of the block's phi size with (2m-1)*N_c*dphi/2 <= 1 in row m;
!>                           'block': the block's phi size in ring_average_rows rows;
!>                           'halving': ring_average_ring1 cells in row 1, halved each row
!>   ring_average_rows       rows for 'block' (default 4)
!>   ring_average_ring1      cells per chunk in row 1 for 'halving' (no default)
!>   ring_average_energy     'total' (default) or 'pressure': what the fluid average keeps
!>   ring_average_fourier    remove the m = 0, 1 parts of the fluxes first (default .true.)
!>   ring_average_sts        chunk-scale conduction in super time stepping (default .true.)
!>   ring_average_sts_limit  state for the conduction limit, 'mean' (default) or 'cell'
!>   ring_average_afix       field-loop damping on the axis, eq. 14 (default 0.5)
!>   ring_average_courant    the Courant step from the chunk width in phi (default .true.)
!>   ring_average_rec        profile within each chunk after the average, 'flat' (default)
!>                           or 'linear' (Zhang et al. section 2.1, the cells rewritten);
!>                           with 'linear' the STS average keeps T uniform over each chunk,
!>                           not the internal energy, so p takes the relative slope of rho
!>   ring_average_ct_rec     the same for the face fluxes under CT (default 'flat')
!>   ring_average_limiter    slope of the linear profile over the chunk means, 'vanleer'
!>                           (default), 'minmod' or 'mc'
module mod_ring_average
  use mod_global_parameters, only: std_len
  implicit none
  private

  logical, public          :: ring_average = .false.
  character(len=std_len), public :: ring_average_chunks = 'auto'
  integer, public          :: ring_average_rows = 4
  integer, public          :: ring_average_ring1 = 0
  character(len=std_len), public :: ring_average_energy = 'total'
  logical, public          :: ring_average_fourier = .true.
  logical, public          :: ring_average_sts = .true.
  character(len=std_len), public :: ring_average_sts_limit = 'mean'
  double precision, public :: ring_average_afix = 0.5d0
  !> The Courant step from the chunk width in phi in the averaged rows (eq. 7 of the paper)
  logical, public          :: ring_average_courant = .true.
  character(len=std_len), public :: ring_average_rec = 'flat'
  character(len=std_len), public :: ring_average_ct_rec = 'flat'
  character(len=std_len), public :: ring_average_limiter = 'vanleer'
  !> Whether a reconstruction pass follows each average: the caller fills the ghost cells
  !> between ring_average_fluid and ring_average_reconstruct
  logical, public          :: ring_average_linear = .false.
  !> Chunks that ring_average_reconstruct left flat because a cell's pressure came out
  !> zero or negative, summed over the run on every process
  integer, public          :: ra_flat_fallbacks = 0
  !> ring_average_limiter as a number: 1 van Leer, 2 minmod, 3 MC
  integer :: ra_limiter = 1
  !> Whether the STS average makes T uniform over each chunk (ring_average_rec = 'linear')
  !> rather than the internal energy
  logical :: ra_sts_temperature = .false.
  !> For tests only, set from a setup's code, not the par file: the conduction limit from
  !> the chunk width as with ring_average_sts, but cell-scale gradients in phi and no
  !> average after each cycle, the control that should be unstable
  logical, public          :: ra_sts_control = .false.

  !> Dimension normal to the axis along which rows are counted, the phi dimension, and
  !> the dimension along the axis (0 if there is none, as in 2-D polar)
  integer, public :: ra_dim_row = 0, ra_dim_phi = 0, ra_dim_along = 0
  !> Cells per chunk by row from the pole and by AMR level; 1 beyond the averaged rows
  integer, allocatable, public :: ra_csize(:,:)
  !> Averaged rows by AMR level
  integer, allocatable, public :: ra_rows(:)
  !> Ring sums by global index along the axis (cells from 1, faces between them from 0),
  !> row, pole and quantity, after ring_average_sums_end; and the AMR level of the blocks
  !> on the poles
  double precision, allocatable, public :: ra_sum(:,:,:,:)
  integer, public :: ra_pole_level = 0
  !> Whether the current call of ring_average_fluid applies the field-loop damping
  logical :: ra_damping = .false.

  public :: ring_average_init
  public :: ring_average_block_on_pole
  public :: ring_average_row_index
  public :: ring_average_sums_begin
  public :: ring_average_sums_add
  public :: ring_average_sums_end
  public :: ring_average_fluid
  public :: ring_average_chunk_width
  public :: ring_average_conduction_factor
  public :: ring_average_chunk_mean
  public :: ring_average_reconstruct
  public :: ring_average_slope

contains

  !> Read &ring_average_list from the par files.
  subroutine ring_average_params_read(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    namelist /ring_average_list/ ring_average, ring_average_chunks, ring_average_rows, &
      ring_average_ring1, ring_average_energy, ring_average_fourier, ring_average_sts, &
      ring_average_sts_limit, ring_average_afix, ring_average_courant, ring_average_rec, &
      ring_average_ct_rec, ring_average_limiter

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status="old")
       read(unitpar, ring_average_list, end=111)
111    close(unitpar)
    end do

  end subroutine ring_average_params_read

  !> Read the parameters, check them against the grid, build the layout of every AMR
  !> level and print it. Called once the grid is known (initialize_amrvac).
  subroutine ring_average_init()
    use mod_global_parameters
    use mod_geometry, only: coordinate, spherical, cylindrical
    use mod_comm_lib, only: mpistop
    use mod_supertimestepping, only: sts_after_cycle, sts_before_cycles
    use mod_physics, only: phys_ct_axis_one_er

    integer          :: bnx(ndim), dnx(ndim), level, row_cap, m, nc
    double precision :: xmin(ndim), xmax(ndim), dphi1, dphi, ratio
    character(len=12) :: word
    logical          :: wide

    call ring_average_params_read(par_files)
    if(.not.ring_average) return

    ! The axis and the phi direction
    if(phi_ < 1 .or. phi_ > ndim) call mpistop( &
      "ring_average needs phi as a resolved dimension")
    ra_dim_phi = phi_
    if(any(poleB(:,2)) .and. coordinate == spherical) then
      ra_dim_row = 2
      ra_dim_along = 1
    else if(poleB(1,1) .and. coordinate == cylindrical) then
      ra_dim_row = 1
      ra_dim_along = 0
      if(ndim == 3) ra_dim_along = 6 - ra_dim_row - ra_dim_phi
    else
      call mpistop("ring_average needs a polar axis (a 'pole' boundary)")
    end if

    ^D&bnx(^D)=block_nx^D;
    ^D&dnx(^D)=domain_nx^D;

    ! With one block normal to the axis both poles of a spherical run would share it.
    if(coordinate == spherical .and. dnx(ra_dim_row)/bnx(ra_dim_row) < 2) call mpistop( &
      "ring_average needs at least two blocks in theta at the base level")
    ! Rows stop one short of the block, so the outer face of the last row is inside it.
    row_cap = bnx(ra_dim_row) - 1
    if(row_cap < 1) call mpistop("ring_average needs blocks of at least 2 cells normal to the axis")
    ! Eq. 8 is written for a uniform spacing normal to the axis.
    if(stretched_dim(ra_dim_row) .and. trim(ring_average_chunks) == 'auto') call mpistop( &
      "ring_average_chunks = 'auto' needs a uniform grid normal to the axis")

    ! The field average under CT is written for theta poles of a 3-D spherical grid.
    if(stagger_grid .and. (coordinate /= spherical .or. ndim /= 3)) call mpistop( &
      "ring_average under CT (staggered field) needs a 3-D spherical grid")
    ! The Fourier step needs the whole ring.
    if(stagger_grid .and. ring_average_fourier) then
      if(abs(xmax_phi() - xmin_phi() - 2.d0*dpi) > 1.d-10) call mpistop( &
        "ring_average_fourier needs phi over the whole circle")
    end if

    select case(trim(ring_average_energy))
    case('total', 'pressure')
    case default
      call mpistop("ring_average_energy must be 'total' or 'pressure'")
    end select
    select case(trim(ring_average_sts_limit))
    case('mean', 'cell')
    case default
      call mpistop("ring_average_sts_limit must be 'mean' or 'cell'")
    end select
    if(ring_average_afix < 0.d0) call mpistop("ring_average_afix must not be negative")
    select case(trim(ring_average_rec))
    case('flat', 'linear')
    case default
      call mpistop("ring_average_rec must be 'flat' or 'linear'")
    end select
    select case(trim(ring_average_ct_rec))
    case('flat')
    case('linear')
      if(.not.stagger_grid) call mpistop("ring_average_ct_rec = 'linear' needs CT")
    case default
      call mpistop("ring_average_ct_rec must be 'flat' or 'linear'")
    end select
    select case(trim(ring_average_limiter))
    case('vanleer')
      ra_limiter = 1
    case('minmod')
      ra_limiter = 2
    case('mc')
      ra_limiter = 3
    case default
      call mpistop("ring_average_limiter must be 'vanleer', 'minmod' or 'mc'")
    end select
    ring_average_linear = trim(ring_average_rec) == 'linear' .or. &
      trim(ring_average_ct_rec) == 'linear'
    ! The profile keeps each chunk's sum only if its cells have one volume, and the means
    ! of the neighbouring chunks come from the ghost cells along phi.
    if(ring_average_linear) then
      if(stretched_dim(ra_dim_phi)) call mpistop( &
        "ring_average_rec or _ct_rec = 'linear' needs a uniform grid in phi")
      if(.not.periodB(ra_dim_phi)) call mpistop( &
        "ring_average_rec or _ct_rec = 'linear' needs phi periodic")
    end if
    ! The damping is one E_r on the axis for the whole ring; with ct_axis_er = 'none'
    ! the axis edges keep their own E_r.
    if(stagger_grid .and. ring_average_afix > 0.d0 .and. .not.phys_ct_axis_one_er) &
      call mpistop("ring_average_afix > 0 needs ct_axis_er = 'zero' or 'mean'")

    ! The thermal energy of each chunk averaged after every cycle of super time stepping
    if(ring_average_sts) sts_after_cycle => ring_average_sts_cycle
    ! With rho linear within a chunk, a uniform internal energy would leave T = p/rho as a
    ! sawtooth, and the conduction's gradient across a chunk edge, taken between the two
    ! end cells over N_c cells, assumes T uniform over each chunk. So T is made uniform,
    ! from before the first cycle on.
    ra_sts_temperature = ring_average_sts .and. trim(ring_average_rec) == 'linear'
    if(ra_sts_temperature) sts_before_cycles => ring_average_sts_before

    allocate(ra_csize(row_cap, refine_max_level), ra_rows(refine_max_level))
    ra_csize = 1
    ra_rows = 0
    ^D&xmin(^D)=xprobmin^D;
    ^D&xmax(^D)=xprobmax^D;
    ! The cell width in phi at the base level, in radians
    dphi1 = (xmax(ra_dim_phi) - xmin(ra_dim_phi))/dble(dnx(ra_dim_phi))

    do level = 1, refine_max_level
      dphi = dphi1/2.d0**(level-1)
      select case(trim(ring_average_chunks))
      case('auto')
        do m = 1, row_cap
          ! The largest divisor of the block's phi size within eq. 8
          do nc = bnx(ra_dim_phi), 1, -1
            if(mod(bnx(ra_dim_phi), nc) /= 0) cycle
            if(dble(2*m-1)*dble(nc)*dphi/2.d0 <= 1.d0) exit
          end do
          if(nc < 2) exit
          ra_csize(m, level) = nc
        end do
      case('block')
        if(ring_average_rows < 1 .or. ring_average_rows > row_cap) then
          write(word,'(i0)') row_cap
          call mpistop("ring_average_rows must be from 1 to "//trim(word)// &
            " (the block's cells normal to the axis less one)")
        end if
        ra_csize(1:ring_average_rows, level) = bnx(ra_dim_phi)
      case('halving')
        nc = ring_average_ring1
        if(nc < 2 .or. iand(nc, nc-1) /= 0 .or. mod(bnx(ra_dim_phi), max(nc,1)) /= 0) &
          call mpistop("ring_average_ring1 must be a power of 2, at least 2, that "// &
          "divides the block's phi size")
        do m = 1, row_cap
          if(nc < 2) exit
          ra_csize(m, level) = nc
          nc = nc/2
        end do
      case default
        call mpistop("ring_average_chunks must be 'auto', 'block' or 'halving'")
      end select
      ra_rows(level) = count(ra_csize(:, level) > 1)
    end do

    if(mype == 0) then
      write(unitterm,'(a)') ' Ring average (&ring_average_list):'
      write(unitterm,'(a,a,a,i0,a,i0)') '   chunks = ', trim(ring_average_chunks), &
        ', rows = ', ring_average_rows, ', ring1 = ', ring_average_ring1
      write(unitterm,'(a,a,a,l1,a,l1,a,a)') '   energy = ', trim(ring_average_energy), &
        ', fourier = ', ring_average_fourier, ', sts = ', ring_average_sts, &
        ', sts_limit = ', trim(ring_average_sts_limit)
      write(unitterm,'(a,es10.3,a,l1)') '   afix = ', ring_average_afix, &
        ', courant = ', ring_average_courant
      write(unitterm,'(a,a,a,a,a,a,a,l1)') '   rec = ', trim(ring_average_rec), &
        ', ct_rec = ', trim(ring_average_ct_rec), ', limiter = ', trim(ring_average_limiter), &
        ', sts T uniform over chunks = ', ra_sts_temperature
      write(unitterm,'(a,i0,a,i0,a,i0)') '   axis normal to dimension ', ra_dim_row, &
        ', phi dimension ', ra_dim_phi, ', rows at most ', row_cap
      wide = .false.
      do level = 1, refine_max_level
        dphi = dphi1/2.d0**(level-1)
        write(unitterm,'(a,i0,a,i0,a,*(1x,i0))') '   level ', level, ': ', ra_rows(level), &
          ' rows, cells per chunk', ra_csize(1:ra_rows(level), level)
        write(unitterm,'(a,*(1x,f5.2))') '     eq. 8 ratio', &
          (dble(2*m-1)*dble(ra_csize(m, level))*dphi/2.d0, m = 1, ra_rows(level))
        do m = 1, ra_rows(level)
          ratio = dble(2*m-1)*dble(ra_csize(m, level))*dphi/2.d0
          if(ratio > 1.d0) wide = .true.
        end do
      end do
      if(wide) write(unitterm,'(a)') '   warning: some chunks are wider in phi than '// &
        'their cells are normal to the axis (eq. 8 ratio above 1)'
    end if

  contains

    double precision function xmin_phi()
      double precision :: xm(ndim)
      ^D&xm(^D)=xprobmin^D;
      xmin_phi = xm(ra_dim_phi)
    end function xmin_phi

    double precision function xmax_phi()
      double precision :: xm(ndim)
      ^D&xm(^D)=xprobmax^D;
      xmax_phi = xm(ra_dim_phi)
    end function xmax_phi

  end subroutine ring_average_init

  !> Whether a block touches a pole: pole 1 is theta = 0 (spherical) or r = 0
  !> (polar, cylindrical), pole 2 is theta = pi.
  logical function ring_average_block_on_pole(igrid, pole)
    use mod_global_parameters

    integer, intent(in) :: igrid, pole
    integer             :: ig(ndim), ngl(ndim), level

    level = node(plevel_,igrid)
    ^D&ig(^D)=node(pig^D_,igrid);
    ^D&ngl(^D)=ng^D(level);
    if(pole == 1) then
      ring_average_block_on_pole = poleB(1,ra_dim_row) .and. ig(ra_dim_row) == 1
    else
      ring_average_block_on_pole = poleB(2,ra_dim_row) .and. ig(ra_dim_row) == ngl(ra_dim_row)
    end if

  end function ring_average_block_on_pole

  !> Index normal to the axis of row m (1 beside the axis) of a block on a pole.
  integer function ring_average_row_index(pole, m)
    use mod_global_parameters

    integer, intent(in) :: pole, m
    integer             :: lo(ndim), hi(ndim)

    ^D&lo(^D)=ixMlo^D;
    ^D&hi(^D)=ixMhi^D;
    if(pole == 1) then
      ring_average_row_index = lo(ra_dim_row) + m - 1
    else
      ring_average_row_index = hi(ra_dim_row) - m + 1
    end if

  end function ring_average_row_index

  !> The AMR level of the blocks on the poles, which must be one level: the ring sums
  !> need whole rings, and the linear profile needs the neighbours along phi of each block
  !> at its own level, so that their ghost cells hold chunk means.
  integer function ring_average_pole_level()
    use mod_global_parameters
    use mod_comm_lib, only: mpistop

    integer :: iigrid, igrid, pole, levels(2)

    ! levels(1) is the highest level on a pole, levels(2) minus the lowest.
    levels = -huge(1)
    do iigrid = 1, igridstail_active; igrid = igrids_active(iigrid);
      do pole = 1, 2
        if(.not.ring_average_block_on_pole(igrid, pole)) cycle
        levels(1) = max(levels(1), node(plevel_,igrid))
        levels(2) = max(levels(2), -node(plevel_,igrid))
      end do
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE, levels, 2, MPI_INTEGER, MPI_MAX, icomm, ierrmpi)
    if(levels(1) /= -levels(2)) call mpistop( &
      "ring_average: ring sums need every block on a pole at one AMR level")
    ring_average_pole_level = levels(1)

  end function ring_average_pole_level

  !> Start ring sums of nq quantities: find the AMR level of the blocks on the poles
  !> and zero ra_sum.
  subroutine ring_average_sums_begin(nq)
    use mod_global_parameters

    integer, intent(in) :: nq
    integer             :: n_along, ngl(ndim), bnx(ndim)

    ra_pole_level = ring_average_pole_level()

    n_along = 1
    ^D&ngl(^D)=ng^D(ra_pole_level);
    ^D&bnx(^D)=block_nx^D;
    if(ra_dim_along > 0) n_along = ngl(ra_dim_along)*bnx(ra_dim_along)

    if(allocated(ra_sum)) deallocate(ra_sum)
    allocate(ra_sum(0:n_along, max(ra_rows(ra_pole_level),1), 2, nq))
    ra_sum = 0.d0

  end subroutine ring_average_sums_begin

  !> Add q, over the averaged cells of one block, to the ring of each cell. Not thread
  !> safe: call it outside OpenMP loops over blocks, or in a critical section.
  subroutine ring_average_sums_add(igrid, ixI^L, q, nq)
    use mod_global_parameters

    integer, intent(in)          :: igrid, ixI^L, nq
    double precision, intent(in) :: q(ixI^S,1:nq)
    integer :: pole, m, ia, ix^D, ixv(ndim), lo(ndim), ig(ndim), bnx(ndim), nrows

    nrows = ra_rows(node(plevel_,igrid))
    if(nrows == 0) return
    ^D&lo(^D)=ixMlo^D;
    ^D&ig(^D)=node(pig^D_,igrid);
    ^D&bnx(^D)=block_nx^D;
    do pole = 1, 2
      if(.not.ring_average_block_on_pole(igrid, pole)) cycle
      {do ix^DB=ixMlo^DB,ixMhi^DB\}
        ^D&ixv(^D)=ix^D;
        if(pole == 1) then
          m = ixv(ra_dim_row) - ring_average_row_index(1, 1) + 1
        else
          m = ring_average_row_index(2, 1) - ixv(ra_dim_row) + 1
        end if
        if(m > nrows) cycle
        ia = 1
        if(ra_dim_along > 0) ia = (ig(ra_dim_along)-1)*bnx(ra_dim_along) &
          + ixv(ra_dim_along) - lo(ra_dim_along) + 1
        ra_sum(ia, m, pole, 1:nq) = ra_sum(ia, m, pole, 1:nq) + q(ix^D, 1:nq)
      {end do\}
    end do

  end subroutine ring_average_sums_add

  !> Complete the ring sums over all processes.
  subroutine ring_average_sums_end()
    use mod_global_parameters

    call MPI_ALLREDUCE(MPI_IN_PLACE, ra_sum, size(ra_sum), MPI_DOUBLE_PRECISION, MPI_SUM, &
      icomm, ierrmpi)

  end subroutine ring_average_sums_end

  !> Average the fluid, and under CT the face field, over every chunk of the blocks on a
  !> pole: called after each stage, before the ghost cells are filled, and once before
  !> the main loop. Every flux variable is averaged by volume, except the energy and,
  !> under CT (stagger_grid), the magnetic field, which the faces carry
  !> (ring_average_field_block). The pressure is then made uniform over the chunk while
  !> each cell keeps its own magnetic energy: with ring_average_energy = 'total' its
  !> value keeps the sum of V e of the chunk, so the magnetic energy the field average
  !> removes becomes heat; with 'pressure' it is the volume mean of p. After a stage
  !> (stage present and true) the field-loop damping (ring_average_afix) comes first.
  subroutine ring_average_fluid(psb, stage)
    use mod_global_parameters

    type(state), target :: psb(max_blocks)
    logical, intent(in), optional :: stage
    integer             :: iigrid, igrid

    ra_damping = .false.
    if(present(stage)) ra_damping = stage .and. stagger_grid .and. ring_average_afix > 0.d0

    ! The m = 0, 1 parts of the face fluxes, and the mean phi flux of row 1 for the
    ! damping, need sums around whole rings.
    if(stagger_grid .and. (ring_average_fourier .or. ra_damping)) &
      call ring_average_field_sums(psb)

    do iigrid = 1, igridstail_active; igrid = igrids_active(iigrid);
      if(ra_rows(node(plevel_,igrid)) == 0) cycle
      if(.not.(ring_average_block_on_pole(igrid, 1) .or. &
               ring_average_block_on_pole(igrid, 2))) cycle
      block => psb(igrid)
      call ring_average_fluid_block(igrid, psb(igrid))
    end do

  end subroutine ring_average_fluid

  !> The fluid average of one block on a pole.
  subroutine ring_average_fluid_block(igrid, s)
    use mod_global_parameters
    use mod_physics, only: phys_to_primitive
    use mod_variables, only: iw_e, iw_mag

    integer, intent(in) :: igrid
    type(state)         :: s
    double precision    :: wprim(ixG^T,1:nw), slope(ixG^T), e0(ixG^T)
    double precision, allocatable :: sum_v(:), sum_w(:,:), sum_p(:), sum_e(:), &
      sum_e0(:), sum_slope(:)
    integer             :: chunk(ixG^T)
    ! Cells whose energy is set here: the chunks, and under CT also the row beyond the
    ! last averaged row, whose phi faces the field average changes.
    logical             :: touched(ixG^T)
    logical             :: averaged(nw)
    integer :: level, nrows, pole, m, nc, n_along, n_chunks, c, iw, ix^D
    integer :: ixv(ndim), lo(ndim), hi(ndim), bnx(ndim)
    double precision :: p_chunk

    level = node(plevel_,igrid)
    nrows = ra_rows(level)
    ^D&lo(^D)=ixMlo^D;
    ^D&hi(^D)=ixMhi^D;
    ^D&bnx(^D)=block_nx^D;
    n_along = 1
    if(ra_dim_along > 0) n_along = bnx(ra_dim_along)

    ! The chunk of each cell; 0 outside the averaged rows
    call ring_average_chunk_map(igrid, chunk, n_chunks)

    touched = chunk > 0
    if(stagger_grid) then
      do pole = 1, 2
        if(.not.ring_average_block_on_pole(igrid, pole)) cycle
        {do ix^DB=ixMlo^DB,ixMhi^DB\}
          ^D&ixv(^D)=ix^D;
          if(ixv(ra_dim_row) == ring_average_row_index(pole, nrows+1)) touched(ix^D) = .true.
        {end do\}
      end do
    end if

    averaged(1:nw) = .false.
    averaged(1:nwflux) = .true.
    if(iw_e > 0) averaged(iw_e) = .false.
    if(stagger_grid) averaged(iw_mag(:)) = .false.

    allocate(sum_v(n_chunks), sum_w(n_chunks,nw), sum_p(n_chunks), sum_e(n_chunks), &
      sum_e0(n_chunks), sum_slope(n_chunks))
    sum_v = 0.d0
    sum_w = 0.d0
    sum_p = 0.d0
    sum_e = 0.d0

    ! The pressure before averaging, for 'pressure'
    if(iw_e > 0) then
      wprim(ixG^T,1:nw) = s%w(ixG^T,1:nw)
      call phys_to_primitive(ixG^LL, ixM^LL, wprim, s%x)
    end if

    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      sum_v(c) = sum_v(c) + s%dvolume(ix^D)
      do iw = 1, nwflux
        if(averaged(iw)) sum_w(c,iw) = sum_w(c,iw) + s%dvolume(ix^D)*s%w(ix^D,iw)
      end do
      if(iw_e > 0) then
        sum_p(c) = sum_p(c) + s%dvolume(ix^D)*wprim(ix^D,iw_e)
        sum_e(c) = sum_e(c) + s%dvolume(ix^D)*s%w(ix^D,iw_e)
      end if
    {end do\}

    ! The face field, and from it the field at the cell centres, under CT
    if(stagger_grid) call ring_average_field_block(igrid, s, 1)

    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      do iw = 1, nwflux
        if(averaged(iw)) s%w(ix^D,iw) = sum_w(c,iw)/sum_v(c)
      end do
    {end do\}
    if(iw_e <= 0) return

    call ra_energy_in_pressure(s, touched, e0, slope)

    sum_e0 = 0.d0
    sum_slope = 0.d0
    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      sum_e0(c) = sum_e0(c) + s%dvolume(ix^D)*e0(ix^D)
      sum_slope(c) = sum_slope(c) + s%dvolume(ix^D)*slope(ix^D)
    {end do\}

    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      ! The row beyond the averaged rows keeps its pressure under its new field.
      if(c == 0) then
        if(touched(ix^D)) s%w(ix^D,iw_e) = e0(ix^D) + slope(ix^D)*wprim(ix^D,iw_e)
        cycle
      end if
      if(trim(ring_average_energy) == 'total') then
        p_chunk = (sum_e(c) - sum_e0(c))/sum_slope(c)
      else
        p_chunk = sum_p(c)/sum_v(c)
      end if
      s%w(ix^D,iw_e) = e0(ix^D) + slope(ix^D)*p_chunk
    {end do\}

  end subroutine ring_average_fluid_block

  !> The energy of each cell of a block as a function of its pressure, e = e0 + slope p,
  !> from the physics module's own conversion of the present state, in the touched cells.
  !> The conversion to primitive is given an energy large enough that its pressure is
  !> positive; that pressure is then replaced.
  subroutine ra_energy_in_pressure(s, touched, e0, slope)
    use mod_global_parameters
    use mod_physics, only: phys_to_primitive, phys_to_conserved
    use mod_variables, only: iw_e
    use mod_comm_lib, only: mpistop

    type(state)                   :: s
    logical, intent(in)           :: touched(ixG^T)
    double precision, intent(out) :: e0(ixG^T), slope(ixG^T)
    double precision :: wt(ixG^T,1:nw), wc(ixG^T,1:nw), e1(ixG^T), e2(ixG^T), e3(ixG^T)
    double precision :: e_trial

    wt(ixG^T,1:nw) = s%w(ixG^T,1:nw)
    e_trial = 4.d0*maxval(abs(s%w(ixM^T,iw_e))) + 1.d0
    where(touched(ixG^T)) wt(ixG^T,iw_e) = e_trial
    call phys_to_primitive(ixG^LL, ixM^LL, wt, s%x)
    wt(ixG^T,iw_e) = 1.d0
    wc(ixG^T,1:nw) = wt(ixG^T,1:nw)
    call phys_to_conserved(ixG^LL, ixM^LL, wc, s%x)
    e1(ixG^T) = wc(ixG^T,iw_e)
    wt(ixG^T,iw_e) = 2.d0
    wc(ixG^T,1:nw) = wt(ixG^T,1:nw)
    call phys_to_conserved(ixG^LL, ixM^LL, wc, s%x)
    e2(ixG^T) = wc(ixG^T,iw_e)
    wt(ixG^T,iw_e) = 3.d0
    wc(ixG^T,1:nw) = wt(ixG^T,1:nw)
    call phys_to_conserved(ixG^LL, ixM^LL, wc, s%x)
    e3(ixG^T) = wc(ixG^T,iw_e)
    slope(ixG^T) = e2(ixG^T) - e1(ixG^T)
    e0(ixG^T) = e1(ixG^T) - slope(ixG^T)
    if(any(touched(ixM^T) .and. abs(e3(ixM^T) - e2(ixM^T) - slope(ixM^T)) &
      > 1.d-10*abs(slope(ixM^T)))) call mpistop( &
      "ring_average: the energy is not linear in the pressure (equation of state)")

  end subroutine ra_energy_in_pressure

  !> The slope of the linear profile of a chunk, over the chunk's width, from the
  !> differences a = (next mean - own mean) and b = (own mean - previous mean), by
  !> ring_average_limiter. Each form is odd in (a, b) and at most 2 min(|a|, |b|), so no
  !> cell of the chunk leaves the range of the neighbouring chunk means.
  double precision function ring_average_slope(a, b)
    double precision, intent(in) :: a, b

    ring_average_slope = 0.d0
    if(a*b <= 0.d0) return
    select case(ra_limiter)
    case(1)
      ring_average_slope = 2.d0*a*b/(a + b)
    case(2)
      ring_average_slope = sign(min(abs(a), abs(b)), a)
    case(3)
      ring_average_slope = sign(min(0.5d0*abs(a + b), 2.d0*abs(a), 2.d0*abs(b)), a)
    end select

  end function ring_average_slope

  !> The linear profile within the chunks (Zhang et al. 2019, section 2.1, with a linear
  !> profile in place of their parabola), with ring_average_rec or ring_average_ct_rec
  !> 'linear'. Called after ring_average_fluid and a fill of the ghost cells, so that the
  !> cells and faces along phi just beyond each block hold the means of the neighbouring
  !> blocks' chunks.
  subroutine ring_average_reconstruct(psb)
    use mod_global_parameters

    type(state), target :: psb(max_blocks)
    integer             :: iigrid, igrid, n_flat, level

    if(.not.ring_average_linear) return
    ! The neighbours along phi of a block on a pole are on the pole too.
    level = ring_average_pole_level()

    n_flat = 0
    do iigrid = 1, igridstail_active; igrid = igrids_active(iigrid);
      if(ra_rows(node(plevel_,igrid)) == 0) cycle
      if(.not.(ring_average_block_on_pole(igrid, 1) .or. &
               ring_average_block_on_pole(igrid, 2))) cycle
      block => psb(igrid)
      call ring_average_reconstruct_block(igrid, psb(igrid), n_flat)
    end do

    call MPI_ALLREDUCE(MPI_IN_PLACE, n_flat, 1, MPI_INTEGER, MPI_SUM, icomm, ierrmpi)
    if(n_flat > 0) then
      ra_flat_fallbacks = ra_flat_fallbacks + n_flat
      if(mype == 0) write(unitterm,'(a,i0,a,i0,a,i0)') ' ring_average: ', n_flat, &
        ' chunks left flat (pressure <= 0) at it = ', it, '; since start ', ra_flat_fallbacks
    end if

  end subroutine ring_average_reconstruct

  !> The linear profile within the chunks of one block on a pole. Under CT with
  !> ring_average_ct_rec = 'linear' the face fluxes first (ring_average_field_block, pass 2).
  !> With ring_average_rec = 'linear' every variable the average makes flat except the
  !> energy then takes, in cell k of a chunk of N_c cells,
  !>   q_k = qbar + dq ((2k - 1)/(2 N_c) - 1/2),
  !> with qbar the chunk's mean and dq its slope over the chunk (ring_average_slope from
  !> the chunk means on either side), which keeps the chunk's sum, its cells being of one
  !> volume. The pressure takes the same profile from the chunk means of p, shifted so
  !> that the chunk keeps its sum of V e ('total') or its mean p ('pressure'), each cell
  !> keeping its own kinetic and magnetic energy. A chunk in which a cell's pressure would
  !> come out zero or negative is left flat (counted in n_flat).
  subroutine ring_average_reconstruct_block(igrid, s, n_flat)
    use mod_global_parameters
    use mod_physics, only: phys_to_primitive
    use mod_variables, only: iw_e, iw_mag

    integer, intent(in)    :: igrid
    type(state)            :: s
    integer, intent(inout) :: n_flat
    double precision :: wold(ixG^T,1:nw), wprim(ixG^T,1:nw), pold(ixG^T)
    double precision :: xk(ixG^T), e0(ixG^T), slope(ixG^T)
    double precision, allocatable :: sum_v(:), mean_w(:,:), dw(:,:), sum_e(:), &
      mean_p(:), dp(:), sum_e0(:), sum_s(:), sum_sx(:), p_c(:)
    integer, allocatable :: cell_lo(:,:), cell_hi(:,:)
    logical, allocatable :: flat(:)
    integer :: chunk(ixG^T)
    logical :: touched(ixG^T), averaged(nw), rec_fluid, rec_field
    integer :: level, nrows, pole, m, nc, k, n_chunks, n_along, c, iw, ix^D
    integer :: ixv(ndim), jx^D, lo(ndim), hi(ndim), bnx(ndim), ixO^L
    double precision :: pk

    level = node(plevel_,igrid)
    nrows = ra_rows(level)
    ^D&lo(^D)=ixMlo^D;
    ^D&hi(^D)=ixMhi^D;
    ^D&bnx(^D)=block_nx^D;
    n_along = 1
    if(ra_dim_along > 0) n_along = bnx(ra_dim_along)
    rec_fluid = trim(ring_average_rec) == 'linear'
    rec_field = stagger_grid .and. trim(ring_average_ct_rec) == 'linear'

    call ring_average_chunk_map(igrid, chunk, n_chunks)

    ! As in the average: the chunks, and when the faces change the row beyond them
    touched = chunk > 0
    if(rec_field) then
      do pole = 1, 2
        if(.not.ring_average_block_on_pole(igrid, pole)) cycle
        {do ix^DB=ixMlo^DB,ixMhi^DB\}
          ^D&ixv(^D)=ix^D;
          if(ixv(ra_dim_row) == ring_average_row_index(pole, nrows+1)) touched(ix^D) = .true.
        {end do\}
      end do
    end if

    averaged(1:nw) = .false.
    averaged(1:nwflux) = .true.
    if(iw_e > 0) averaged(iw_e) = .false.
    if(stagger_grid) averaged(iw_mag(:)) = .false.

    allocate(sum_v(n_chunks), mean_w(n_chunks,nw), dw(n_chunks,nw), sum_e(n_chunks), &
      mean_p(n_chunks), dp(n_chunks), sum_e0(n_chunks), sum_s(n_chunks), &
      sum_sx(n_chunks), p_c(n_chunks), cell_lo(n_chunks,ndim), cell_hi(n_chunks,ndim), &
      flat(n_chunks))
    sum_v = 0.d0
    mean_w = 0.d0
    dw = 0.d0
    sum_e = 0.d0
    mean_p = 0.d0
    dp = 0.d0
    flat = .false.

    ! The averaged state, and its pressure in the block and in the cells along phi just
    ! beyond it, which belong to the neighbouring blocks' chunks
    wold(ixG^T,1:nw) = s%w(ixG^T,1:nw)
    pold = 0.d0
    if(iw_e > 0) then
      ^D&ixOmin^D=ixMlo^D-kr(ra_dim_phi,^D);
      ^D&ixOmax^D=ixMhi^D+kr(ra_dim_phi,^D);
      wprim(ixG^T,1:nw) = s%w(ixG^T,1:nw)
      call phys_to_primitive(ixG^LL, ixO^L, wprim, s%x)
      pold(ixO^S) = wprim(ixO^S,iw_e)
    end if

    ! Chunk sums, the offset of each cell within its chunk, and the cells along phi just
    ! before and after each chunk
    xk = 0.d0
    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      ^D&ixv(^D)=ix^D;
      ! The row from the chunk's number (ring_average_chunk_map)
      m = mod((c-1)/(bnx(ra_dim_phi)*n_along), nrows) + 1
      nc = ra_csize(m, level)
      k = mod(ixv(ra_dim_phi) - lo(ra_dim_phi), nc) + 1
      xk(ix^D) = dble(2*k-1)/dble(2*nc) - 0.5d0
      if(k == 1) then
        cell_lo(c,:) = ixv
        cell_lo(c,ra_dim_phi) = ixv(ra_dim_phi) - 1
      end if
      if(k == nc) then
        cell_hi(c,:) = ixv
        cell_hi(c,ra_dim_phi) = ixv(ra_dim_phi) + 1
      end if
      sum_v(c) = sum_v(c) + s%dvolume(ix^D)
      do iw = 1, nwflux
        if(averaged(iw)) mean_w(c,iw) = mean_w(c,iw) + s%dvolume(ix^D)*wold(ix^D,iw)
      end do
      if(iw_e > 0) then
        sum_e(c) = sum_e(c) + s%dvolume(ix^D)*wold(ix^D,iw_e)
        mean_p(c) = mean_p(c) + s%dvolume(ix^D)*pold(ix^D)
      end if
    {end do\}
    do c = 1, n_chunks
      if(sum_v(c) <= 0.d0) cycle
      mean_w(c,:) = mean_w(c,:)/sum_v(c)
      mean_p(c) = mean_p(c)/sum_v(c)
    end do

    ! The slopes, from the chunk means on either side: those of this block's chunks, or
    ! the cells beyond the block, flat after the average
    if(rec_fluid) then
      do c = 1, n_chunks
        if(sum_v(c) <= 0.d0) cycle
        do iw = 1, nwflux
          if(averaged(iw)) dw(c,iw) = ring_average_slope( &
            neighbour_mean(cell_hi(c,:), iw) - mean_w(c,iw), &
            mean_w(c,iw) - neighbour_mean(cell_lo(c,:), iw))
        end do
        if(iw_e > 0) dp(c) = ring_average_slope( &
          neighbour_mean(cell_hi(c,:), 0) - mean_p(c), &
          mean_p(c) - neighbour_mean(cell_lo(c,:), 0))
      end do
    end if

    ! The face fluxes, and from them the field at the cell centres
    if(rec_field) call ring_average_field_block(igrid, s, 2)

    if(rec_fluid) then
      {do ix^DB=ixMlo^DB,ixMhi^DB\}
        c = chunk(ix^D)
        if(c == 0) cycle
        do iw = 1, nwflux
          if(averaged(iw)) s%w(ix^D,iw) = mean_w(c,iw) + dw(c,iw)*xk(ix^D)
        end do
      {end do\}
    end if
    if(iw_e <= 0) return

    call ra_energy_in_pressure(s, touched, e0, slope)
    call pressure_of_chunks()

    ! Chunks with a pressure at or below zero in a cell go back to their means.
    if(rec_fluid) then
      {do ix^DB=ixMlo^DB,ixMhi^DB\}
        c = chunk(ix^D)
        if(c == 0) cycle
        pk = p_c(c) + dp(c)*xk(ix^D)
        if(pk <= 0.d0) flat(c) = .true.
      {end do\}
      if(any(flat)) then
        n_flat = n_flat + count(flat)
        {do ix^DB=ixMlo^DB,ixMhi^DB\}
          c = chunk(ix^D)
          if(c == 0) cycle
          if(.not.flat(c)) cycle
          do iw = 1, nwflux
            if(averaged(iw)) s%w(ix^D,iw) = wold(ix^D,iw)
          end do
        {end do\}
        where(flat) dp = 0.d0
        call ra_energy_in_pressure(s, touched, e0, slope)
        call pressure_of_chunks()
      end if
    end if

    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) then
        ! The row beyond the averaged rows keeps its pressure under its new field.
        if(touched(ix^D)) s%w(ix^D,iw_e) = e0(ix^D) + slope(ix^D)*pold(ix^D)
        cycle
      end if
      s%w(ix^D,iw_e) = e0(ix^D) + slope(ix^D)*(p_c(c) + dp(c)*xk(ix^D))
    {end do\}

  contains

    !> The mean of the chunk that holds cell jv, or, beyond the block, the cell itself:
    !> variable iw, or the pressure for iw = 0
    double precision function neighbour_mean(jv, iw)
      integer, intent(in) :: jv(ndim), iw
      integer :: cj

      ^D&jx^D=jv(^D);
      cj = chunk(jx^D)
      if(cj > 0) then
        if(iw == 0) then
          neighbour_mean = mean_p(cj)
        else
          neighbour_mean = mean_w(cj,iw)
        end if
      else
        if(iw == 0) then
          neighbour_mean = pold(jx^D)
        else
          neighbour_mean = wold(jx^D,iw)
        end if
      end if
    end function neighbour_mean

    !> p_c, the pressure of each chunk at its centre: with 'total' such that the chunk
    !> keeps its sum of V e, with 'pressure' its mean p
    subroutine pressure_of_chunks()
      sum_e0 = 0.d0
      sum_s = 0.d0
      sum_sx = 0.d0
      {do ix^DB=ixMlo^DB,ixMhi^DB\}
        c = chunk(ix^D)
        if(c == 0) cycle
        sum_e0(c) = sum_e0(c) + s%dvolume(ix^D)*e0(ix^D)
        sum_s(c) = sum_s(c) + s%dvolume(ix^D)*slope(ix^D)
        sum_sx(c) = sum_sx(c) + s%dvolume(ix^D)*slope(ix^D)*xk(ix^D)
      {end do\}
      do c = 1, n_chunks
        if(sum_v(c) <= 0.d0) cycle
        if(trim(ring_average_energy) == 'total') then
          p_c(c) = (sum_e(c) - sum_e0(c) - dp(c)*sum_sx(c))/sum_s(c)
        else
          p_c(c) = mean_p(c)
        end if
      end do
    end subroutine pressure_of_chunks

  end subroutine ring_average_reconstruct_block

  !> The Fourier sums of the face fluxes of every averaged ring, for the m = 0, 1 parts
  !> (Zhang et al. eqs. 15-17): sum of Phi, of Phi cos(phi) and of Phi sin(phi), for the
  !> radial faces (quantities 1-3, by global face index along r) and the theta faces
  !> away from the pole (4-6, by global cell index along r) of each row; and the sum of
  !> the flux through the phi faces of row 1 (7, row 1 only, by global cell index along
  !> r), for the field-loop damping. Each face is counted by one block: a radial face by
  !> the block below it, the domain's lower face by the block above it, a phi face by the
  !> block whose cell it closes in +phi.
  subroutine ring_average_field_sums(psb)
    use mod_global_parameters

    type(state), target :: psb(max_blocks)
    {^IFTHREED
    integer          :: iigrid, igrid, level, pole, m, j, jf, i, k, g, nrows
    double precision :: flux, phi

    call ring_average_sums_begin(7)
    do iigrid = 1, igridstail_active; igrid = igrids_active(iigrid);
      level = node(plevel_,igrid)
      nrows = ra_rows(level)
      do pole = 1, 2
        if(nrows == 0 .or. .not.ring_average_block_on_pole(igrid, pole)) cycle
        do m = 1, nrows
          j = ring_average_row_index(pole, m)
          jf = j
          if(pole == 2) jf = j - 1
          do k = ixMlo3, ixMhi3
            phi = psb(igrid)%x(ixMlo1,j,k,3)
            ! The domain's lower radial face, counted by the block above it
            if(node(pig1_,igrid) == 1) then
              flux = psb(igrid)%ws(ixMlo1-1,j,k,1)*psb(igrid)%surfaceC(ixMlo1-1,j,k,1)
              ra_sum(0,m,pole,1:3) = ra_sum(0,m,pole,1:3) + flux*[1.d0, cos(phi), sin(phi)]
            end if
            do i = ixMlo1, ixMhi1
              g = (node(pig1_,igrid)-1)*block_nx1 + i - ixMlo1 + 1
              flux = psb(igrid)%ws(i,j,k,1)*psb(igrid)%surfaceC(i,j,k,1)
              ra_sum(g,m,pole,1:3) = ra_sum(g,m,pole,1:3) + flux*[1.d0, cos(phi), sin(phi)]
              flux = psb(igrid)%ws(i,jf,k,2)*psb(igrid)%surfaceC(i,jf,k,2)
              ra_sum(g,m,pole,4:6) = ra_sum(g,m,pole,4:6) + flux*[1.d0, cos(phi), sin(phi)]
              if(m == 1) ra_sum(g,m,pole,7) = ra_sum(g,m,pole,7) &
                + psb(igrid)%ws(i,j,k,3)*psb(igrid)%surfaceC(i,j,k,3)
            end do
          end do
        end do
      end do
    end do
    call ring_average_sums_end()
    }
  end subroutine ring_average_field_sums

  !> The face field of one block on a theta pole under CT (Zhang et al. 2019, section
  !> 2.2). In each averaged row, the flux through the radial faces of its cells and
  !> through its theta face away from the pole is replaced by its m = 0, 1 part plus the
  !> chunk mean of the rest (eqs. 15-18, with ring_average_fourier; otherwise by the
  !> chunk mean). The change of each face is written as the running sum along phi of an
  !> electric field on its edges (eqs. 5-6), which also changes the phi faces of the
  !> cells on either side, so that div B is kept cell by cell. The sum vanishes at the
  !> edge of every chunk, so the phi faces on the block's edges, shared with its
  !> neighbours, do not change. Radial faces on the domain boundary are averaged too: a
  !> setup that holds the field there (zero tangential E on the boundary edges) then
  !> holds its averaged value. The cell-centred field of the rows whose faces changed
  !> follows from the faces.
  !>
  !> Before that, after a stage, the field-loop damping (eq. 14): an electric field on the
  !> axis, E_r = -A_fix <Phi_phi>, one value for the whole ring, with <Phi_phi> the mean
  !> flux through the phi faces of row 1 at that r. Its circulation changes every phi face
  !> of row 1 by the same flux, Phi_phi -> Phi_phi - A_fix <Phi_phi>, so that A_fix = 1
  !> removes the ring's mean B_phi, a loop of field around the axis. Both phi faces of a
  !> cell of row 1 change by the same flux and its face on the axis has no area, so div B
  !> is kept.
  !>
  !> pass 1 is the average above. pass 2, after a fill of the ghost faces, gives the part of
  !> each flux beyond the m = 0, 1 part a linear profile within each chunk, from the chunk
  !> means of the faces here and, at the block's edges in phi, of the neighbouring blocks'
  !> chunks in the ghost faces; it keeps each chunk's sum, so the running sums still vanish
  !> at the chunk edges. It uses the ring sums of pass 1 and applies no damping.
  subroutine ring_average_field_block(igrid, s, pass)
    use mod_global_parameters
    use mod_physics, only: phys_face_to_center

    integer, intent(in) :: igrid, pass
    type(state)         :: s
    {^IFTHREED
    double precision :: dflux_r(ixGlo1:ixGhi1,ixGlo2:ixGhi2,ixGlo3:ixGhi3)
    double precision :: dflux_t(ixGlo1:ixGhi1,ixGlo2:ixGhi2,ixGlo3:ixGhi3)
    double precision :: run_r(ixGlo1:ixGhi1,ixGlo2:ixGhi2), run_t(ixGlo1:ixGhi1,ixGlo2:ixGhi2)
    double precision :: flux(ixGlo3:ixGhi3), mode(ixGlo3:ixGhi3), coef(3), mean, n_ring
    integer :: level, nrows, pole, m, j, jf, i, k, k0, nc, g, ilo, ihi, jlo, jhi

    level = node(plevel_,igrid)
    nrows = ra_rows(level)
    n_ring = dble(ng3(level)*block_nx3)
    dflux_r = 0.d0
    dflux_t = 0.d0
    ! Radial faces from the block's lower face to its upper one, those on the domain
    ! boundary included: left alone, they would still evolve at the scale of single cells
    ! in phi, which is unstable under the Courant step from the chunk width.
    ilo = ixMlo1 - 1
    ihi = ixMhi1

    do pole = 1, 2
      if(.not.ring_average_block_on_pole(igrid, pole)) cycle

      if(pass == 1 .and. ra_damping) then
        j = ring_average_row_index(pole, 1)
        do i = ixMlo1, ixMhi1
          g = (node(pig1_,igrid)-1)*block_nx1 + i - ixMlo1 + 1
          mean = ring_average_afix*ra_sum(g, 1, pole, 7)/n_ring
          ! The face below the first cell too, shared with the neighbour, which makes the
          ! same change to its copy. The phi faces of a ring at one r have one area.
          do k = ixMlo3 - 1, ixMhi3
            s%ws(i,j,k,3) = s%ws(i,j,k,3) - mean/s%surfaceC(i,j,k,3)
          end do
        end do
      end if

      do m = 1, nrows
        j = ring_average_row_index(pole, m)
        jf = j
        if(pole == 2) jf = j - 1
        nc = ra_csize(m, level)

        do i = ilo, ihi
          g = (node(pig1_,igrid)-1)*block_nx1 + i - ixMlo1 + 1
          if(pass == 1) then
            flux(ixMlo3:ixMhi3) = s%ws(i,j,ixMlo3:ixMhi3,1)*s%surfaceC(i,j,ixMlo3:ixMhi3,1)
          else
            flux(ixMlo3-1:ixMhi3+1) = s%ws(i,j,ixMlo3-1:ixMhi3+1,1) &
              *s%surfaceC(i,j,ixMlo3-1:ixMhi3+1,1)
          end if
          call fourier_mode(ra_sum_or_zero(g, m, pole, 1))
          call chunk_profile()
          dflux_r(i,j,ixMlo3:ixMhi3) = flux(ixMlo3:ixMhi3) &
            - s%ws(i,j,ixMlo3:ixMhi3,1)*s%surfaceC(i,j,ixMlo3:ixMhi3,1)
          s%ws(i,j,ixMlo3:ixMhi3,1) = flux(ixMlo3:ixMhi3)/s%surfaceC(i,j,ixMlo3:ixMhi3,1)
        end do

        do i = ixMlo1, ixMhi1
          g = (node(pig1_,igrid)-1)*block_nx1 + i - ixMlo1 + 1
          if(pass == 1) then
            flux(ixMlo3:ixMhi3) = s%ws(i,jf,ixMlo3:ixMhi3,2)*s%surfaceC(i,jf,ixMlo3:ixMhi3,2)
          else
            flux(ixMlo3-1:ixMhi3+1) = s%ws(i,jf,ixMlo3-1:ixMhi3+1,2) &
              *s%surfaceC(i,jf,ixMlo3-1:ixMhi3+1,2)
          end if
          call fourier_mode(ra_sum_or_zero(g, m, pole, 4))
          call chunk_profile()
          dflux_t(i,jf,ixMlo3:ixMhi3) = flux(ixMlo3:ixMhi3) &
            - s%ws(i,jf,ixMlo3:ixMhi3,2)*s%surfaceC(i,jf,ixMlo3:ixMhi3,2)
          s%ws(i,jf,ixMlo3:ixMhi3,2) = flux(ixMlo3:ixMhi3)/s%surfaceC(i,jf,ixMlo3:ixMhi3,2)
        end do
      end do

      ! The phi faces of the cells of the averaged rows and of the row beyond them. For
      ! the cell (i,j,k), with run_r the running sum over phi of the change of each radial
      ! face and run_t that of each theta face, the change of the flux through its upper
      ! phi face is -(run_r(i) - run_r(i-1)) - (run_t(j) - run_t(j-1)): the change of its
      ! net flux out is then 0. The upper phi face of the block's last cell is shared.
      if(pole == 1) then
        jlo = ixMlo2
        jhi = ixMlo2 + nrows
      else
        jlo = ixMhi2 - nrows
        jhi = ixMhi2
      end if
      run_r = 0.d0
      run_t = 0.d0
      do k = ixMlo3, ixMhi3 - 1
        run_r(:,:) = run_r(:,:) + dflux_r(:,:,k)
        run_t(:,:) = run_t(:,:) + dflux_t(:,:,k)
        do j = jlo, jhi
          do i = ixMlo1, ixMhi1
            s%ws(i,j,k,3) = s%ws(i,j,k,3) - ((run_r(i,j) - run_r(i-1,j)) &
              + (run_t(i,j) - run_t(i,j-1)))/s%surfaceC(i,j,k,3)
          end do
        end do
      end do

      ! The field at the cell centres of the rows whose faces changed, and only there
      call phys_face_to_center(ixMlo1,jlo,ixMlo3,ixMhi1,jhi,ixMhi3, s)
    end do

  contains

    !> The sums of the ring from ra_sum, or zeros without the Fourier step
    function ra_sum_or_zero(g, m, pole, q) result(sums)
      integer, intent(in) :: g, m, pole, q
      double precision    :: sums(3)
      if(ring_average_fourier) then
        sums = ra_sum(g, m, pole, q:q+2)
      else
        sums = 0.d0
      end if
    end function ra_sum_or_zero

    !> mode = A0 + A1 cos(phi) + B1 sin(phi) from the ring sums; A1 and B1 with 2/N, as
    !> a discrete Fourier transform has them (the paper's eq. 16 prints 1/N for A_m,
    !> which leaves half of the cos(phi) part in the residual). Also at the cell beyond
    !> each edge of the block in phi, for pass 2.
    subroutine fourier_mode(sums)
      double precision, intent(in) :: sums(3)
      coef(1) = sums(1)/n_ring
      coef(2:3) = 2.d0*sums(2:3)/n_ring
      do k = ixMlo3-1, ixMhi3+1
        mode(k) = coef(1) + coef(2)*cos(s%x(ixMlo1,j,k,3)) + coef(3)*sin(s%x(ixMlo1,j,k,3))
      end do
    end subroutine fourier_mode

    !> pass 1: flux = mode + the chunk mean of (flux - mode). pass 2: flux = mode + a
    !> linear profile of (flux - mode) within each chunk, with the chunk's own mean, its
    !> slope limited by ring_average_slope over the means of the chunks on either side.
    subroutine chunk_profile()
      double precision :: cmean(ixGlo3:ixGhi3), d
      if(pass == 1) then
        do k0 = ixMlo3, ixMhi3, nc
          mean = sum(flux(k0:k0+nc-1) - mode(k0:k0+nc-1))/dble(nc)
          flux(k0:k0+nc-1) = mode(k0:k0+nc-1) + mean
        end do
        return
      end if
      ! The ghost faces hold the neighbouring blocks' chunks, flat after pass 1.
      cmean(ixMlo3-1) = flux(ixMlo3-1) - mode(ixMlo3-1)
      cmean(ixMhi3+1) = flux(ixMhi3+1) - mode(ixMhi3+1)
      do k0 = ixMlo3, ixMhi3, nc
        cmean(k0:k0+nc-1) = sum(flux(k0:k0+nc-1) - mode(k0:k0+nc-1))/dble(nc)
      end do
      do k0 = ixMlo3, ixMhi3, nc
        mean = cmean(k0)
        d = ring_average_slope(cmean(k0+nc) - mean, mean - cmean(k0-1))
        do k = k0, k0+nc-1
          flux(k) = mode(k) + mean + d*(dble(2*(k-k0)+1)/dble(2*nc) - 0.5d0)
        end do
      end do
    end subroutine chunk_profile
    }
  end subroutine ring_average_field_block

  !> Multiply the widths ds of a block's cells in phi by the cells per chunk in the
  !> averaged rows, which then act as one cell: for the Courant step and the conduction
  !> limit. Cells outside the averaged rows, and blocks off the poles, keep ds.
  subroutine ring_average_chunk_width(igrid, ixI^L, ds)
    use mod_global_parameters

    integer, intent(in)             :: igrid, ixI^L
    double precision, intent(inout) :: ds(ixI^S)
    integer :: level, nrows, pole, m, ix^D, ixv(ndim), lo(ndim), hi(ndim)

    level = node(plevel_,igrid)
    nrows = ra_rows(level)
    if(nrows == 0) return
    ^D&lo(^D)=ixMlo^D;
    ^D&hi(^D)=ixMhi^D;
    do pole = 1, 2
      if(.not.ring_average_block_on_pole(igrid, pole)) cycle
      {do ix^DB=ixMlo^DB,ixMhi^DB\}
        ^D&ixv(^D)=ix^D;
        if(pole == 1) then
          m = ixv(ra_dim_row) - lo(ra_dim_row) + 1
        else
          m = hi(ra_dim_row) - ixv(ra_dim_row) + 1
        end if
        if(m <= nrows) ds(ix^D) = ds(ix^D)*dble(ra_csize(m, level))
      {end do\}
    end do

  end subroutine ring_average_chunk_width

  !> The chunk of each cell of a block on a pole, numbered from 1 by pole, row, index
  !> along the axis and position in phi; 0 outside the averaged rows and in the ghost
  !> cells. n_chunks is the largest number.
  subroutine ring_average_chunk_map(igrid, chunk, n_chunks)
    use mod_global_parameters

    integer, intent(in)  :: igrid
    integer, intent(out) :: chunk(ixG^T), n_chunks
    integer :: level, nrows, pole, m, c, n_along, ix^D, ixv(ndim), lo(ndim), hi(ndim)
    integer :: bnx(ndim)

    level = node(plevel_,igrid)
    nrows = ra_rows(level)
    ^D&lo(^D)=ixMlo^D;
    ^D&hi(^D)=ixMhi^D;
    ^D&bnx(^D)=block_nx^D;
    n_along = 1
    if(ra_dim_along > 0) n_along = bnx(ra_dim_along)
    n_chunks = 2*nrows*n_along*bnx(ra_dim_phi)
    chunk = 0
    do pole = 1, 2
      if(.not.ring_average_block_on_pole(igrid, pole)) cycle
      {do ix^DB=ixMlo^DB,ixMhi^DB\}
        ^D&ixv(^D)=ix^D;
        if(pole == 1) then
          m = ixv(ra_dim_row) - lo(ra_dim_row) + 1
        else
          m = hi(ra_dim_row) - ixv(ra_dim_row) + 1
        end if
        if(m > nrows) cycle
        c = (ixv(ra_dim_phi) - lo(ra_dim_phi))/ra_csize(m, level)
        if(ra_dim_along > 0) c = c + bnx(ra_dim_phi)*(ixv(ra_dim_along) - lo(ra_dim_along))
        c = c + bnx(ra_dim_phi)*n_along*((m-1) + nrows*(pole-1))
        chunk(ix^D) = c + 1
      {end do\}
    end do

  end subroutine ring_average_chunk_map

  !> Replace q in the averaged cells of a block by its volume mean over each chunk.
  subroutine ring_average_chunk_mean(igrid, ixI^L, q)
    use mod_global_parameters

    integer, intent(in)             :: igrid, ixI^L
    double precision, intent(inout) :: q(ixI^S)
    double precision, allocatable   :: sum_v(:), sum_q(:)
    integer :: chunk(ixG^T), n_chunks, c, ix^D

    if(ra_rows(node(plevel_,igrid)) == 0) return
    call ring_average_chunk_map(igrid, chunk, n_chunks)
    allocate(sum_v(n_chunks), sum_q(n_chunks))
    sum_v = 0.d0
    sum_q = 0.d0
    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      sum_v(c) = sum_v(c) + ps(igrid)%dvolume(ix^D)
      sum_q(c) = sum_q(c) + ps(igrid)%dvolume(ix^D)*q(ix^D)
    {end do\}
    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c > 0) q(ix^D) = sum_q(c)/sum_v(c)
    {end do\}

  end subroutine ring_average_chunk_mean

  !> After each cycle of super time stepping (the hook sts_after_cycle): average the
  !> term's variables iw_start to iw_end over every chunk, by volume, before the ghost
  !> cells are filled. For thermal conduction this is the energy, internal during the
  !> cycles; density, momentum and field do not change in them. Each chunk then acts as
  !> one cell in phi, which the conduction limit from the chunk width needs.
  subroutine ring_average_sts_cycle(psb, iw_start, iw_end)
    use mod_global_parameters
    use mod_variables, only: iw_mag, iw_e

    type(state), target :: psb(max_blocks)
    integer, intent(in) :: iw_start, iw_end
    double precision    :: q(ixG^T)
    integer             :: iigrid, igrid, iw

    if(ra_sts_control) return
    do iigrid = 1, igridstail_active; igrid = igrids_active(iigrid);
      if(ra_rows(node(plevel_,igrid)) == 0) cycle
      if(.not.(ring_average_block_on_pole(igrid, 1) .or. &
               ring_average_block_on_pole(igrid, 2))) cycle
      do iw = iw_start, iw_end
        if(stagger_grid .and. any(iw_mag(:) == iw)) cycle
        if(ra_sts_temperature .and. iw == iw_e) then
          call ra_uniform_temperature(igrid, psb(igrid)%w)
          cycle
        end if
        q(ixG^T) = psb(igrid)%w(ixG^T,iw)
        call ring_average_chunk_mean(igrid, ixG^LL, q)
        psb(igrid)%w(ixM^T,iw) = q(ixM^T)
      end do
    end do

  end subroutine ring_average_sts_cycle

  !> Before the first cycle of super time stepping (the hook sts_before_cycles, set only
  !> with ring_average_rec = 'linear'): make T uniform over every chunk, as each cycle
  !> leaves it, so that the first cycle also sees the chunks as cells. The caller fills
  !> the ghost cells.
  subroutine ring_average_sts_before(psb, iw_start, iw_end)
    use mod_global_parameters
    use mod_variables, only: iw_e

    type(state), target :: psb(max_blocks)
    integer, intent(in) :: iw_start, iw_end
    integer             :: iigrid, igrid

    if(ra_sts_control) return
    if(iw_e < iw_start .or. iw_e > iw_end) return
    do iigrid = 1, igridstail_active; igrid = igrids_active(iigrid);
      if(ra_rows(node(plevel_,igrid)) == 0) cycle
      if(.not.(ring_average_block_on_pole(igrid, 1) .or. &
               ring_average_block_on_pole(igrid, 2))) cycle
      call ra_uniform_temperature(igrid, psb(igrid)%w)
    end do

  end subroutine ring_average_sts_before

  !> Make e/rho uniform over each chunk of a block, keeping the chunk's sum of V e:
  !> e_k = rho_k sum(V e)/sum(V rho). During the STS cycles e is the internal energy,
  !> p/(gamma-1), so with one Rfactor T = p/(Rfactor rho) is uniform over the chunk and
  !> p follows the profile of rho.
  subroutine ra_uniform_temperature(igrid, w)
    use mod_global_parameters
    use mod_variables, only: iw_e, iw_rho

    integer, intent(in)             :: igrid
    double precision, intent(inout) :: w(ixG^T,1:nw)
    double precision, allocatable   :: sum_e(:), sum_rho(:), e_per_rho(:)
    integer :: chunk(ixG^T), n_chunks, c, ix^D

    call ring_average_chunk_map(igrid, chunk, n_chunks)
    allocate(sum_e(n_chunks), sum_rho(n_chunks), e_per_rho(n_chunks))
    sum_e = 0.d0
    sum_rho = 0.d0
    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      sum_e(c) = sum_e(c) + ps(igrid)%dvolume(ix^D)*w(ix^D,iw_e)
      sum_rho(c) = sum_rho(c) + ps(igrid)%dvolume(ix^D)*w(ix^D,iw_rho)
    {end do\}
    e_per_rho = sum_e/sum_rho
    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c > 0) w(ix^D,iw_e) = w(ix^D,iw_rho)*e_per_rho(c)
    {end do\}

  end subroutine ra_uniform_temperature

  !> The cells per chunk of every cell of a block, ghost cells included, for thermal
  !> conduction on the chunk scale: 1 outside the averaged rows. Ghost cells along the
  !> axis and in phi lie in the same rows; ghost rows across the pole hold the rows on
  !> the far side, so ghost row g takes the factor of row g.
  subroutine ring_average_conduction_factor(igrid, ixI^L, fac)
    use mod_global_parameters

    integer, intent(in)           :: igrid, ixI^L
    double precision, intent(out) :: fac(ixI^S)
    integer :: level, nrows, pole, m, ix^D, ixv(ndim), lo(ndim), hi(ndim)

    fac = 1.d0
    level = node(plevel_,igrid)
    nrows = ra_rows(level)
    if(nrows == 0) return
    ^D&lo(^D)=ixMlo^D;
    ^D&hi(^D)=ixMhi^D;
    do pole = 1, 2
      if(.not.ring_average_block_on_pole(igrid, pole)) cycle
      {do ix^DB=ixImin^DB,ixImax^DB\}
        ^D&ixv(^D)=ix^D;
        if(pole == 1) then
          m = ixv(ra_dim_row) - lo(ra_dim_row) + 1
          if(m < 1) m = lo(ra_dim_row) - ixv(ra_dim_row)
        else
          m = hi(ra_dim_row) - ixv(ra_dim_row) + 1
          if(m < 1) m = ixv(ra_dim_row) - hi(ra_dim_row)
        end if
        if(m >= 1 .and. m <= nrows) fac(ix^D) = dble(ra_csize(m, level))
      {end do\}
    end do

  end subroutine ring_average_conduction_factor

end module mod_ring_average

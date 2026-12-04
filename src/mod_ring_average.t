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

contains

  !> Read &ring_average_list from the par files.
  subroutine ring_average_params_read(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer                      :: n

    namelist /ring_average_list/ ring_average, ring_average_chunks, ring_average_rows, &
      ring_average_ring1, ring_average_energy, ring_average_fourier, ring_average_sts, &
      ring_average_sts_limit, ring_average_afix, ring_average_courant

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
    use mod_supertimestepping, only: sts_after_cycle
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
    ! The damping is one E_r on the axis for the whole ring; with ct_axis_er = 'none'
    ! the axis edges keep their own E_r.
    if(stagger_grid .and. ring_average_afix > 0.d0 .and. .not.phys_ct_axis_one_er) &
      call mpistop("ring_average_afix > 0 needs ct_axis_er = 'zero' or 'mean'")

    ! The thermal energy of each chunk averaged after every cycle of super time stepping
    if(ring_average_sts) sts_after_cycle => ring_average_sts_cycle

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

  !> Start ring sums of nq quantities: find the AMR level of the blocks on the poles,
  !> which must be one level, and zero ra_sum.
  subroutine ring_average_sums_begin(nq)
    use mod_global_parameters
    use mod_comm_lib, only: mpistop

    integer, intent(in) :: nq
    integer             :: iigrid, igrid, pole, levels(2), n_along, ngl(ndim), bnx(ndim)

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
    ra_pole_level = levels(1)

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
    use mod_physics, only: phys_to_primitive, phys_to_conserved
    use mod_variables, only: iw_e, iw_mag
    use mod_comm_lib, only: mpistop

    integer, intent(in) :: igrid
    type(state)         :: s
    double precision    :: wprim(ixG^T,1:nw), wt(ixG^T,1:nw), wc(ixG^T,1:nw)
    double precision    :: e1(ixG^T), e2(ixG^T), e3(ixG^T), slope(ixG^T), e0(ixG^T)
    double precision, allocatable :: sum_v(:), sum_w(:,:), sum_p(:), sum_e(:), &
      sum_e0(:), sum_slope(:)
    integer             :: chunk(ixG^T)
    ! Cells whose energy is set here: the chunks, and under CT also the row beyond the
    ! last averaged row, whose phi faces the field average changes.
    logical             :: touched(ixG^T)
    logical             :: averaged(nw)
    integer :: level, nrows, pole, m, nc, n_along, n_chunks, c, iw, ix^D
    integer :: ixv(ndim), lo(ndim), hi(ndim), bnx(ndim)
    double precision :: e_trial, p_chunk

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
    if(stagger_grid) call ring_average_field_block(igrid, s)

    {do ix^DB=ixMlo^DB,ixMhi^DB\}
      c = chunk(ix^D)
      if(c == 0) cycle
      do iw = 1, nwflux
        if(averaged(iw)) s%w(ix^D,iw) = sum_w(c,iw)/sum_v(c)
      end do
    {end do\}
    if(iw_e <= 0) return

    ! The energy of each cell as a function of its pressure, e = e0 + slope p, from the
    ! physics module's own conversion of the averaged state. The conversion to primitive
    ! is given an energy large enough that its pressure is positive; that pressure is
    ! then replaced.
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
  subroutine ring_average_field_block(igrid, s)
    use mod_global_parameters
    use mod_physics, only: phys_face_to_center

    integer, intent(in) :: igrid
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

      if(ra_damping) then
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
          flux(ixMlo3:ixMhi3) = s%ws(i,j,ixMlo3:ixMhi3,1)*s%surfaceC(i,j,ixMlo3:ixMhi3,1)
          call fourier_mode(ra_sum_or_zero(g, m, pole, 1))
          call chunk_mean()
          dflux_r(i,j,ixMlo3:ixMhi3) = flux(ixMlo3:ixMhi3) &
            - s%ws(i,j,ixMlo3:ixMhi3,1)*s%surfaceC(i,j,ixMlo3:ixMhi3,1)
          s%ws(i,j,ixMlo3:ixMhi3,1) = flux(ixMlo3:ixMhi3)/s%surfaceC(i,j,ixMlo3:ixMhi3,1)
        end do

        do i = ixMlo1, ixMhi1
          g = (node(pig1_,igrid)-1)*block_nx1 + i - ixMlo1 + 1
          flux(ixMlo3:ixMhi3) = s%ws(i,jf,ixMlo3:ixMhi3,2)*s%surfaceC(i,jf,ixMlo3:ixMhi3,2)
          call fourier_mode(ra_sum_or_zero(g, m, pole, 4))
          call chunk_mean()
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
    !> which leaves half of the cos(phi) part in the residual)
    subroutine fourier_mode(sums)
      double precision, intent(in) :: sums(3)
      coef(1) = sums(1)/n_ring
      coef(2:3) = 2.d0*sums(2:3)/n_ring
      do k = ixMlo3, ixMhi3
        mode(k) = coef(1) + coef(2)*cos(s%x(ixMlo1,j,k,3)) + coef(3)*sin(s%x(ixMlo1,j,k,3))
      end do
    end subroutine fourier_mode

    !> flux = mode + the chunk mean of (flux - mode)
    subroutine chunk_mean()
      do k0 = ixMlo3, ixMhi3, nc
        mean = sum(flux(k0:k0+nc-1) - mode(k0:k0+nc-1))/dble(nc)
        flux(k0:k0+nc-1) = mode(k0:k0+nc-1) + mean
      end do
    end subroutine chunk_mean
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
    use mod_variables, only: iw_mag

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
        q(ixG^T) = psb(igrid)%w(ixG^T,iw)
        call ring_average_chunk_mean(igrid, ixG^LL, q)
        psb(igrid)%w(ixM^T,iw) = q(ixM^T)
      end do
    end do

  end subroutine ring_average_sts_cycle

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

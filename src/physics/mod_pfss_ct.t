!> module mod_pfss_ct.t -- potential field source surface model for
!> constrained transport
!> PURPOSE : to extrapolate the global potential magnetic field of the Sun from
!>           a map of the radial field, through a vector potential on cell edges,
!>           so that the staggered field has no divergence
!> Started from a copy of mod_pfss (S. Moschou and C. Xia), which extrapolates
!> the field at cell centers. The harmonics, the radial functions and the map
!> are handled anew: see the notes below.
!> PRECONDITIONS:
!>  1. 3D spherical coordinates
!>  2. A map of the radial field in a legacy ASCII vtk file of STRUCTURED_POINTS,
!>     as for boundary_data_file_name: the first axis is theta, the second phi,
!>     in radians, and the first SCALARS is B_r in code units
!>  3. theta runs from 0 to pi, either on nodes (both poles included) or on cell
!>     centers (first point half a cell from the pole). phi covers the circle
!>     once, from any first value, with or without a repeated meridian
!> NOTES:
!>  - A map of degree l has a vector potential
!>      A = curl(chi e_r),  chi_lm = r**2 B_r,lm/(l(l+1)),
!>    with A_r = 0. Beyond the source surface chi is constant, so that B_r falls
!>    as 1/r**2 and the transverse field vanishes. There is no l = 0 term: a map
!>    with a net flux has no vector potential.
!>  - Each order in longitude is a cosine series in theta (even m) or a sine series
!>    (odd m), which the rows hold exactly up to a degree of n-1 for n rows of cell
!>    centers and n-2 for n rows of nodes. It is summed on twice as many rows, where
!>    the weights are exact for the product with a Legendre function. Every degree
!>    that the rows and columns hold is then exact, to round-off. Longitudes hold
!>    orders up to (nphi-1)/2, and the phase of the first one is used.
!>  - No coefficient file is written or read.
!> USAGE:
!>   subroutine usr_init()
!>     ...
!>     usr_init_vector_potential => pfss_ct_vector_potential
!>   end subroutine usr_init
!>
!>   subroutine initglobaldata_usr
!>     pfss_ct_rss = 2.5d0     ! source surface, in units of length (default 2.5)
!>     pfss_ct_lmax = 0        ! highest degree; 0: all that the map holds
!>     call pfss_ct_init('map.vtk')
!>   end subroutine initglobaldata_usr
!>
!>   subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
!>     ...
!>     if(stagger_grid) then
!>       call b_from_vector_potential(ixGs^LL,ixI^L,ixO^L,block%ws,x)
!>       call mhd_face_to_center(ixO^L,block)
!>     else
!>       call pfss_ct_field(ixI^L,ixO^L,b,x)
!>       w(ixO^S,mag(:))=b(ixO^S,:)
!>     end if
!>   end subroutine initonegrid_usr
!>
!>   With more than one level call recalculateB after the grids are made, so that
!>   the field is free of divergence at level boundaries (it is called by AMRVAC
!>   unless usr_improve_initial_condition is set).
module mod_pfss_ct
  implicit none
  private

  !> Radius of the source surface, in units of length
  double precision, public :: pfss_ct_rss = 2.5d0

  !> Highest degree wanted; 0 takes all that the map holds. Degrees below round-off
  !> of the largest are dropped, so that lused can be smaller
  integer, public :: pfss_ct_lmax = 0

  !> Highest degree in use, of the coefficients kept
  integer, public, protected :: pfss_ct_lused = 0

  !> Largest net over unsigned flux that is taken as round-off and dropped. Above it
  !> the run stops, unless pfss_ct_allow_monopole is set
  double precision, public :: pfss_ct_monopole_tol = 1.0d-10
  logical, public :: pfss_ct_allow_monopole = .false.

  !> Coefficients of cos(m phi) and sin(m phi) by degree and order, for real
  !> orthonormal harmonics without the Condon-Shortley phase, in code units
  double precision, allocatable, public, protected :: pfss_ct_c(:,:), pfss_ct_s(:,:)

  public :: pfss_ct_init
{^IFTHREED
  public :: pfss_ct_vector_potential
  public :: pfss_ct_field
}

contains

  !> Read the map and find its coefficients
  subroutine pfss_ct_init(mapname)
    use mod_global_parameters
    use mod_comm_lib, only: mpistop

    character(len=*), intent(in) :: mapname

    double precision, allocatable :: map(:,:), theta(:), phi(:)
    double precision :: net, unsigned, amplitude
    integer :: ntheta, nphi, l, lmax_map, lsize
    logical :: nodes

    if(mype==0) then
      call read_map(mapname,ntheta,nphi,theta,phi,map,nodes)

      lmax_map=min(merge(ntheta-2,ntheta-1,nodes),(nphi-1)/2)
      pfss_ct_lused=pfss_ct_lmax
      if(pfss_ct_lused==0) pfss_ct_lused=lmax_map
      if(pfss_ct_lused>lmax_map) then
        write(*,*) 'pfss_ct: lmax =',pfss_ct_lused,' but the map holds',lmax_map
        call mpistop("pfss_ct: lmax is above what the map holds")
      end if

      call map_flux(ntheta,nphi,theta,nodes,map,net,unsigned)
      write(*,'(a,es12.4,a,es12.4,a,es10.2)') ' pfss_ct: net flux',&
        net,', unsigned flux',unsigned,' (code units), ratio',&
        net/max(unsigned,tiny(unsigned))
      if(abs(net)>pfss_ct_monopole_tol*unsigned) then
        if(pfss_ct_allow_monopole) then
          write(*,'(a)') ' pfss_ct: WARNING, net flux above the limit, l = 0 dropped'
        else
          write(*,'(a,es10.2)') ' pfss_ct: net over unsigned flux above the limit of',&
            pfss_ct_monopole_tol
          call mpistop("pfss_ct: the map has a net flux, and has no vector potential")
        end if
      end if
    end if

    call MPI_BCAST(pfss_ct_lused,1,MPI_INTEGER,0,icomm,ierrmpi)
    if(allocated(pfss_ct_c)) deallocate(pfss_ct_c,pfss_ct_s)
    allocate(pfss_ct_c(0:pfss_ct_lused,0:pfss_ct_lused))
    allocate(pfss_ct_s(0:pfss_ct_lused,0:pfss_ct_lused))

    if(mype==0) then
      call coefficients(ntheta,nphi,theta,phi,nodes,map)
      pfss_ct_c(0,0)=0.d0
      pfss_ct_s(0,0)=0.d0

      ! degrees below round-off of the largest carry only noise and cost time
      amplitude=max(maxval(abs(pfss_ct_c)),maxval(abs(pfss_ct_s)))
      lsize=0
      do l=1,pfss_ct_lused
        if(max(maxval(abs(pfss_ct_c(l,0:l))),maxval(abs(pfss_ct_s(l,0:l))))&
           >1.0d-12*amplitude) lsize=l
      end do
      write(*,'(a,i4,a,i4)') ' pfss_ct: degrees used',lsize,' of',pfss_ct_lused
    end if
    call MPI_BCAST(lsize,1,MPI_INTEGER,0,icomm,ierrmpi)
    call MPI_BCAST(pfss_ct_c,(pfss_ct_lused+1)**2,MPI_DOUBLE_PRECISION,0,icomm,ierrmpi)
    call MPI_BCAST(pfss_ct_s,(pfss_ct_lused+1)**2,MPI_DOUBLE_PRECISION,0,icomm,ierrmpi)

    ! keep the block of the degrees that matter
    call shrink(max(lsize,1))

  end subroutine pfss_ct_init

  !> Drop the degrees above lnew
  subroutine shrink(lnew)
    integer, intent(in) :: lnew
    double precision, allocatable :: c(:,:), s(:,:)

    allocate(c(0:lnew,0:lnew),s(0:lnew,0:lnew))
    c=pfss_ct_c(0:lnew,0:lnew)
    s=pfss_ct_s(0:lnew,0:lnew)
    deallocate(pfss_ct_c,pfss_ct_s)
    call move_alloc(c,pfss_ct_c)
    call move_alloc(s,pfss_ct_s)
    pfss_ct_lused=lnew

  end subroutine shrink

  !> Read the first scalar of a legacy ASCII vtk file of STRUCTURED_POINTS
  subroutine read_map(mapname,ntheta,nphi,theta,phi,map,nodes)
    use mod_global_parameters
    use mod_comm_lib, only: mpistop

    character(len=*), intent(in) :: mapname
    integer, intent(out) :: ntheta, nphi
    double precision, allocatable, intent(out) :: theta(:), phi(:), map(:,:)
    logical, intent(out) :: nodes

    double precision, allocatable :: field(:,:)
    double precision :: spacing(3), origin(3), tolerance, dphi
    character(len=256) :: line
    character(len=64) :: word, name
    integer :: npoints(3), total, funit, i, j, stat
    logical :: exists, found

    inquire(file=mapname,exist=exists)
    if(.not.exists) then
      write(*,*) 'pfss_ct: can not find ',trim(mapname)
      call mpistop("pfss_ct: no input map")
    end if

    open(newunit=funit,file=mapname,status='old',action='read')
    do i=1,3
      read(funit,'(a)') line
      if(i==3 .and. trim(line)/='ASCII') call mpistop("pfss_ct: the map is not an ASCII vtk file")
    end do
    read(funit,'(a)') line
    if(trim(line)/='DATASET STRUCTURED_POINTS') &
      call mpistop("pfss_ct: the map is not STRUCTURED_POINTS")
    read(funit,*) word,npoints
    read(funit,*) word,spacing
    read(funit,*) word,origin
    read(funit,*) word,total
    ntheta=npoints(1)
    nphi=npoints(2)
    if(npoints(3)/=1 .or. total/=product(npoints)) &
      call mpistop("pfss_ct: the map is not two-dimensional")
    allocate(field(ntheta,nphi))

    ! look for the radial field among the variables, in any order
    found=.false.
    do
      read(funit,'(a)',iostat=stat) line
      if(stat/=0) exit
      if(index(line,'SCALARS')/=1) cycle
      read(line,*) word,name
      read(funit,'(a)') line
      read(funit,*) ((field(i,j),i=1,ntheta),j=1,nphi)
      if(name=='Br' .or. name=='br' .or. name=='b1') then
        found=.true.
        exit
      end if
    end do
    close(funit)
    if(.not.found) call mpistop("pfss_ct: the map has no scalar named Br, br or b1")

    ! the rows: poles included, or half a cell away
    tolerance=1.0d-5*spacing(1)
    nodes=abs(origin(1))<tolerance .and. &
      abs(origin(1)+(ntheta-1)*spacing(1)-dpi)<ntheta*tolerance
    if(.not.nodes) then
      if(abs(origin(1)-0.5d0*spacing(1))>tolerance .or. &
         abs(origin(1)+(ntheta-0.5d0)*spacing(1)-dpi)>ntheta*tolerance) then
        write(*,*) 'pfss_ct: theta from',origin(1),'with step',spacing(1),'and',ntheta,'points'
        call mpistop("pfss_ct: theta is neither on nodes nor on cell centers")
      end if
    end if
    allocate(theta(ntheta))
    do i=1,ntheta
      theta(i)=origin(1)+(i-1)*spacing(1)
    end do
    ! the step in the file may have been rounded
    if(nodes) then
      do i=1,ntheta
        theta(i)=(i-1)*dpi/dble(ntheta-1)
      end do
    else
      do i=1,ntheta
        theta(i)=(dble(i)-0.5d0)*dpi/dble(ntheta)
      end do
    end if

    ! the columns: a whole circle, with or without its last one repeated
    dphi=2.0d0*dpi/dble(nphi)
    if(abs((nphi-1)*spacing(2)-2.0d0*dpi)<1.0d-5*dphi) then
      ! repeated meridian: drop it
      nphi=nphi-1
      dphi=2.0d0*dpi/dble(nphi)
    end if
    if(abs(spacing(2)-dphi)>1.0d-5*dphi) then
      write(*,*) 'pfss_ct: phi step',spacing(2),'for',nphi,'columns'
      call mpistop("pfss_ct: the longitudes do not cover the circle once")
    end if
    allocate(phi(nphi),map(nphi,ntheta))
    do j=1,nphi
      phi(j)=origin(2)+(j-1)*dphi
      do i=1,ntheta
        map(j,i)=field(i,j)
      end do
    end do

    write(*,'(a,i5,a,i5,a,l2)') ' pfss_ct: map of',ntheta,' x',nphi,&
      ' points; rows at the poles:',nodes

  end subroutine read_map

  !> Fine rows and their weights over cos(theta): cell centers, with Fejer's first
  !> rule, which is exact up to a degree of n-1 in cos(theta) for n rows
  subroutine fejer(n,theta,weight)
    use mod_global_parameters, only: dpi

    integer, intent(in) :: n
    double precision, intent(out) :: theta(n), weight(n)

    double precision :: total
    integer :: i, k

    do i=1,n
      theta(i)=(dble(i)-0.5d0)*dpi/dble(n)
      total=1.0d0
      do k=1,n/2
        total=total-2.0d0/dble(4*k**2-1)*dcos(2.0d0*k*theta(i))
      end do
      weight(i)=2.0d0*total/dble(n)
    end do

  end subroutine fejer

  !> Evaluate a function of theta, sampled on the rows of the map, on fine rows.
  !> Even orders are cosine series and odd ones sine series, as across a pole theta
  !> goes to -theta and phi to phi+pi. The series hold degrees up to ntheta-1 (cells)
  !> or ntheta-2 (nodes)
  subroutine to_fine_rows(ntheta,nfine,m,nodes,theta,f,theta_fine,f_fine)
    integer, intent(in) :: ntheta, nfine, m
    logical, intent(in) :: nodes
    double precision, intent(in) :: theta(ntheta), f(ntheta), theta_fine(nfine)
    double precision, intent(out) :: f_fine(nfine)

    double precision :: a, scale
    integer :: i, k, n

    f_fine=0.d0
    if(nodes) then
      n=ntheta-1
    else
      n=ntheta
    end if

    if(mod(m,2)==0) then
      ! cosine series, degrees 0 to n for nodes and 0 to n-1 for cells
      do k=0,merge(n,n-1,nodes)
        a=0.d0
        if(nodes) then
          a=0.5d0*(f(1)*dcos(k*theta(1))+f(ntheta)*dcos(k*theta(ntheta)))
          do i=2,ntheta-1
            a=a+f(i)*dcos(k*theta(i))
          end do
        else
          do i=1,ntheta
            a=a+f(i)*dcos(k*theta(i))
          end do
        end if
        scale=2.0d0/dble(n)
        if(k==0 .or. (nodes .and. k==n)) scale=1.0d0/dble(n)
        a=a*scale
        f_fine=f_fine+a*dcos(k*theta_fine)
      end do
    else
      ! sine series, degrees 1 to n-1 for nodes and 1 to n for cells
      do k=1,merge(n-1,n,nodes)
        a=0.d0
        do i=1,ntheta
          a=a+f(i)*dsin(k*theta(i))
        end do
        scale=2.0d0/dble(n)
        if(.not.nodes .and. k==n) scale=1.0d0/dble(n)
        a=a*scale
        f_fine=f_fine+a*dsin(k*theta_fine)
      end do
    end if

  end subroutine to_fine_rows

  !> Net and unsigned flux of the map, over the solid angle. The net flux is from the
  !> cosine series, and the unsigned from the rows themselves
  subroutine map_flux(ntheta,nphi,theta,nodes,map,net,unsigned)
    use mod_global_parameters, only: dpi

    integer, intent(in) :: ntheta, nphi
    double precision, intent(in) :: theta(ntheta), map(nphi,ntheta)
    logical, intent(in) :: nodes
    double precision, intent(out) :: net, unsigned

    double precision, allocatable :: mean(:), fine(:), theta_fine(:), weight(:)
    double precision :: band
    integer :: i, nfine

    nfine=2*ntheta
    allocate(mean(ntheta),fine(nfine),theta_fine(nfine),weight(nfine))
    do i=1,ntheta
      mean(i)=sum(map(:,i))*2.0d0*dpi/dble(nphi)
    end do
    call fejer(nfine,theta_fine,weight)
    call to_fine_rows(ntheta,nfine,0,nodes,theta,mean,theta_fine,fine)
    net=sum(weight*fine)

    unsigned=0.d0
    do i=1,ntheta
      if(nodes) then
        ! area between the mid-points of the neighbouring rows
        band=dcos(max(theta(i)-0.5d0*dpi/dble(ntheta-1),0.d0))&
          -dcos(min(theta(i)+0.5d0*dpi/dble(ntheta-1),dpi))
      else
        band=2.0d0*dsin(theta(i))*dsin(0.5d0*dpi/dble(ntheta))
      end if
      unsigned=unsigned+band*sum(abs(map(:,i)))*2.0d0*dpi/dble(nphi)
    end do

  end subroutine map_flux

  !> Coefficients of the map, from the exact series of each order in theta
  subroutine coefficients(ntheta,nphi,theta,phi,nodes,map)
    use mod_global_parameters, only: dpi

    integer, intent(in) :: ntheta, nphi
    double precision, intent(in) :: theta(ntheta), phi(nphi), map(nphi,ntheta)
    logical, intent(in) :: nodes

    double precision, allocatable :: fc(:), fs(:), fine_c(:,:), fine_s(:,:)
    double precision, allocatable :: theta_fine(:), weight(:), plm(:,:)
    double precision :: dphi, norm
    integer :: i, l, m, nfine

    ! twice the rows: the product of two functions of degree ntheta-1 is integrated
    nfine=2*ntheta
    allocate(theta_fine(nfine),weight(nfine))
    allocate(fine_c(nfine,0:pfss_ct_lused),fine_s(nfine,0:pfss_ct_lused))
    allocate(fc(ntheta),fs(ntheta))
    allocate(plm(0:pfss_ct_lused,0:pfss_ct_lused))
    call fejer(nfine,theta_fine,weight)
    dphi=2.0d0*dpi/dble(nphi)

    do m=0,pfss_ct_lused
      ! the phase of the first longitude is in phi, and not assumed to be 0
      do i=1,ntheta
        fc(i)=sum(map(:,i)*dcos(m*phi))*dphi
        fs(i)=sum(map(:,i)*dsin(m*phi))*dphi
      end do
      call to_fine_rows(ntheta,nfine,m,nodes,theta,fc,theta_fine,fine_c(:,m))
      call to_fine_rows(ntheta,nfine,m,nodes,theta,fs,theta_fine,fine_s(:,m))
    end do

    pfss_ct_c=0.d0
    pfss_ct_s=0.d0
    do i=1,nfine
      call legendre(pfss_ct_lused,theta_fine(i),plm)
      do m=0,pfss_ct_lused
        norm=1.0d0
        if(m>0) norm=dsqrt(2.0d0)
        do l=m,pfss_ct_lused
          pfss_ct_c(l,m)=pfss_ct_c(l,m)+norm*weight(i)*plm(l,m)*fine_c(i,m)
          if(m>0) pfss_ct_s(l,m)=pfss_ct_s(l,m)+norm*weight(i)*plm(l,m)*fine_s(i,m)
        end do
      end do
    end do

  end subroutine coefficients

  !> Legendre functions with the norm of the complex harmonics, without the
  !> Condon-Shortley phase. p(l,m), zero for m > l
  subroutine legendre(lmax,theta,p)
    use mod_global_parameters, only: dpi

    integer, intent(in) :: lmax
    double precision, intent(in) :: theta
    double precision, intent(out) :: p(0:lmax,0:lmax)

    double precision :: ct, st, ld, md
    integer :: l, m

    ct=dcos(theta)
    st=dsin(theta)
    p=0.d0
    p(0,0)=1.0d0/dsqrt(4.0d0*dpi)
    do m=1,lmax
      p(m,m)=p(m-1,m-1)*st*dsqrt(dble(2*m+1)/dble(2*m))
    end do
    do m=0,lmax-1
      p(m+1,m)=ct*dsqrt(dble(2*m+3))*p(m,m)
      md=dble(m)
      do l=m+2,lmax
        ld=dble(l)
        p(l,m)=dsqrt((4.0d0*ld**2-1.0d0)/(ld**2-md**2))*ct*p(l-1,m)&
          -dsqrt(((2.0d0*ld+1.0d0)*((ld-1.0d0)**2-md**2))/((2.0d0*ld-3.0d0)*(ld**2-md**2)))*p(l-2,m)
      end do
    end do

  end subroutine legendre

  !> Derivative in theta of the functions of legendre, and m*p/sin(theta). Both
  !> are from recurrences and finite on the axis
  subroutine legendre_derivatives(lmax,theta,p,dp,mp)
    integer, intent(in) :: lmax
    double precision, intent(in) :: theta
    double precision, intent(out) :: p(0:lmax,0:lmax), dp(0:lmax,0:lmax), mp(0:lmax,0:lmax)

    double precision :: up, low, high, ld, md
    integer :: l, m

    call legendre(lmax,theta,p)
    dp=0.d0
    mp=0.d0

    do l=1,lmax
      ld=dble(l)
      dp(l,0)=-dsqrt(ld*(ld+1.0d0))*p(l,1)
      do m=1,l
        md=dble(m)
        up=0.d0
        if(m<l) up=p(l,m+1)
        dp(l,m)=0.5d0*(dsqrt((ld+md)*(ld-md+1.0d0))*p(l,m-1)&
          -dsqrt((ld-md)*(ld+md+1.0d0))*up)
        low=p(l-1,m-1)
        high=0.d0
        if(m+1<=l-1) high=p(l-1,m+1)
        mp(l,m)=0.5d0*dsqrt((2.0d0*ld+1.0d0)/(2.0d0*ld-1.0d0))*&
          (dsqrt((ld+md)*(ld+md-1.0d0))*low+dsqrt((ld-md)*(ld-md-1.0d0))*high)
      end do
    end do

  end subroutine legendre_derivatives

  !> chi_l/r and the radial functions at a radius, for the map at r = 1. Beyond
  !> the source surface chi keeps its value there
  subroutine radial_functions(r,chi_over_r,b_r,b_t)
    double precision, intent(in) :: r
    double precision, intent(out) :: chi_over_r(0:pfss_ct_lused)
    double precision, intent(out) :: b_r(0:pfss_ct_lused), b_t(0:pfss_ct_lused)

    double precision :: rin, x, d
    integer :: l

    rin=min(r,pfss_ct_rss)
    chi_over_r(0)=0.d0
    b_r(0)=0.d0
    b_t(0)=0.d0
    do l=1,pfss_ct_lused
      x=(rin/pfss_ct_rss)**(2*l+1)
      d=dble(l+1)+dble(l)*pfss_ct_rss**(-(2*l+1))
      chi_over_r(l)=rin**(-l)*(dble(l+1)+dble(l)*x)/(d*dble(l*(l+1)))/r
      b_r(l)=rin**(-(l+2))*(dble(l+1)+dble(l)*x)/d*(rin/r)**2
      ! the transverse field is zero beyond the source surface
      b_t(l)=0.d0
      if(r<pfss_ct_rss) b_t(l)=-rin**(-(l+2))*(1.0d0-x)/d
    end do

  end subroutine radial_functions
{^IFTHREED

  !> Vector potential on cell edges, for usr_init_vector_potential
  subroutine pfss_ct_vector_potential(ixI^L, ixC^L, xC, A, idir)
    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixC^L, idir
    double precision, intent(in) :: xC(ixI^S,1:ndim)
    double precision, intent(out) :: A(ixI^S)

    double precision :: p(0:pfss_ct_lused,0:pfss_ct_lused), dp(0:pfss_ct_lused,0:pfss_ct_lused)
    double precision :: mp(0:pfss_ct_lused,0:pfss_ct_lused), f(0:pfss_ct_lused,0:pfss_ct_lused)
    double precision :: chi(0:pfss_ct_lused), dummy1(0:pfss_ct_lused), dummy2(0:pfss_ct_lused)
    double precision :: cosm(0:pfss_ct_lused,ixCmin3:ixCmax3), sinm(0:pfss_ct_lused,ixCmin3:ixCmax3)
    double precision :: ac(0:pfss_ct_lused), as(0:pfss_ct_lused)
    double precision :: norm
    integer :: ix1, ix2, ix3, l, m

    A(ixC^S)=0.d0
    if(idir==1) return

    do ix3=ixCmin3,ixCmax3
      do m=0,pfss_ct_lused
        cosm(m,ix3)=dcos(m*xC(ixCmin1,ixCmin2,ix3,3))
        sinm(m,ix3)=dsin(m*xC(ixCmin1,ixCmin2,ix3,3))
      end do
    end do

    do ix2=ixCmin2,ixCmax2
      call legendre_derivatives(pfss_ct_lused,xC(ixCmin1,ix2,ixCmin3,2),p,dp,mp)
      if(idir==2) then
        f=mp
      else
        f=dp
      end if
      do m=0,pfss_ct_lused
        norm=1.0d0
        if(m>0) norm=dsqrt(2.0d0)
        f(:,m)=norm*f(:,m)
      end do

      do ix1=ixCmin1,ixCmax1
        call radial_functions(xC(ix1,ix2,ixCmin3,1),chi,dummy1,dummy2)
        do m=0,pfss_ct_lused
          ac(m)=0.d0
          as(m)=0.d0
          do l=max(m,1),pfss_ct_lused
            ac(m)=ac(m)+chi(l)*f(l,m)*pfss_ct_c(l,m)
            as(m)=as(m)+chi(l)*f(l,m)*pfss_ct_s(l,m)
          end do
        end do
        if(idir==2) then
          ! A_theta = d(chi)/d(phi)/(r sin(theta))
          do ix3=ixCmin3,ixCmax3
            A(ix1,ix2,ix3)=sum(as*cosm(:,ix3)-ac*sinm(:,ix3))
          end do
        else
          ! A_phi = -d(chi)/d(theta)/r
          do ix3=ixCmin3,ixCmax3
            A(ix1,ix2,ix3)=-sum(ac*cosm(:,ix3)+as*sinm(:,ix3))
          end do
        end if
      end do
    end do

  end subroutine pfss_ct_vector_potential

  !> Field at cell centers, for runs without constrained transport
  subroutine pfss_ct_field(ixI^L, ixO^L, B, x)
    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(out) :: B(ixI^S,1:ndir)

    double precision :: p(0:pfss_ct_lused,0:pfss_ct_lused), dp(0:pfss_ct_lused,0:pfss_ct_lused)
    double precision :: mp(0:pfss_ct_lused,0:pfss_ct_lused)
    double precision :: chi(0:pfss_ct_lused), br(0:pfss_ct_lused), bt(0:pfss_ct_lused)
    double precision :: cosm(0:pfss_ct_lused,ixOmin3:ixOmax3), sinm(0:pfss_ct_lused,ixOmin3:ixOmax3)
    double precision :: rc(0:pfss_ct_lused), rs(0:pfss_ct_lused), tc(0:pfss_ct_lused), ts(0:pfss_ct_lused)
    double precision :: pc(0:pfss_ct_lused), ps_(0:pfss_ct_lused)
    double precision :: norm
    integer :: ix1, ix2, ix3, l, m

    do ix3=ixOmin3,ixOmax3
      do m=0,pfss_ct_lused
        cosm(m,ix3)=dcos(m*x(ixOmin1,ixOmin2,ix3,3))
        sinm(m,ix3)=dsin(m*x(ixOmin1,ixOmin2,ix3,3))
      end do
    end do

    do ix2=ixOmin2,ixOmax2
      call legendre_derivatives(pfss_ct_lused,x(ixOmin1,ix2,ixOmin3,2),p,dp,mp)
      do ix1=ixOmin1,ixOmax1
        call radial_functions(x(ix1,ix2,ixOmin3,1),chi,br,bt)
        do m=0,pfss_ct_lused
          norm=1.0d0
          if(m>0) norm=dsqrt(2.0d0)
          rc(m)=0.d0
          rs(m)=0.d0
          tc(m)=0.d0
          ts(m)=0.d0
          pc(m)=0.d0
          ps_(m)=0.d0
          do l=max(m,1),pfss_ct_lused
            rc(m)=rc(m)+norm*br(l)*p(l,m)*pfss_ct_c(l,m)
            rs(m)=rs(m)+norm*br(l)*p(l,m)*pfss_ct_s(l,m)
            tc(m)=tc(m)+norm*bt(l)*dp(l,m)*pfss_ct_c(l,m)
            ts(m)=ts(m)+norm*bt(l)*dp(l,m)*pfss_ct_s(l,m)
            pc(m)=pc(m)+norm*bt(l)*mp(l,m)*pfss_ct_s(l,m)
            ps_(m)=ps_(m)-norm*bt(l)*mp(l,m)*pfss_ct_c(l,m)
          end do
        end do
        do ix3=ixOmin3,ixOmax3
          B(ix1,ix2,ix3,1)=sum(rc*cosm(:,ix3)+rs*sinm(:,ix3))
          B(ix1,ix2,ix3,2)=sum(tc*cosm(:,ix3)+ts*sinm(:,ix3))
          B(ix1,ix2,ix3,3)=sum(pc*cosm(:,ix3)+ps_*sinm(:,ix3))
        end do
      end do
    end do

  end subroutine pfss_ct_field
}

end module mod_pfss_ct

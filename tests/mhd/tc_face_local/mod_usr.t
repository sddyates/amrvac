! Tests of the face-local options of anisotropic thermal conduction (tc_alpha, tc_face_kappa)
! in spherical coordinates, with B frozen (flux_scheme='nul', B in B0) so that the change of
! e over one step is the conduction operator alone.
!
! test_case='operator': background T(r) plus a grid-scale pattern dT. With dtpar below the
!   explicit conduction limit RKL2 takes one stage, forward Euler, so (e1-e0)/dt is the
!   discrete conduction operator Q of the code.
!   pert_type 1: (-1)**k h(r), alternating in phi (3D)
!             2: cos(2 pi k/8) h(r), smooth in phi (3D)
!             3: (-1)**j h(r), alternating in theta
!             4: (-1)**i, alternating in r
! test_case='ring': 2D (r,theta), circular field lines about (ring_xc, ring_zc) in the
!   meridional plane and a hot arc on them (Parrish and Stone 2005, Sharma and Hammett 2007).
!   ring_sigma > 0 replaces the sharp edges by Gaussians, of width ring_sigma across the field
!   and ring_dpsi_deg along it; ring_full makes the ring uniform along the field, an exact
!   steady state.
! test_case='front': 3D, a hot box with a 1/front_ratio contrast over about two cells,
!   oblique field.
! test_case='checkerboard': a T checkerboard on a linear background along direction 1, in 2D
!   Cartesian (geometry='cartesian', cells alternate in x and y) or 3D spherical coordinates
!   (cells alternate in r and phi).
!   pert_type 1: (-1)**(i+k) h(i), h = 1 in the middle half of the domain and 0 at its ends
!             2: (-1)**k, alternating across direction 1 only, no envelope
!   grad_cell2 adds a background gradient along direction 2 (2D; needs typeboundary 'special'
!   there too), and h then also falls to 0 at the ends of direction 2
! Ghost cells hold the analytic state (typeboundary 'special'), so faces on the domain edge
! see the same pattern as the interior.
module mod_usr
  use mod_mhd
  use mod_eos, only: eos
  implicit none

  character(len=std_len) :: test_case='operator'
  character(len=std_len) :: geometry='spherical'
  ! background T(r): 'linear' from T_inner to T_outer, 'coronal' T_inner -> T_peak -> T_inner
  character(len=std_len) :: bg_type='linear'
  double precision :: T_inner=1.d0, T_outer=2.d0, T_peak=1.8d0
  integer :: pert_type=0
  double precision :: pert_amp=0.d0
  ! checkerboard: change of the background T per cell along direction 1, and T at mid-domain
  double precision :: grad_cell=0.d0, grad_cell2=0.d0, T_mid=1.d0
  ! h(r) is sin**4 on (pert_r1, pert_r2) and zero outside, C3 so the analytic
  ! operator of the pattern is smooth
  double precision :: pert_r1=1.4d0, pert_r2=2.6d0
  ! field direction (cos chi, sin chi, b_phi) in the local (r, theta, phi) frame, normalised
  double precision :: b_chi_deg=0.d0, b_phi=0.d0, B_amp=1.d0
  double precision :: ring_xc=2.d0, ring_zc=0.d0, ring_rin=0.5d0, ring_rout=0.7d0
  double precision :: ring_psi0_deg=45.d0, ring_dpsi_deg=15.d0
  double precision :: ring_T_low=10.d0, ring_T_high=12.d0, ring_sigma=0.d0
  logical :: ring_full=.false.
  double precision :: front_ratio=100.d0, front_T_high=1.d0
  double precision :: front_rc=2.d0, front_dr=0.2d0, front_dth_deg=8.d0, front_dph_deg=8.d0
  ! tanh half-width of the front in cells
  double precision :: front_width_cells=1.d0

contains

  subroutine usr_params_read(files)
    character(len=*), intent(in) :: files(:)
    integer :: n

    namelist /usr_list/ test_case, bg_type, T_inner, T_outer, T_peak, pert_type, pert_amp, &
         pert_r1, pert_r2, b_chi_deg, b_phi, B_amp, ring_xc, ring_zc, ring_rin, ring_rout, &
         ring_psi0_deg, ring_dpsi_deg, ring_T_low, ring_T_high, ring_sigma, ring_full, front_ratio, front_T_high, &
         geometry, grad_cell, grad_cell2, T_mid, front_rc, front_dr, front_dth_deg, front_dph_deg, front_width_cells

    do n = 1, size(files)
      open(unitpar, file=trim(files(n)), status="old")
      read(unitpar, usr_list, end=111)
111   close(unitpar)
    end do

  end subroutine usr_params_read

  subroutine usr_init()
    unit_length        = 6.96d10 ! cm, solar radius
    unit_temperature   = 1.d6    ! K
    unit_numberdensity = 1.d8    ! cm^-3

    call usr_params_read(par_files)

    usr_init_one_grid => initonegrid_usr
    usr_special_bc    => specialbound_usr
    usr_set_B0        => specialset_B0
    usr_aux_output    => specialvar_output
    usr_add_aux_names => specialvarnames_output

    select case(geometry)
    case('spherical')
      call set_coordinate_system("spherical")
    case('cartesian')
      call set_coordinate_system("Cartesian_2D")
    case default
      call mpistop("tc_face_local: unknown geometry")
    end select
    call mhd_activate()

  end subroutine usr_init

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    double precision :: Te(ixI^S)
    logical, save :: first=.true.

    if(first .and. mype==0) then
      print *,'tc_face_local: test_case=',trim(test_case),' bg_type=',trim(bg_type), &
           ' pert_type=',pert_type,' pert_amp=',pert_amp
      first=.false.
    end if

    call get_T(ixI^L,ixO^L,x,Te)
    w(ixO^S,rho_)=1.d0
    ! the fully ionised EoS has RR=1, so p=rho*T in code units
    w(ixO^S,p_)=w(ixO^S,rho_)*Te(ixO^S)
    w(ixO^S,mom(:))=0.d0
    w(ixO^S,mag(:))=0.d0
    if(mhd_glm) w(ixO^S,psi_)=0.d0

    call eos%to_conserved(ixI^L,ixO^L,w,x)

  end subroutine initonegrid_usr

  subroutine get_T(ixI^L,ixO^L,x,Te)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(out) :: Te(ixI^S)

    double precision :: hr(ixI^S), sgn(ixI^S), xm(ixI^S), zm(ixI^S), dist(ixI^S), psi(ixI^S)
    double precision :: s(ixI^S), s2(ixI^S), width^D, rmin, rmax
    integer :: icell(ixI^S), jcell(ixI^S)

    rmin=xprobmin1
    rmax=xprobmax1

    select case(test_case)
    case('operator')
      select case(bg_type)
      case('linear')
        Te(ixO^S)=T_inner+(T_outer-T_inner)*(x(ixO^S,1)-rmin)/(rmax-rmin)
      case('coronal')
        Te(ixO^S)=T_inner+(T_peak-T_inner)*dsin(dpi*(x(ixO^S,1)-rmin)/(rmax-rmin))
      case default
        call mpistop("tc_face_local: unknown bg_type")
      end select

      s(ixO^S)=(x(ixO^S,1)-pert_r1)/(pert_r2-pert_r1)
      where(s(ixO^S)>0.d0 .and. s(ixO^S)<1.d0)
        hr(ixO^S)=dsin(dpi*s(ixO^S))**4
      elsewhere
        hr(ixO^S)=0.d0
      end where

      select case(pert_type)
      case(0)
        sgn(ixO^S)=0.d0
     {^IFTHREED
      case(1)
        call global_index(ixI^L,ixO^L,x,3,icell)
        sgn(ixO^S)=dble(1-2*modulo(icell(ixO^S),2))*hr(ixO^S)
      case(2)
        call global_index(ixI^L,ixO^L,x,3,icell)
        sgn(ixO^S)=dcos(2.d0*dpi*dble(icell(ixO^S))/8.d0)*hr(ixO^S)
     }
      case(3)
        call global_index(ixI^L,ixO^L,x,2,icell)
        sgn(ixO^S)=dble(1-2*modulo(icell(ixO^S),2))*hr(ixO^S)
      case(4)
        call global_index(ixI^L,ixO^L,x,1,icell)
        sgn(ixO^S)=dble(1-2*modulo(icell(ixO^S),2))
      case default
        call mpistop("tc_face_local: pert_type not available in this dimension")
      end select
      Te(ixO^S)=Te(ixO^S)+pert_amp*sgn(ixO^S)

    case('checkerboard')
      call global_index(ixI^L,ixO^L,x,1,icell)
      call global_index(ixI^L,ixO^L,x,ndim,jcell)
      ! s: position along direction 1, 0 to 1 over the domain
      s(ixO^S)=(dble(icell(ixO^S))+0.5d0)/dble(domain_nx1)
      Te(ixO^S)=T_mid+grad_cell*dble(domain_nx1)*(s(ixO^S)-0.5d0)
     {^IFTWOD
      s2(ixO^S)=(dble(jcell(ixO^S))+0.5d0)/dble(domain_nx2)
      Te(ixO^S)=Te(ixO^S)+grad_cell2*dble(domain_nx2)*(s2(ixO^S)-0.5d0)
     }
      select case(pert_type)
      case(0)
        sgn(ixO^S)=0.d0
      case(1)
        ! distance from the nearer end: h rises from 0 at 1/8 to 1 at 1/4 as sin**2
        hr(ixO^S)=min(max((0.5d0-dabs(s(ixO^S)-0.5d0)-0.125d0)/0.125d0,0.d0),1.d0)
        hr(ixO^S)=dsin(0.5d0*dpi*hr(ixO^S))**2
       {^IFTWOD
        if(grad_cell2/=0.d0) then
          s2(ixO^S)=min(max((0.5d0-dabs(s2(ixO^S)-0.5d0)-0.125d0)/0.125d0,0.d0),1.d0)
          hr(ixO^S)=hr(ixO^S)*dsin(0.5d0*dpi*s2(ixO^S))**2
        end if
       }
        sgn(ixO^S)=dble(1-2*modulo(icell(ixO^S)+jcell(ixO^S),2))*hr(ixO^S)
      case(2)
        sgn(ixO^S)=dble(1-2*modulo(jcell(ixO^S),2))
      case default
        call mpistop("tc_face_local: pert_type not available for the checkerboard")
      end select
      Te(ixO^S)=Te(ixO^S)+pert_amp*sgn(ixO^S)

    case('ring')
      xm(ixO^S)=x(ixO^S,1)*dsin(x(ixO^S,2))
      zm(ixO^S)=x(ixO^S,1)*dcos(x(ixO^S,2))
      dist(ixO^S)=dsqrt((xm(ixO^S)-ring_xc)**2+(zm(ixO^S)-ring_zc)**2)
      psi(ixO^S)=datan2(zm(ixO^S)-ring_zc,xm(ixO^S)-ring_xc)
      Te(ixO^S)=ring_T_low
      where(dist(ixO^S)>ring_rin .and. dist(ixO^S)<ring_rout .and. &
            dabs(psi(ixO^S)-ring_psi0_deg*dpi/180.d0)<ring_dpsi_deg*dpi/180.d0)
        Te(ixO^S)=ring_T_high
      end where
      if(ring_sigma>0.d0) then
        s(ixO^S)=dexp(-0.5d0*((dist(ixO^S)-0.5d0*(ring_rin+ring_rout))/ring_sigma)**2)
        if(.not.ring_full) s(ixO^S)=s(ixO^S) &
            *dexp(-0.5d0*((psi(ixO^S)*180.d0/dpi-ring_psi0_deg)/ring_dpsi_deg)**2)
        Te(ixO^S)=ring_T_low+(ring_T_high-ring_T_low)*s(ixO^S)
      end if

   {^IFTHREED
    case('front')
      ! product of tanh steps in r, theta and phi: about 2 cells from T_low to T_high
      width1=front_width_cells*(xprobmax1-xprobmin1)/dble(domain_nx1)
      width2=front_width_cells*(xprobmax2-xprobmin2)/dble(domain_nx2)
      width3=front_width_cells*(xprobmax3-xprobmin3)/dble(domain_nx3)
      s(ixO^S)=0.25d0*(1.d0-dtanh((dabs(x(ixO^S,1)-front_rc)-front_dr)/width1)) &
          *(1.d0-dtanh((dabs(x(ixO^S,2)-0.5d0*dpi)-front_dth_deg*dpi/180.d0)/width2)) &
          *0.5d0*(1.d0-dtanh((dabs(x(ixO^S,3)-0.5d0*(xprobmin3+xprobmax3)) &
          -front_dph_deg*dpi/180.d0)/width3))
      Te(ixO^S)=front_T_high/front_ratio+(front_T_high-front_T_high/front_ratio)*s(ixO^S)
   }
    case default
      call mpistop("tc_face_local: unknown test_case")
    end select

  end subroutine get_T

  !> Index of each cell in the level-1 domain along direction idim, counted from 0 at the
  !> first interior cell; ghost cells get -1, -2, ... and domain_nx, ..., so the patterns
  !> carry on into them unchanged.
  subroutine global_index(ixI^L,ixO^L,x,idim,icell)
    integer, intent(in) :: ixI^L, ixO^L, idim
    double precision, intent(in) :: x(ixI^S,1:ndim)
    integer, intent(out) :: icell(ixI^S)

    double precision :: dxg, xmin

    select case(idim)
    case(1)
      dxg=(xprobmax1-xprobmin1)/dble(domain_nx1)
      xmin=xprobmin1
    {^NOONED
    case(2)
      dxg=(xprobmax2-xprobmin2)/dble(domain_nx2)
      xmin=xprobmin2
    }
    {^IFTHREED
    case(3)
      dxg=(xprobmax3-xprobmin3)/dble(domain_nx3)
      xmin=xprobmin3
    }
    end select
    icell(ixO^S)=floor((x(ixO^S,idim)-xmin)/dxg)

  end subroutine global_index

  subroutine specialbound_usr(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer, intent(in) :: ixO^L, iB, ixI^L
    double precision, intent(in) :: qdt, qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    call initonegrid_usr(ixI^L,ixO^L,w,x)

  end subroutine specialbound_usr

  subroutine specialset_B0(ixI^L,ixO^L,x,wB0)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: wB0(ixI^S,1:ndir)

    double precision :: xm(ixI^S), zm(ixI^S), dist(ixI^S), tx(ixI^S), tz(ixI^S)
    double precision :: bvec(3), chi

    select case(test_case)
    case('ring')
      ! unit tangent of circles about (ring_xc, ring_zc) in the (x, z) meridional plane,
      ! projected on e_r = (sin theta, cos theta) and e_theta = (cos theta, -sin theta)
      xm(ixO^S)=x(ixO^S,1)*dsin(x(ixO^S,2))
      zm(ixO^S)=x(ixO^S,1)*dcos(x(ixO^S,2))
      dist(ixO^S)=max(dsqrt((xm(ixO^S)-ring_xc)**2+(zm(ixO^S)-ring_zc)**2),1.d-12)
      tx(ixO^S)=-(zm(ixO^S)-ring_zc)/dist(ixO^S)
      tz(ixO^S)=(xm(ixO^S)-ring_xc)/dist(ixO^S)
      wB0(ixO^S,1)=wB0(ixO^S,1)+B_amp*(tx(ixO^S)*dsin(x(ixO^S,2))+tz(ixO^S)*dcos(x(ixO^S,2)))
      wB0(ixO^S,2)=wB0(ixO^S,2)+B_amp*(tx(ixO^S)*dcos(x(ixO^S,2))-tz(ixO^S)*dsin(x(ixO^S,2)))
    case default
      chi=b_chi_deg*dpi/180.d0
      bvec(1)=dcos(chi)
      bvec(2)=dsin(chi)
      bvec(3)=b_phi
      if(ndir<3) bvec(3)=0.d0
      bvec=bvec/dsqrt(sum(bvec**2))
      wB0(ixO^S,1)=wB0(ixO^S,1)+B_amp*bvec(1)
      wB0(ixO^S,2)=wB0(ixO^S,2)+B_amp*bvec(2)
      if(ndir==3) wB0(ixO^S,3)=wB0(ixO^S,3)+B_amp*bvec(3)
    end select

  end subroutine specialset_B0

  subroutine specialvar_output(ixI^L,ixO^L,w,x,normconv)
    integer, intent(in) :: ixI^L,ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision :: w(ixI^S,nw+nwauxio)
    double precision :: normconv(0:nw+nwauxio)

    double precision :: wlocal(ixI^S,1:nw), pth(ixI^S)

    wlocal(ixI^S,1:nw)=w(ixI^S,1:nw)
    call eos%get_thermal_pressure(wlocal,x,ixI^L,ixO^L,pth)
    w(ixO^S,nw+1)=pth(ixO^S)/wlocal(ixO^S,rho_)

  end subroutine specialvar_output

  subroutine specialvarnames_output(varnames)
    character(len=*) :: varnames

    varnames='Te'

  end subroutine specialvarnames_output

end module mod_usr

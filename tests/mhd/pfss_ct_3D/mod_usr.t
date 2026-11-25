! PFSS with constrained transport: the field of a small map in uniform gas.
module mod_usr
  use mod_mhd
  use mod_pfss_ct
  implicit none

contains

  subroutine usr_init()

    call set_coordinate_system('spherical_3D')

    unit_length        = 6.957d10
    unit_temperature   = 1.d6
    unit_numberdensity = 1.d9

    usr_set_parameters        => initglobaldata_usr
    usr_init_one_grid         => initonegrid_usr
    usr_init_vector_potential => pfss_ct_vector_potential

    call mhd_activate()

  end subroutine usr_init

  subroutine initglobaldata_usr

    pfss_ct_rss = 2.5d0
    call pfss_ct_init('map.vtk')

  end subroutine initglobaldata_usr

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
    integer, intent(in)             :: ixI^L,ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    w(ixO^S,p_)=1.d0
    call b_from_vector_potential(ixGs^LL,ixI^L,ixO^L,block%ws,x)
    call mhd_face_to_center(ixO^L,block)
    call mhd_to_conserved(ixI^L,ixO^L,w,x)

  end subroutine initonegrid_usr

end module mod_usr

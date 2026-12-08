module mod_dt
  implicit none
  private
  public :: setdt

contains
  !>setdt  - set dt for all levels between levmin and levmax. 
  !>         dtpar>0  --> use fixed dtpar for all level
  !>         dtpar<=0 --> determine CFL limited timestep 
  subroutine setdt()
    use mod_global_parameters
    use mod_physics
    use mod_usr_methods, only: usr_get_dt
    use mod_supertimestepping, only: set_dt_sts_ncycles, is_sts_initialized, sourcetype_sts,sourcetype_sts_split, &
                                     sts_diag_values
    use mod_comm_lib, only: mpistop

    integer :: iigrid, igrid, ncycle, ncycle2, ifile, idim
    double precision   :: dtnew, qdtnew, dtmin_mype, factor, dx^D, dxmin^D
    double precision   :: dtmax, dxmin, cmax_mype
    double precision   :: tco_mype, tco_global, Tmax_mype, T_peak
    double precision   :: trac_alfa, trac_dmax, trac_tau, T_bott
    integer, parameter :: niter_print = 2000

    ! dt_diagnose: each limit on dt, per block (set inside getdt_courant_and_phys),
    ! per rank and global, with the cell that sets the Courant limit
    double precision :: dtcour_blk, dtphys_blk, xcour_blk(1:ndim)
    double precision :: dtcour_mype, dtphys_mype, dtusr_mype, xcour_mype(1:ndim)
    double precision :: dtcour_g, dtphys_g, dtusr_g, xcour_g(1:ndim), dtout_g
    double precision :: dt_before_sts
    double precision :: pair_mype(2), pair_min(2)

    ! Every limit is recorded only at the steps that write a row of dt_diag.log.
    ! it is the same on every rank, so the collectives below stay matched.
    dt_diag_step = dt_diagnose .and. mod(it, ditdiagnose) == 0

    dtcour_mype = bigdouble
    dtphys_mype = bigdouble
    dtusr_mype  = bigdouble
    xcour_mype  = zero
    if (dtpar<=zero) then
      dtmin_mype  = bigdouble
      cmax_mype   = zero
      tco_mype    = zero
      Tmax_mype   = zero
      !$OMP PARALLEL DO PRIVATE(igrid,qdtnew,dtnew,dx^D,dtcour_blk,dtphys_blk,xcour_blk) REDUCTION(min:dtmin_mype) REDUCTION(max:cmax_mype)
      do iigrid=1,igridstail_active; igrid=igrids_active(iigrid);
        dtnew=bigdouble
        dx^D=rnode(rpdx^D_,igrid);
        ^D&dxlevel(^D)=rnode(rpdx^D_,igrid);
        block=>ps(igrid)
        if(local_timestep) then
          ps(igrid)%dt(ixM^T)=bigdouble
        endif
        call getdt_courant_and_phys(ps(igrid)%w,ixG^LL,ixM^LL,qdtnew,dx^D,ps(igrid)%x,&
             cmax_mype)
        dtnew=min(dtnew,qdtnew)
        if (dt_diag_step) then
          !$OMP CRITICAL(dt_diag_courant)
          if (dtcour_blk<dtcour_mype) then
            dtcour_mype = dtcour_blk
            xcour_mype  = xcour_blk
          end if
          dtphys_mype = min(dtphys_mype,dtphys_blk)
          !$OMP END CRITICAL(dt_diag_courant)
        end if

!        call phys_get_dt(ps(igrid)%w,ixG^LL,ixM^LL,qdtnew,dx^D,ps(igrid)%x)
!        dtnew=min(dtnew,qdtnew)

        if (associated(usr_get_dt)) then
           call usr_get_dt(ps(igrid)%w,ixG^LL,ixM^LL,qdtnew,dx^D,ps(igrid)%x)
           dtnew          = min(dtnew,qdtnew)
           if (dt_diag_step) then
             !$OMP CRITICAL(dt_diag_usr)
             dtusr_mype = min(dtusr_mype,qdtnew)
             !$OMP END CRITICAL(dt_diag_usr)
           end if
        end if
        dtmin_mype     = min(dtmin_mype,dtnew)
      end do
      !$OMP END PARALLEL DO
    else
       dtmin_mype=dtpar
    end if
  
    if (dtmin_mype<dtmin) then
       write(unitterm,*)"Error: Time step too small!", dtmin_mype
       write(unitterm,*)"on processor:", mype, "at time:", global_time," step:", it
       write(unitterm,*)"Lower limit of time step:", dtmin
       crash=.true.
    end if
  
    if (slowsteps>it-it_init+1) then
       factor=one-(one-dble(it-it_init+1)/dble(slowsteps))**2
       dtmin_mype=dtmin_mype*factor
    end if
  
    if(final_dt_reduction)then
       !if (dtmin_mype>time_max-global_time) then
       !   write(unitterm,*)"WARNING final timestep artificially reduced!"
       !   write(unitterm,*)"on processor:", mype, "at time:", global_time," step:", it
       !endif
       if(time_max-global_time<=dtmin) then
          !write(unitterm,*)'Forcing to leave timeloop as time is reached!'
          final_dt_exit=.true.
       endif
       dtmin_mype=min(dtmin_mype,time_max-global_time)
    end if
  
    if (dtpar<=zero) then
       call MPI_ALLREDUCE(dtmin_mype,dt,1,MPI_DOUBLE_PRECISION,MPI_MIN, &
                          icomm,ierrmpi)
    else
       dt=dtmin_mype
    end if

    if (dt_diag_step) then
       ! The rank holding the cell that sets the Courant limit sends its position.
       pair_mype(1) = dtcour_mype
       pair_mype(2) = dble(mype)
       call MPI_ALLREDUCE(pair_mype,pair_min,1,MPI_2DOUBLE_PRECISION,MPI_MINLOC,icomm,ierrmpi)
       dtcour_g = pair_min(1)
       xcour_g  = xcour_mype
       call MPI_BCAST(xcour_g,ndim,MPI_DOUBLE_PRECISION,nint(pair_min(2)),icomm,ierrmpi)
       call MPI_ALLREDUCE(dtphys_mype,dtphys_g,1,MPI_DOUBLE_PRECISION,MPI_MIN,icomm,ierrmpi)
       call MPI_ALLREDUCE(dtusr_mype,dtusr_g,1,MPI_DOUBLE_PRECISION,MPI_MIN,icomm,ierrmpi)
       dtout_g = bigdouble
    end if

    if(any(dtsave(1:nfile)<bigdouble).or.any(tsave(isavet(1:nfile),1:nfile)<bigdouble))then
       dtmax = minval(ceiling(global_time/dtsave(1:nfile))*dtsave(1:nfile))-global_time
       do ifile=1,nfile
          dtmax = min(tsave(isavet(ifile),ifile)-global_time,dtmax)
       end do
       if(dtmax > smalldouble)then
         dt=min(dt,dtmax)
         if (dt_diag_step) dtout_g = dtmax
       else
         ! dtmax=0 means dtsave is divisible by global_time
         dt=min(dt,minval(dtsave(1:nfile)))
         if (dt_diag_step) dtout_g = minval(dtsave(1:nfile))
       end if
    end if
    dt_before_sts = dt
  
    if(mype==0) then
      if(any(dtsave(1:nfile)<dt)) then
        write(unitterm,*) 'Warning: timesteps: ',dt,' exceeding output intervals ', dtsave(1:nfile)
      endif
    endif   
    if(is_sts_initialized()) then
      if(sourcetype_sts .eq. sourcetype_sts_split) then
        qdtnew = 0.5d0 * dt 
        if (set_dt_sts_ncycles(qdtnew)) then
          dt = 2.d0*qdtnew
          !a quick way to print the reduction of time only every niter_print iterations
          !Note that niter_print is a parameter variable hardcoded to the value of 200
          if(mype==0 .and. mod(it-1, niter_print) .eq. 0) then
            write(*,*) 'Max number of STS cycles exceeded, reducing dt to',dt
          endif
        endif  
      else
        if(set_dt_sts_ncycles(dt))then
         if(mype==0 .and. mod(it-1, niter_print) .eq. 0) then
           write(*,*) 'Max number of STS cycles exceeded, reducing dt to',dt
         endif
        endif
      endif
    endif
    if (dt_diag_step) call write_dt_diag()
  
    ! global Lax-Friedrich finite difference flux splitting needs fastest wave-speed
    ! so does GLM: 
    if(need_global_cmax)   call MPI_ALLREDUCE(cmax_mype,  cmax_global,  1,&
         MPI_DOUBLE_PRECISION,MPI_MAX,icomm,ierrmpi)
  
    ! transition region adaptive thermal conduction (Johnston 2019 ApJL, 873, L22)
    ! transition region adaptive thermal conduction (Johnston 2020 A&A, 635, 168)
    if(phys_trac) then
      T_bott=2.d4/unit_temperature
      call MPI_ALLREDUCE(Tmax_mype,T_peak,1,MPI_DOUBLE_PRECISION,&
           MPI_MAX,icomm,ierrmpi)
      if(phys_trac_type==1) then
        !> 1D TRAC method
        trac_dmax=0.1d0
        trac_tau=1.d0/unit_time
        trac_alfa=trac_dmax**(dt/trac_tau)
        tco_global=zero
        {^IFONED
        call MPI_ALLREDUCE(tco_mype,tco_global,1,MPI_DOUBLE_PRECISION,&
             MPI_MAX,icomm,ierrmpi)
        }
      endif
      if(.not. associated(phys_trac_after_setdt)) call mpistop("phys_trac_after_setdt not set")
      ! trac_alfa,tco_global are set only for phys_trac_type=1, should not be a problem when not initialized
      ! side effect of modifying T_bott from mod_trac -> T_bott sent as param
      call phys_trac_after_setdt(tco_global,trac_alfa,T_peak, T_bott)
    end if 
  
    contains

      !> dt_diagnose: one row per call of setdt in <basename>dt_diag.log, written
      !> by rank 0. 1e99 means that limit is not active.
      subroutine write_dt_diag()
        integer, parameter :: nmax_sts = 8
        integer, save :: unit_diag
        ! newunit gives negative unit numbers, so the unit cannot flag the first call
        logical, save :: opened = .false.
        integer :: nterms, iterm, idims, s_sts(nmax_sts)
        double precision :: dt_expl(nmax_sts), x_expl(1:ndim,nmax_sts)
        double precision :: cell_expl(ndt_diag_cell,nmax_sts)
        logical :: capped(nmax_sts)
        character(len=1024) :: filename
        ! Column names of the limiting cell, in the layout of dt_diag_cell
        character(len=8), parameter :: cell_names(ndt_diag_cell) = [character(len=8) :: &
             'lim_dir', 'cx1', 'cx2', 'cx3', 'dt_dir1', 'dt_dir2', 'dt_dir3', 'T_K', &
             'rho_cgs', 'b1', 'b2', 'b3', 'ds1', 'ds2', 'ds3', 'kappa']
        integer :: icell

        call sts_diag_values(nmax_sts, nterms, dt_expl, s_sts, capped, x_expl, cell_expl)
        if (mype /= 0) return

        if (.not. opened) then
          opened = .true.
          filename = trim(base_filename)//'dt_diag.log'
          open(newunit=unit_diag, file=trim(filename), status='replace', action='write')
          write(unit_diag,'(a)') '# dt limits in code units; 1e99 = limit not active. dt_before_sts:'// &
               ' min of Courant, phys, usr and the output time, after slowsteps.'
          write(unit_diag,'(a)') '# STS term k: dt_expl (explicit parabolic limit, times sts_dtpar),'// &
               ' s (cycles per STS application; with sourcetype_sts split, two applications'// &
               ' of dt/2 per step), capped (1 if sts_ncycles lowered dt), x_expl (centre of'// &
               ' the limiting block). x_courant: the cell that sets dt_courant.'
          write(unit_diag,'(a)') '# Then the limiting cell of that block: lim_dir (direction that'// &
               ' sets the limit), cx (its position), dt_dir (explicit dt of each direction in the'// &
               ' block, before /ndim and sts_dtpar), T_K, rho_cgs, b (unit vector of B), ds (cell'// &
               ' widths, code units), kappa (parallel conductivity, code units).'
          write(unit_diag,'(a)',advance='no') '# it time dt dt_courant'
          do idims = 1, ndim
            write(unit_diag,'(a,i0)',advance='no') ' x_courant', idims
          end do
          write(unit_diag,'(a)',advance='no') ' dt_phys dt_usr dt_output dt_before_sts'
          do iterm = 1, nterms
            write(unit_diag,'(3(a,i0))',advance='no') ' dt_expl', iterm, ' s', iterm, ' capped', iterm
            do idims = 1, ndim
              write(unit_diag,'(2(a,i0))',advance='no') ' x_expl', iterm, '_', idims
            end do
            do icell = 1, ndt_diag_cell
              write(unit_diag,'(1x,a,a,i0)',advance='no') trim(cell_names(icell)), '_', iterm
            end do
          end do
          write(unit_diag,'(a)') ''
        end if

        write(unit_diag,'(i10,3(1x,es16.8))',advance='no') it, global_time, dt, dtcour_g
        do idims = 1, ndim
          write(unit_diag,'(1x,es16.8)',advance='no') xcour_g(idims)
        end do
        write(unit_diag,'(4(1x,es16.8))',advance='no') dtphys_g, dtusr_g, dtout_g, dt_before_sts
        do iterm = 1, nterms
          write(unit_diag,'(1x,es16.8,1x,i6,1x,i1)',advance='no') dt_expl(iterm), s_sts(iterm), &
               merge(1, 0, capped(iterm))
          do idims = 1, ndim
            write(unit_diag,'(1x,es16.8)',advance='no') x_expl(idims,iterm)
          end do
          do icell = 1, ndt_diag_cell
            write(unit_diag,'(1x,es16.8)',advance='no') cell_expl(icell,iterm)
          end do
        end do
        write(unit_diag,'(a)') ''
        flush(unit_diag)

      end subroutine write_dt_diag

      !> compute CFL limited dt (for variable time stepping)
      subroutine getdt_courant_and_phys(w,ixI^L,ixO^L,dtnew,dx^D,x,cmax_mype)
        use mod_global_parameters
        use mod_physics, only: phys_get_cmax, &
                               phys_get_tcutoff,phys_get_auxiliary, phys_to_primitive
        use mod_ring_average, only: ring_average, ring_average_courant, ra_dim_phi, &
                                    ring_average_chunk_width
  
        integer, intent(in) :: ixI^L, ixO^L
        double precision, intent(in) :: x(ixI^S,1:ndim)
        double precision, intent(in)    :: dx^D
        double precision, intent(inout) :: w(ixI^S,1:nw), dtnew, cmax_mype
  
        double precision :: courantmax, dxinv(1:ndim), courantmaxtot, courantmaxtots
        double precision :: cmax(ixI^S), cmaxtot(ixI^S), wprim(ixI^S,1:nw), dsc(ixI^S)
        double precision :: tco_local, Tmax_local
        double precision :: dtnewphys
        integer :: idims
        integer :: hxO^L
        integer :: iloc(1:ndim), ixc^D

        dtnew=bigdouble
  
        ! local timestep dt has to be calculated in the 
        ! extended region because of the calculation from the
        ! div fluxes in mod_finite_volume
        if(local_timestep) then
          hxOmin^D=ixOmin^D-1; 
          hxOmax^D=ixOmax^D; 
        else
          hxOmin^D=ixOmin^D; 
          hxOmax^D=ixOmax^D; 
        end if
  
        ! use primitive variables to get sound speed faster
        wprim=w
        call phys_to_primitive(ixI^L,ixI^L,wprim,x)

        if(phys_trac) then
          call phys_get_tcutoff(ixI^L,ixO^L,wprim,x,tco_local,Tmax_local)
          {^IFONED tco_mype=max(tco_mype,tco_local) }
          Tmax_mype=max(Tmax_mype,Tmax_local)
        end if
  
        ! these are also calculated in hxO because of local timestep
        if(nwaux>0) call phys_get_auxiliary(ixI^L,hxO^L,w,x)
  
        select case (type_courant)
        case (type_maxsum)
          if(slab_uniform) then
            ^D&dxinv(^D)=one/dx^D;
            do idims=1,ndim
              call phys_get_cmax(wprim,x,ixI^L,hxO^L,idims,cmax)
              if(need_global_cmax) cmax_mype = max(cmax_mype,maxval(cmax(ixO^S)))
              if(idims==1) then
                cmaxtot(hxO^S)=cmax(hxO^S)*dxinv(idims)
              else
                cmaxtot(hxO^S)=cmaxtot(hxO^S)+cmax(hxO^S)*dxinv(idims)
              end if
            end do
          else
            do idims=1,ndim
              call phys_get_cmax(wprim,x,ixI^L,hxO^L,idims,cmax)
              if(need_global_cmax) cmax_mype = max(cmax_mype,maxval(cmax(ixO^S)))
              ! the chunk width in phi in the rows of a ring average
              dsc(ixI^S)=block%ds(ixI^S,idims)
              if(ring_average .and. ring_average_courant .and. idims==ra_dim_phi) &
                call ring_average_chunk_width(block%igrid,ixI^L,dsc)
              if(idims==1) then
                cmaxtot(hxO^S)=cmax(hxO^S)/dsc(hxO^S)
              else
                cmaxtot(hxO^S)=cmaxtot(hxO^S)+cmax(hxO^S)/dsc(hxO^S)
              end if
            end do
          end if
          ! courantmaxtots='max(summed c/dx)'
          courantmaxtots=maxval(cmaxtot(ixO^S))
          if(courantmaxtots>smalldouble) dtnew=min(dtnew,courantpar/courantmaxtots)
          if(local_timestep) then
            block%dt(hxO^S) = courantpar/cmaxtot(hxO^S)
          end if
  
        case (type_summax)
          courantmax=zero
          courantmaxtot=zero
          if(slab_uniform) then
            ^D&dxinv(^D)=one/dx^D;
            do idims=1,ndim
              call phys_get_cmax(wprim,x,ixI^L,ixO^L,idims,cmax)
              if(need_global_cmax) cmax_mype = max(cmax_mype,maxval(cmax(ixO^S)))
              courantmax=max(courantmax,maxval(cmax(ixO^S)*dxinv(idims)))
              courantmaxtot=courantmaxtot+courantmax
            end do
          else
            do idims=1,ndim
              call phys_get_cmax(wprim,x,ixI^L,ixO^L,idims,cmax)
              if(need_global_cmax) cmax_mype = max(cmax_mype,maxval(cmax(ixO^S)))
              ! the chunk width in phi in the rows of a ring average
              dsc(ixI^S)=block%ds(ixI^S,idims)
              if(ring_average .and. ring_average_courant .and. idims==ra_dim_phi) &
                call ring_average_chunk_width(block%igrid,ixI^L,dsc)
              courantmax=max(courantmax,maxval(cmax(ixO^S)/dsc(ixO^S)))
              courantmaxtot=courantmaxtot+courantmax
            end do
          end if
          ! courantmaxtot='summed max(c/dx)'
          if (courantmaxtot>smalldouble)  dtnew=min(dtnew,courantpar/courantmaxtot)
        case (type_minimum)
          courantmax=zero
          if(slab_uniform) then
            ^D&dxinv(^D)=one/dx^D;
            do idims=1,ndim
              call phys_get_cmax(wprim,x,ixI^L,ixO^L,idims,cmax)
              if(need_global_cmax) cmax_mype = max(cmax_mype,maxval(cmax(ixO^S)))
              courantmax=max(courantmax,maxval(cmax(ixO^S)*dxinv(idims)))
            end do
          else
            do idims=1,ndim
              call phys_get_cmax(wprim,x,ixI^L,ixO^L,idims,cmax)
              if(need_global_cmax) cmax_mype = max(cmax_mype,maxval(cmax(ixO^S)))
              ! the chunk width in phi in the rows of a ring average
              dsc(ixI^S)=block%ds(ixI^S,idims)
              if(ring_average .and. ring_average_courant .and. idims==ra_dim_phi) &
                call ring_average_chunk_width(block%igrid,ixI^L,dsc)
              courantmax=max(courantmax,maxval(cmax(ixO^S)/dsc(ixO^S)))
            end do
          end if
          ! courantmax='max(c/dx)'
          if (courantmax>smalldouble) dtnew=min(dtnew,courantpar/courantmax)
        end select

        if (dt_diag_step) then
          ! dtnew holds only the Courant limit here. With maxsum the cell is the one
          ! with the largest summed c/ds; otherwise the block centre stands for it.
          dtcour_blk = dtnew
          if (type_courant == type_maxsum) then
            iloc = maxloc(cmaxtot(ixO^S))
            ^D&ixc^D=ixOmin^D-1+iloc(^D);
          else
            ^D&ixc^D=(ixOmin^D+ixOmax^D)/2;
          end if
          xcour_blk(1:ndim) = x(ixc^D,1:ndim)
        end if

       call phys_get_dt(wprim,ixI^L,ixO^L,dtnewphys,dx^D,x)
       dtnew=min(dtnew,dtnewphys)
       if (dt_diag_step) dtphys_blk = dtnewphys

      end subroutine getdt_courant_and_phys
  end subroutine setdt
end module mod_dt

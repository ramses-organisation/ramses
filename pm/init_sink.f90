subroutine init_sink
  use amr_commons
  use pm_commons
  use clfind_commons
  use amr_parameters, only:levelmin
  use constants, only:M_sun
  use mpi_mod
  implicit none
#ifndef WITHOUTMPI
  integer,parameter::tag=1112,tag2=1113
  integer::dummy_io,info2
  logical::create_sink_file
#endif
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  integer::isink, nsinkold
  logical::eof,ic_sink, exists_sink_restart=.false.
  character(LEN=80)::filename
  character(LEN=80)::fileloc
  character(LEN=5)::nchar

  integer::sid,slevel
  real(dp)::sm1,sx1,sx2,sx3,sv1,sv2,sv3,sl1,sl2,sl3
  real(dp)::stform,sacc_rate,sacc_mass,srho_gas,sc2_gas,seps_sink,svg1,svg2,svg3,sm2,dmf
  character::co
  character(LEN=200)::comment_line

  ! Allocate all sink related quantities...
  allocate(idsink(1:nsinkmax))
  idsink=0 ! Important: need to set idsink to zero
  allocate(msink(1:nsinkmax))
  allocate(msmbh(1:nsinkmax))
  allocate(dmfsink(1:nsinkmax))
  allocate(xsink(1:nsinkmax,1:ndim))
  msink=0d0; msmbh=0d0; dmfsink=0d0; xsink=boxlen/2

  allocate(xsink_graddescent(1:nsinkmax,1:ndim))
  allocate(graddescent_over_dt(1:nsinkmax))
  xsink_graddescent=0d0; graddescent_over_dt=0d0
  allocate(vsink(1:nsinkmax,1:ndim))
  allocate(lsink(1:nsinkmax,1:ndim))
  allocate(delta_mass(1:nsinkmax))

  allocate(tsink(1:nsinkmax))
  allocate(vsold(1:nsinkmax,1:ndim,levelmin:nlevelmax))
  allocate(vsnew(1:nsinkmax,1:ndim,levelmin:nlevelmax))
  allocate(fsink_partial(1:nsinkmax,1:ndim,levelmin:nlevelmax))
  allocate(fsink(1:nsinkmax,1:ndim))
  vsink=0d0; lsink=0d0; tsink=0d0; vsold=0d0; vsnew=0d0
  delta_mass=0d0; fsink_partial=0d0; fsink=0d0

  allocate(msum_overlap(1:nsinkmax))
  allocate(rho_sink_tff(levelmin:nlevelmax))
  msum_overlap=0; rho_sink_tff=0d0

  ! Temporary sink variables
  allocate(wden(1:nsinkmax))
  allocate(wmom(1:nsinkmax,1:ndim))
  allocate(weth(1:nsinkmax))
  allocate(wvol(1:nsinkmax))
  allocate(wdiv(1:nsinkmax))
  allocate(wden_new(1:nsinkmax))
  allocate(wmom_new(1:nsinkmax,1:ndim))
  allocate(weth_new(1:nsinkmax))
  allocate(wvol_new(1:nsinkmax))
  allocate(wdiv_new(1:nsinkmax))
  wden=0d0; wmom=0d0; weth=0d0; wvol=0d0; wdiv=0d0
  wden_new=0d0; wmom_new=0d0; weth_new=0d0; wvol_new=0d0; wdiv_new=0d0
  allocate(msink_new(1:nsinkmax))
  allocate(msmbh_new(1:nsinkmax))
  allocate(dmfsink_new(1:nsinkmax))
  allocate(msmbh_all(1:nsinkmax))
  allocate(msink_all(1:nsinkmax))
  allocate(dmfsink_all(1:nsinkmax))
  allocate(tsink_new(1:nsinkmax))
  allocate(tsink_all(1:nsinkmax))
  allocate(idsink_new(1:nsinkmax))
  allocate(idsink_all(1:nsinkmax))
  allocate(idsink_old(1:nsinkmax))
  allocate(vsink_new(1:nsinkmax,1:ndim))
  allocate(vsink_all(1:nsinkmax,1:ndim))
  allocate(fsink_new(1:nsinkmax,1:ndim))
  allocate(fsink_all(1:nsinkmax,1:ndim))
  allocate(lsink_new(1:nsinkmax,1:ndim))
  allocate(lsink_all(1:nsinkmax,1:ndim))
  allocate(xsink_new(1:nsinkmax,1:ndim))
  allocate(xsink_all(1:nsinkmax,1:ndim))
  allocate(sink_jump(1:nsinkmax,1:ndim,levelmin:nlevelmax))
  sink_jump=0d0
  allocate(dMsink_overdt(1:nsinkmax))
  allocate(dMBHoverdt(1:nsinkmax))
  allocate(dMsmbh_overdt(1:nsinkmax))
  allocate(dMBHoverdt_smbh(1:nsinkmax))
  dMsink_overdt=0d0; dMBHoverdt=0d0; dMsmbh_overdt=0d0; dMBHoverdt_smbh=0d0
  allocate(eps_sink(1:nsinkmax))
  allocate(volume_gas(1:nsinkmax))
  allocate(vel_gas(1:nsinkmax,1:ndim))
  allocate(rho_gas(1:nsinkmax))
  allocate(c2sink(1:nsinkmax))
  eps_sink=0d0; volume_gas=0d0; vel_gas=0d0; rho_gas=0d0; c2sink=0d0
  allocate(weighted_density(1:nsinkmax,1:nlevelmax))
  allocate(weighted_volume(1:nsinkmax,1:nlevelmax))
  allocate(weighted_ethermal(1:nsinkmax,1:nlevelmax))
  allocate(weighted_momentum(1:nsinkmax,1:nlevelmax,1:ndim))
  allocate(weighted_divergence(1:nsinkmax,1:nlevelmax))
  weighted_density = 0d0; weighted_volume = 0d0; weighted_ethermal = 0d0
  weighted_momentum = 0d0; weighted_divergence = 0d0
  allocate(oksink_new(1:nsinkmax))
  allocate(oksink_all(1:nsinkmax))
  allocate(idsink_sort(1:nsinkmax))
  allocate(xmsink(1:nsinkmax))
  allocate(delta_mass_new(1:nsinkmax),delta_mass_all(1:nsinkmax))
  allocate(ok_blast_agn(1:nsinkmax),ok_blast_agn_all(1:nsinkmax))
  allocate(delta_mass_lev(1:nsinkmax,1:nlevelmax),ok_blast_agn_lev(1:nsinkmax,1:nlevelmax))
  delta_mass_lev=0d0; ok_blast_agn_lev=.false.
  allocate(direct_force_sink(1:nsinkmax))
  direct_force_sink=.false.
  allocate(new_born(1:nsinkmax),new_born_all(1:nsinkmax),new_born_new(1:nsinkmax))
  ! Dynamical friction from stars and DM, index 1 is stars and index 2 is DM
  if(drag_part)then
     allocate(v_background(1:nsinkmax,1:ndim,1:2))
     allocate(m_background(1:nsinkmax,1:2))
     allocate(vrel_sink(1:nsinkmax,1:ndim,1:2))
     allocate(vrel_sink_norm(1:nsinkmax,1:2))
     allocate(v_DFnew(1:nsinkmax,1:ndim,1:2))
     allocate(v_DFall(1:nsinkmax,1:ndim,1:2))
     allocate(v_DF(1:nsinkmax,levelmin:nlevelmax,1:ndim,1:2))
     allocate(mass_DFnew(1:nsinkmax,1:2))
     allocate(mass_DFall(1:nsinkmax,1:2))
     allocate(mass_DF(1:nsinkmax,levelmin:nlevelmax,1:2))
     allocate(fact_fastnew(1:nsinkmax,1:2))
     allocate(fact_fastall(1:nsinkmax,1:2))
     allocate(fact_fast(1:nsinkmax,levelmin:nlevelmax,1:2))
     allocate(mass_lowspeednew(1:nsinkmax,1:2))
     allocate(mass_lowspeedall(1:nsinkmax,1:2))
     allocate(mass_lowspeed(1:nsinkmax,levelmin:nlevelmax,1:2))
     v_background=0d0; m_background=0d0; vrel_sink=0d0; vrel_sink_norm=0d0
     v_DFnew=0d0; v_DFall=0d0; v_DF=0d0; mass_DFnew=0d0; mass_DFall=0d0; mass_DF=0d0
     fact_fastnew=0d0; fact_fastall=0d0; fact_fast=0d0
     mass_lowspeednew=0d0; mass_lowspeedall=0d0; mass_lowspeed=0d0
  end if

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  ! Loading sinks from the restart
  if(nrestart>0)then

     call title(nrestart,nchar)

     if(IOGROUPSIZEREP>0)then
        fileloc='output_'//TRIM(nchar)//'/group_00001/sink_'//TRIM(nchar)//'.csv'
     else
        fileloc='output_'//TRIM(nchar)//'/sink_'//TRIM(nchar)//'.csv'
     endif

     nsink=0
     slevel=levelmin
     ! Create an empty sink file if the previous snapshot had no sinks.
     ! Must happen before the IOGROUPSIZE token chain so MPI_BARRIER does not deadlock.
#ifndef WITHOUTMPI
     create_sink_file = (myid==1)
     if(create_sink_file)then
#endif
        inquire(file=fileloc, exist=exists_sink_restart)
        if (.not. exists_sink_restart) then
           open(10,file=fileloc,form='formatted',status='new',recl=500)
           write(10,'(" # id,msink,x,y,z,vx,vy,vz,lx,ly,lz,tform,acc_rate,del_mass,rho_gas,cs**2,etherm,vx_gas,vy_gas,vz_gas,mbh,dmfsink,level ")')
           write(10,'(" # 1,m,l,l,l,l t**-1,l t**-1,l t**-1,m l**2 t**-1,m l**2 t**-1,m l**2 t**-1,t,m t**-1,m,m l**-3,l**2 t**-2,m l**2 t**-2,l t**-1,l t**-1,l t**-1,m,m,1")')
           close(10)
        endif
#ifndef WITHOUTMPI
     endif
     ! Synchronize all CPUs.
     call MPI_BARRIER(MPI_COMM_WORLD,info2)
#endif

     ! Wait for the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if (mod(myid-1,IOGROUPSIZE)/=0) then
           call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
        end if
     endif
#endif
     open(10,file=fileloc,form='formatted')
     eof=.false.
     ! scrolling over the comment lines
     read(10,'(A200)')comment_line
     read(10,'(A200)')comment_line
     do
        ! Must match the write format in output_sink_csv exactly.
        read(10,'(I10,21(A1,ES25.16E3),A1,I10)',end=104)sid,co, sm1,co,&
                           sx1,co,sx2,co,sx3,co, &
                           sv1,co,sv2,co,sv3,co, &
                           sl1,co,sl2,co,sl3,co, &
                           stform,co, sacc_rate,co, &
                           sacc_mass,co, &
                           srho_gas,co, sc2_gas,co, seps_sink,co, &
                           svg1,co,svg2,co,svg3,co, &
                           sm2,co,dmf,co,slevel
        nsink=nsink+1
        if(nsink>nsinkmax)then
           if(myid==1)write(*,*)'Error: nsink exceeds nsinkmax (',nsinkmax,')'
           call clean_stop
        endif
        idsink(nsink)=sid
        msink(nsink)=sm1
        xsink(nsink,1)=sx1
        xsink(nsink,2)=sx2
        xsink(nsink,3)=sx3
        vsink(nsink,1)=sv1
        vsink(nsink,2)=sv2
        vsink(nsink,3)=sv3
        lsink(nsink,1)=sl1
        lsink(nsink,2)=sl2
        lsink(nsink,3)=sl3
        tsink(nsink)=stform
        dMBHoverdt(nsink)=sacc_rate
        delta_mass(nsink)=sacc_mass
        rho_gas(nsink)=srho_gas
        c2sink(nsink)=sc2_gas
        eps_sink(nsink)=seps_sink
        vel_gas(nsink,1)=svg1
        vel_gas(nsink,2)=svg2
        vel_gas(nsink,3)=svg3
        new_born(nsink)=.false. ! this is a restart
        msmbh(nsink)=sm2
        dmfsink(nsink)=dmf
        vsold(nsink,1:ndim,slevel)=vsink(nsink,1:ndim)
        vsnew(nsink,1:ndim,slevel)=vsink(nsink,1:ndim)
     end do
104  continue
     sinkint_level=slevel
     if(nsink>0)then
        nindsink=idsink(nsink)
     end if
     close(10)

     ! Send the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
           dummy_io=1
           call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag, &
                & MPI_COMM_WORLD,info2)
        end if
     endif
#endif

  end if

  ! Loading sinks from the ICs (ic_sink or ic_sink_restart)
  if (nrestart>0)then
     nsinkold=nsink
     if(TRIM(initfile(levelmin)).NE.' ')then
        filename=TRIM(initfile(levelmin))//'/ic_sink_restart'
     else
        filename='ic_sink_restart'
     end if
     INQUIRE(FILE=filename, EXIST=ic_sink)
     if (myid==1)write(*,*)'Looking for file ic_sink_restart: ',filename
     if (.not. ic_sink)then
        filename='ic_sink_restart'
        INQUIRE(FILE=filename, EXIST=ic_sink)
     end if
  else
     nsink=0
     nindsink=0
     nsinkold=0
     if(TRIM(initfile(levelmin)).NE.' ')then
        filename=TRIM(initfile(levelmin))//'/ic_sink'
     else
        filename='ic_sink'
     end if
     INQUIRE(FILE=filename, EXIST=ic_sink)
     if (myid==1)write(*,*)'Looking for file ic_sink: ',filename
     if (.not. ic_sink)then
        filename='ic_sink'
        INQUIRE(FILE=filename, EXIST=ic_sink)
     end if
  end if

  if (ic_sink)then

     ! Wait for the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if (mod(myid-1,IOGROUPSIZE)/=0) then
           call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag2,&
                & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
        end if
     endif
#endif

     open(10,file=filename,form='formatted')
     eof=.false.
     do
        read(10,*,end=103)sm1,sx1,sx2,sx3,sv1,sv2,sv3,sl1,sl2,sl3,sm2,dmf
        nsink=nsink+1
        if(nsink>nsinkmax)then
           if(myid==1)write(*,*)'Error: nsink exceeds nsinkmax (',nsinkmax,')'
           call clean_stop
        endif
        nindsink=nindsink+1
        idsink(nsink)=nindsink
        msink(nsink)=sm1
        xsink(nsink,1)=sx1+boxlen/2
        xsink(nsink,2)=sx2+boxlen/2
        xsink(nsink,3)=sx3+boxlen/2
        vsink(nsink,1)=sv1
        vsink(nsink,2)=sv2
        vsink(nsink,3)=sv3
        lsink(nsink,1)=sl1
        lsink(nsink,2)=sl2
        lsink(nsink,3)=sl3
        tsink(nsink)=t
        new_born(nsink)=.false.
        msmbh(nsink)=sm2
        dmfsink(nsink)=dmf
        vsold(nsink,1:ndim,levelmin)=vsink(nsink,1:ndim)
        vsnew(nsink,1:ndim,levelmin)=vsink(nsink,1:ndim)
     end do
103  continue
     sinkint_level=levelmin
     close(10)

     ! Send the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
           dummy_io=1
           call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag2, &
                & MPI_COMM_WORLD,info2)
        end if
     endif
#endif

  end if

  ! Compute number of cloud particles within sink sphere
  call compute_ncloud_sink

  ! Output sink properties to screen
  if (myid==1.and.nsink-nsinkold>0)then
     write(*,*)'sinks read from file '//filename
     write(*,'("   Id           M             x             y             z            vx            vy            vz            lx            ly            lz       ")')
     write(*,'("======================================================================================================================================================")')
     do isink=nsinkold+1,nsink
        write(*,'(I8,2X,10(2X,E12.5))')idsink(isink),msink(isink),xsink(isink,1:ndim),&
             vsink(isink,1:ndim),lsink(isink,1:ndim)
     end do
  end if

  ! The pending AGN feedback budget read from the restart file is put on levelmin;
  ! regrid_agn_reservoir moves it to the levels holding cloud particles.
  if(nsink>0)delta_mass_lev(1:nsink,levelmin)=max(delta_mass(1:nsink),0d0)

  ! Set direct force boolean
  if(mass_sink_direct_force .ge. 0.0)then
     do isink=1,nsink
        direct_force_sink(isink)=(msink(isink) .ge. mass_sink_direct_force*M_sun/(scale_d*scale_l**3))
     end do
  else
     do isink=1,nsink
        direct_force_sink(isink)=.False.
     end do
  endif
  ! Dynamical friction history starts in the sink rest frame
  if(drag_part)then
     do isink=1,nsink
        v_DF(isink,levelmin:nlevelmax,1,1:2)=vsink(isink,1)
        v_DF(isink,levelmin:nlevelmax,2,1:2)=vsink(isink,2)
        v_DF(isink,levelmin:nlevelmax,3,1:2)=vsink(isink,3)
     end do
  end if

end subroutine init_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine compute_ncloud_sink
  use amr_commons, only:dp
  use pm_commons, only:ir_cloud,ir_cloud_massive,ncloud_sink,ncloud_sink_massive
  real(dp)::xx,yy,zz,rr
  integer::ii,jj,kk
  ! Compute number of cloud particles
  ncloud_sink=0
  ncloud_sink_massive=0
  do kk=-2*ir_cloud,2*ir_cloud
     zz=dble(kk)/2
     do jj=-2*ir_cloud,2*ir_cloud
        yy=dble(jj)/2
        do ii=-2*ir_cloud,2*ir_cloud
           xx=dble(ii)/2
           rr=sqrt(xx*xx+yy*yy+zz*zz)
           if(rr<=dble(ir_cloud))ncloud_sink=ncloud_sink+1
           if(rr<=dble(ir_cloud_massive))ncloud_sink_massive=ncloud_sink_massive+1
        end do
     end do
  end do
end subroutine compute_ncloud_sink

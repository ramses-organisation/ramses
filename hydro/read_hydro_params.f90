subroutine read_hydro_params(nml_ok)
  use amr_commons
  use hydro_commons
  use cooling_module, only:X,Y
  implicit none
  logical::nml_ok
  !--------------------------------------------------
  ! Local variables
  !--------------------------------------------------
  integer::i,idim,nboundary_true=0
  integer ,dimension(1:MAXBOUND)::bound_type
  real(dp)::e_bound
  logical :: dummy
#if NENER>0
  integer::irad
#endif

  !--------------------------------------------------
  ! Namelist definitions
  !--------------------------------------------------

  ! Initial conditions parameters
  namelist/init_params/condinit_kind,filetype,initfile,multiple,nregion,region_type &
       & ,x_center,y_center,z_center,aexp_ini &
       & ,length_x,length_y,length_z,exp_region &
       & ,d_region,u_region,v_region,w_region,p_region &
#ifdef SOLVERmhd
       & ,A_region,B_region,C_region,B_ave &
#endif
#if NVAR>NHYDRO+NENER
       & ,var_region &
#endif
#if NENER>0
       & ,prad_region,Erad_region &
#endif
       & ,omega_b,alpha_dense_core,beta_dense_core,crit_dense_core,delta_rho,theta_mag,mass_c,Mach

  ! Hydro parameters
  namelist/hydro_params/gamma,courant_factor,smallr,smallc &
       & ,niter_riemann,slope_type,difmag &
#if NENER>0
       & ,gamma_rad &
#endif
#ifdef SOLVERmhd
       & ,riemann2d,slope_mag_type,eta_mag &
       & ,allow_switch_solver, allow_switch_solver2D &
       & ,switch_solv_B,switch_solv_dens,switch_solv_min_dens &
#endif
       & ,pressure_fix,beta_fix,scheme,riemann &
       & ,strict_equilibrium

  ! Refinement parameters
  namelist/refine_params/x_refine,y_refine,z_refine,r_refine &
       & ,a_refine,b_refine,exp_refine,jeans_refine,mass_cut_refine &
       & ,m_refine,mass_sph,err_grad_d,err_grad_p,err_grad_u &
       & ,floor_d,floor_u,floor_p,ivar_refine,var_cut_refine &
#ifdef SOLVERmhd
       & ,err_grad_A,err_grad_B,err_grad_C,err_grad_B2 &
       & ,floor_A,floor_B,floor_C,floor_B2,interpol_mag_type &
#endif
#if NENER>0
       & ,err_grad_prad,err_grad_Erad &
       & ,floor_prad,floor_Erad &
#endif
       & ,interpol_var,interpol_type,sink_refine

  ! Boundary parameters
  namelist/boundary_params/nboundary,bound_type &
       & ,ibound_min,ibound_max,jbound_min,jbound_max &
       & ,kbound_min,kbound_max &
#if NENER>0
       & ,prad_bound,Erad_bound &
#endif
#ifdef SOLVERmhd
       & ,A_bound,B_bound,C_bound &
#endif
#if NVAR>NHYDRO+NENER
       & ,var_bound &
#endif
       & ,d_bound,u_bound,v_bound,w_bound,p_bound,no_inflow

  ! Feedback parameters
  namelist/feedback_params/eta_sn,eta_ssn,yield,rbubble,f_ek,ndebris &
       & ,f_w,f_esn,mass_gmc,kappa_IR,delayed_cooling,momentum_feedback &
       & ,ir_feedback,ir_eff,t_diss,t_sne,mass_star_max,mass_sne_min,t_photo,sn_block_deposit

  ! Cooling / basic chemistry parameters
  namelist/cooling_params/cooling,metal,isothermal,haardt_madau,J21 &
       & ,barotropic_eos,barotropic_eos_form,polytrope_rho,polytrope_index,T_eos,mu_gas &
       & ,a_spec,self_shielding,z_ave,z_reion,ind_rsink,T2max,neq_chem &
       & ,cooling_ism,X,Y

  ! Star formation parameters
  namelist/sf_params/m_star,n_star,T2_star,g_star,del_star &
       & ,eps_star,jeans_ncells,sf_virial,sf_trelax,sf_tdiss,sf_model&
       & ,sf_log_properties,sf_imf,sf_compressive,randomize_sf&
       & ,PoissMeanMult

  ! Units parameters
  namelist/units_params/units_density,units_time,units_length

  ! Dummy namelist for physics
  namelist/physics_params/ dummy

#ifdef grackle
   namelist/grackle_params/use_grackle,grackle_with_radiative_cooling,grackle_primordial_chemistry,grackle_metal_cooling &
       & ,grackle_UVbackground,grackle_cmb_temperature_floor,grackle_h2_on_dust,grackle_photoelectric_heating &
       & ,grackle_use_volumetric_heating_rate,grackle_use_specific_heating_rate,grackle_three_body_rate,grackle_cie_cooling &
       & ,grackle_h2_optical_depth_approximation,grackle_ih2co,grackle_ipiht,grackle_NumberOfTemperatureBins,grackle_CaseBRecombination &
       & ,grackle_Compton_xray_heating,grackle_LWbackground_sawtooth_suppression,grackle_NumberOfDustTemperatureBins,grackle_use_radiative_transfer &
       & ,grackle_radiative_transfer_coupled_rate_solver,grackle_radiative_transfer_intermediate_step,grackle_radiative_transfer_hydrogen_only &
       & ,grackle_self_shielding_method,grackle_Gamma,grackle_photoelectric_heating_rate,grackle_HydrogenFractionByMass &
       & ,grackle_DeuteriumToHydrogenRatio,grackle_SolarMetalFractionByMass,grackle_TemperatureStart,grackle_TemperatureEnd &
       & ,grackle_DustTemperatureStart,grackle_DustTemperatureEnd,grackle_LWbackground_intensity,grackle_UVbackground_redshift_on &
       & ,grackle_UVbackground_redshift_off,grackle_UVbackground_redshift_fullon,grackle_UVbackground_redshift_drop &
       & ,grackle_cloudy_electron_fraction_factor,grackle_data_file
#endif

  ! Read namelist file
  call read_refine_params(1,nml_ok) !must be read before hydro solver params
  if(hydro)call read_solver_params(1,nml_ok)
  call read_init_params(1,nml_ok)

  rewind(1)

  ! Fail if physics params is found
  read(1, NML=physics_params, end=110)
  if (myid == 1) &
       write(*, *) 'ERROR: the namelist contains the old `physics_params`. It has been depreciated in favor of the sections feedback_, cooling_, sf_ and units_params.'
  call clean_stop
110 rewind(1)
  read(1,NML=boundary_params,END=103)
  simple_boundary=.true.
  goto 104
103 simple_boundary=.false.
104 if(nboundary>MAXBOUND)then
    write(*,*) 'Error: nboundary>MAXBOUND'
    call clean_stop
  end if
  rewind(1)
  read(1,NML=feedback_params,END=105)
105 continue
  rewind(1)
  read(1,NML=cooling_params,END=106)
106 continue
  rewind(1)
  read(1,NML=sf_params,END=107)
107 continue
  rewind(1)
  read(1,NML=units_params,END=108)
108 continue
#ifdef grackle
  rewind(1)
  read(1,NML=grackle_params)
#endif
#ifdef ATON
  if(aton)call read_radiation_params(1)
#endif

#ifdef SOLVERmhd
  !--------------------------------------------------
  ! Make sure virtual boundaries are expanded to
  ! account for staggered mesh representation
  !--------------------------------------------------
  nexpand_bound=2
#endif

  !--------------------------------------------------
  ! Check for dm only cosmo run
  !--------------------------------------------------
  if(.not.hydro)then
     omega_b = 0.0D0
  endif

  !--------------------------------------------------
  ! Check for star formation
  !--------------------------------------------------
  if(eps_star>0)then
     ! For historical reference:
     ! t_star=0.1635449d0*(n_star/0.1d0)**(-0.5d0)/eps_star
     star=.true.
     pic=.true.
  endif

  !--------------------------------------------------
  ! Check for metal
  !--------------------------------------------------
  if(metal.and.nvar<(nhydro+1))then
     if(myid==1)write(*,*)'Error: metals need nvar >= nhydro+1'
     if(myid==1)write(*,*)'Modify hydro_parameters.f90 and recompile'
     nml_ok=.false.
  endif

  !--------------------------------------------------
  ! Check EOS parameters
  !--------------------------------------------------
  if(isothermal .and. .not. barotropic_eos)then
    barotropic_eos=.true.
    if(myid==1)write(*,*)'WARNING: The isothermal keyword is replaced by "barotropic_eos". Running with barotropic_eos=.true.'
  endif
  if(barotropic_eos)then
    ! set T2 for computations
    T2_eos = T_eos/mu_gas

    ! check the EOS form
    SELECT CASE (barotropic_eos_form)
    CASE ('legacy','isothermal','polytrope','double_polytrope','2nd_collapse','custom')
       ! accepted values
    CASE DEFAULT
       if(myid==1)write(*,*)'Error: unknown barotropic_eos_form ',barotropic_eos_form
       nml_ok=.false.
    END SELECT
  endif

  !--------------------------------------------------
  ! Check whether illegally trying non-eq chemistry
  !--------------------------------------------------
#ifndef RT
  if(neq_chem) then
     if(myid==1)write(*,*) 'Error: non-equilibrium chemistry unavailable'
     if(myid==1)write(*,*) 'Recompile with RT=True (or -DRT)'
     nml_ok=.false.
  endif
#endif

  !--------------------------------------------------
  ! Check for non-thermal energies
  !--------------------------------------------------
#if NENER>0
  if(nvar<(nhydro+nener))then
     if(myid==1)write(*,*)'Error: non-thermal energy need nvar >= nhydro+nener'
     if(myid==1)write(*,*)'Modify NENER and recompile'
     nml_ok=.false.
  endif
#endif

  !--------------------------------------------------
  ! Check ind_rsink
  !--------------------------------------------------
  if(ind_rsink<=0.0d0)then
     if(myid==1)write(*,*)'Error in the namelist'
     if(myid==1)write(*,*)'Check ind_rsink'
     nml_ok=.false.
  end if

  !-------------------------------------------------
  ! This section deals with hydro boundary conditions
  !-------------------------------------------------
  if(simple_boundary.and.nboundary==0)then
     simple_boundary=.false.
  endif

  if (simple_boundary)then

     ! Compute new coarse grid boundaries
     do i=1,nboundary
        if(ibound_min(i)*ibound_max(i)==1.and.ndim>0.and.bound_type(i)>0)then
           nx=nx+1
           if(ibound_min(i)==-1)then
              icoarse_min=icoarse_min+1
              icoarse_max=icoarse_max+1
           end if
           nboundary_true=nboundary_true+1
        end if
     end do
     do i=1,nboundary
        if(jbound_min(i)*jbound_max(i)==1.and.ndim>1.and.bound_type(i)>0)then
           ny=ny+1
           if(jbound_min(i)==-1)then
              jcoarse_min=jcoarse_min+1
              jcoarse_max=jcoarse_max+1
           end if
           nboundary_true=nboundary_true+1
        end if
     end do
     do i=1,nboundary
        if(kbound_min(i)*kbound_max(i)==1.and.ndim>2.and.bound_type(i)>0)then
           nz=nz+1
           if(kbound_min(i)==-1)then
              kcoarse_min=kcoarse_min+1
              kcoarse_max=kcoarse_max+1
           end if
           nboundary_true=nboundary_true+1
        end if
     end do

     ! Compute boundary geometry
     do i=1,nboundary
        if(ibound_min(i)*ibound_max(i)==1.and.ndim>0.and.bound_type(i)>0)then
           if(ibound_min(i)==-1)then
              ibound_min(i)=icoarse_min+ibound_min(i)
              ibound_max(i)=icoarse_min+ibound_max(i)
              if(bound_type(i)==1)boundary_type(i)=1
              if(bound_type(i)==2)boundary_type(i)=11
              if(bound_type(i)==3)boundary_type(i)=21
           else
              ibound_min(i)=icoarse_max+ibound_min(i)
              ibound_max(i)=icoarse_max+ibound_max(i)
              if(bound_type(i)==1)boundary_type(i)=2
              if(bound_type(i)==2)boundary_type(i)=12
              if(bound_type(i)==3)boundary_type(i)=22
           end if
           if(ndim>1)jbound_min(i)=jcoarse_min+jbound_min(i)
           if(ndim>1)jbound_max(i)=jcoarse_max+jbound_max(i)
           if(ndim>2)kbound_min(i)=kcoarse_min+kbound_min(i)
           if(ndim>2)kbound_max(i)=kcoarse_max+kbound_max(i)
        else if(jbound_min(i)*jbound_max(i)==1.and.ndim>1.and.bound_type(i)>0)then
           ibound_min(i)=icoarse_min+ibound_min(i)
           ibound_max(i)=icoarse_max+ibound_max(i)
           if(jbound_min(i)==-1)then
              jbound_min(i)=jcoarse_min+jbound_min(i)
              jbound_max(i)=jcoarse_min+jbound_max(i)
              if(bound_type(i)==1)boundary_type(i)=3
              if(bound_type(i)==2)boundary_type(i)=13
              if(bound_type(i)==3)boundary_type(i)=23
           else
              jbound_min(i)=jcoarse_max+jbound_min(i)
              jbound_max(i)=jcoarse_max+jbound_max(i)
              if(bound_type(i)==1)boundary_type(i)=4
              if(bound_type(i)==2)boundary_type(i)=14
              if(bound_type(i)==3)boundary_type(i)=24
           end if
           if(ndim>2)kbound_min(i)=kcoarse_min+kbound_min(i)
           if(ndim>2)kbound_max(i)=kcoarse_max+kbound_max(i)
        else if(kbound_min(i)*kbound_max(i)==1.and.ndim>2.and.bound_type(i)>0)then
           ibound_min(i)=icoarse_min+ibound_min(i)
           ibound_max(i)=icoarse_max+ibound_max(i)
           jbound_min(i)=jcoarse_min+jbound_min(i)
           jbound_max(i)=jcoarse_max+jbound_max(i)
           if(kbound_min(i)==-1)then
              kbound_min(i)=kcoarse_min+kbound_min(i)
              kbound_max(i)=kcoarse_min+kbound_max(i)
              if(bound_type(i)==1)boundary_type(i)=5
              if(bound_type(i)==2)boundary_type(i)=15
              if(bound_type(i)==3)boundary_type(i)=25
           else
              kbound_min(i)=kcoarse_max+kbound_min(i)
              kbound_max(i)=kcoarse_max+kbound_max(i)
              if(bound_type(i)==1)boundary_type(i)=6
              if(bound_type(i)==2)boundary_type(i)=16
              if(bound_type(i)==3)boundary_type(i)=26
           end if
        end if
     end do
     do i=1,nboundary
        ! Check for errors
        if( (ibound_min(i)<0.or.ibound_max(i)>(nx-1)) .and. (ndim>0) .and.bound_type(i)>0 )then
           if(myid==1)write(*,*)'Error in the namelist'
           if(myid==1)write(*,*)'Check boundary conditions along X direction',i
           nml_ok=.false.
        end if
        if( (jbound_min(i)<0.or.jbound_max(i)>(ny-1)) .and. (ndim>1) .and.bound_type(i)>0)then
           if(myid==1)write(*,*)'Error in the namelist'
           if(myid==1)write(*,*)'Check boundary conditions along Y direction',i
           nml_ok=.false.
        end if
        if( (kbound_min(i)<0.or.kbound_max(i)>(nz-1)) .and. (ndim>2) .and.bound_type(i)>0)then
           if(myid==1)write(*,*)'Error in the namelist'
           if(myid==1)write(*,*)'Check boundary conditions along Z direction',i
           nml_ok=.false.
        end if
     end do
  end if
  nboundary=nboundary_true
  if(simple_boundary.and.nboundary==0)then
     simple_boundary=.false.
  endif

  !--------------------------------------------------
  ! Compute boundary conservative variables
  !--------------------------------------------------
  do i=1,nboundary
     boundary_var(i,1)=MAX(d_bound(i),smallr)
     boundary_var(i,2)=d_bound(i)*u_bound(i)
     e_bound=0.5d0*d_bound(i)*u_bound(i)**2
#if NDIM>1 || SOLVERmhd
     boundary_var(i,3)=d_bound(i)*v_bound(i)
     e_bound=e_bound+0.5d0*d_bound(i)*v_bound(i)**2
#endif
#if NDIM>2 || SOLVERmhd
     boundary_var(i,4)=d_bound(i)*w_bound(i)
     e_bound=e_bound+0.5d0*d_bound(i)*w_bound(i)**2
#endif
#ifdef SOLVERmhd
     boundary_var(i,6)=A_bound(i)
     boundary_var(i,7)=B_bound(i)
     boundary_var(i,8)=C_bound(i)
     boundary_var(i,nvar+1)=A_bound(i)
     boundary_var(i,nvar+2)=B_bound(i)
     boundary_var(i,nvar+3)=C_bound(i)
     e_bound=e_bound + 0.5d0*(A_bound(i)**2+B_bound(i)**2+C_bound(i)**2) ! ekin+emag
#endif
#if NENER>0
   do irad=1,nener
      if(io_nener_energies)then
         boundary_var(i,nhydro+irad)=Erad_bound(i,irad)
      else
         boundary_var(i,nhydro+irad)=prad_bound(i,irad)/(gamma_rad(irad)-1.0d0)
      endif
      e_bound=e_bound + boundary_var(i,nhydro+irad)
   end do
#endif
     boundary_var(i,neul)=e_bound+P_bound(i)/(gamma-1.0d0) !total energy, including nener
  end do

  !-------------------------------------------------------------
  ! Shift passive variable indices depending on namelist params
  !-------------------------------------------------------------
  if(metal)then
     idelay=imetal+1
  endif
  ivirial1=idelay
  if(delayed_cooling)then
     ivirial1=idelay+1
  endif
  ivirial2=ivirial1
  if(sf_virial.and.sf_compressive)then
     ivirial2=ivirial1+1
  endif
  ixion = ivirial2
  if(sf_virial)then
     ixion=ivirial2+1
  endif
  ichem=ixion
  if(aton)ichem=ixion+1

  if(myid==1.and.hydro.and.(nvar>nhydro)) then
     write(*,'(A50)')"__________________________________________________"
     write(*,*) 'Hydro var indices:'
#if NENER>0
     write(*,*) '   inener   = ',inener
#endif
     if(metal)           write(*,*) '   imetal   = ',imetal
     if(delayed_cooling) write(*,*) '   idelay   = ',idelay
     if(sf_virial)then
        write(*,*) '   ivirial1 = ',ivirial1
        if(sf_compressive) write(*,*) '   ivirial2 = ',ivirial2
     endif
     if(aton)            write(*,*) '   ixion    = ',ixion
#ifdef RT
     if(rt) write(*,*) '   iIons    = ',ichem
#endif
     write(*,'(A50)')"__________________________________________________"
  endif

  ! Last variable is ichem

end subroutine read_hydro_params
!###############################################################
!###############################################################
!###############################################################
subroutine read_init_params(namelist_unit,nml_ok)
   use amr_parameters
   use amr_commons
   use hydro_parameters
   use collapse_parameters
   implicit none
   integer,intent(in)::namelist_unit
   logical,intent(inout)::nml_ok
   integer::nml_err

  ! Initial conditions parameters
  namelist/init_params/condinit_kind,filetype,initfile,multiple,nregion,region_type &
       & ,x_center,y_center,z_center,aexp_ini &
       & ,length_x,length_y,length_z,exp_region &
       & ,d_region,u_region,v_region,w_region,p_region &
#ifdef SOLVERmhd
       & ,A_region,B_region,C_region,B_ave &
#endif
#if NVAR>NHYDRO+NENER
       & ,var_region &
#endif
#if NENER>0
       & ,prad_region &
#endif
       & ,omega_b,alpha_dense_core,beta_dense_core,crit_dense_core,delta_rho,theta_mag,mass_c,Mach

   ! Go to the beginning of the file
   rewind(namelist_unit)

   ! Read namelist
   read(namelist_unit,NML=init_params,IOSTAT=nml_err)

   if(nml_err<0)then
      ! EOF reached before namelist was found
      if(myid==1)write(*,*)'You need to set up namelist &INIT_PARAMS in parameter file.'
      nml_ok=.false.
   elseif(nml_err>0)then
      if(myid==1)write(*,*)'Error reading namelist &INIT_PARAMS. Check formatting.'
      nml_ok=.false.
   endif

end subroutine read_init_params
!###############################################################
!###############################################################
!###############################################################
subroutine read_solver_params(namelist_unit,nml_ok)
   use amr_parameters
   use amr_commons
   use hydro_parameters
   implicit none
   integer,intent(in)::namelist_unit
   logical,intent(inout)::nml_ok
   integer::nml_err

   ! Hydro parameters
   namelist/hydro_params/gamma,courant_factor,smallr,smallc &
       & ,niter_riemann,slope_type,difmag &
#if NENER>0
       & ,gamma_rad &
#endif
#ifdef SOLVERmhd
       & ,riemann2d,slope_mag_type,eta_mag &
       & ,allow_switch_solver, allow_switch_solver2D &
       & ,switch_solv_B,switch_solv_dens,switch_solv_min_dens &
#endif
       & ,pressure_fix,beta_fix,scheme,riemann &
       & ,strict_equilibrium &
       & ,add_viscosity,viscosity_kind,nu_viscosity_shear, nu_viscosity_bulk

   ! Go to the beginning of the file
   rewind(namelist_unit)

   ! Read namelist
   read(namelist_unit,NML=hydro_params,IOSTAT=nml_err)

   if(nml_err>0)then
      if(myid==1)write(*,*)'Error reading namelist &HYDRO_PARAMS. Check formatting.'
      nml_ok=.false.
   endif

   ! Checks

   !------------------------------------------------
   ! Numerical scheme
   !------------------------------------------------
#ifdef SOLVERmhd
   ! set ischeme
   SELECT CASE (scheme)
   CASE ('muscl')
      ischeme = 0
   CASE ('induction')
      ischeme = 1
   CASE DEFAULT
      if(myid==1)write(*,*)'unknown scheme'
      nml_ok=.false.
   END SELECT

   ! Force interpol_var==1 for induction scheme.
   ! This scheme re-imposes the total energy analytically by forcing P=1,
   ! so total energy is not conserved anyway and interpol_var=0 is meaningless.
   ! Worse, it makes the coarse-fine magnetic energy correction end up in the
   ! thermal energy, which spoils the imposed pressure.
   ! Only relevant when AMR is enabled (otherwise interpol_var in namelist not read).
   if(ischeme==1.and.nlevelmax>levelmin.and.interpol_var.ne.1)then
      if(myid==1)write(*,*)'Error: the induction scheme requires interpol_var=1'
      nml_ok=.false.
   endif
#else
   ! check the hydro scheme name
   SELECT CASE (scheme)
   CASE ('muscl')
   CASE ('plmde')
   CASE DEFAULT
      if(myid==1)write(*,*)'Error: unknown scheme, the hydro solver accepts muscl or plmde'
      nml_ok=.false.
   END SELECT
#endif

   !------------------------------------------------
   ! Riemann solvers
   ! MHD sets enums for riemann solvers, hydro just does a string compare
   !------------------------------------------------
#ifdef SOLVERmhd
   ! set iriemann
   SELECT CASE (riemann)
   CASE ('llf')
      iriemann = 0
   CASE ('roe')
      iriemann = 1
   CASE ('hll')
      iriemann = 2
   CASE ('hlld')
      iriemann = 3
   CASE ('upwind')
      iriemann = 4
   CASE ('hydro')
      iriemann = 5

   CASE DEFAULT
      if(myid==1)write(*,*)'unknown riemann solver'
      nml_ok=.false.
   END SELECT

   ! set iriemann2d
   SELECT CASE (riemann2d)
   CASE ('llf')
      iriemann2d = 0
   CASE ('roe')
      iriemann2d = 1
   CASE ('upwind')
      iriemann2d = 2
   CASE ('hll')
      iriemann2d = 3
   CASE ('hlla')
      iriemann2d = 4
   CASE ('hlld')
      iriemann2d = 5
   CASE DEFAULT
      if(myid==1)write(*,*)'unknown 2D riemann solver'
      nml_ok=.false.
   END SELECT
#else
   ! Hydro solver
   SELECT CASE (riemann)
   CASE ('acoustic','exact','llf','hllc','hll')
      ! accepted values
   CASE DEFAULT
      if(myid==1)write(*,*)'unknown riemann solver'
      nml_ok=.false.
   END SELECT
#endif

   !------------------------------------------------
   ! Slope limiters
   !------------------------------------------------
#ifdef SOLVERmhd
   ! Supported slope types for mhd solver
   if(slope_type<0.or.slope_type>8)then
      if(myid==1)write(*,*)'unknown slope type'
      nml_ok=.false.
   else
      if(slope_type==4.or.slope_type==5.or.slope_type==6)then
         if(myid==1)write(*,*)'slope type 4, 5 and 6 are not supported for MHD'
         nml_ok=.false.
#if NDIM<3
      else if (slope_type==7.or.slope_type==8)then
         if(myid==1)write(*,*)'slope type 7 and 8 are only supported in 3D for MHD'
         nml_ok=.false.
#if NDIM==1
      else if(slope_type==3)then
         if(myid==1)write(*,*)'slope type 3 not supported for MHD in 1D'
         nml_ok=.false.
#endif
#endif
      endif
   endif

   ! If magnetic slope limiter is unset, pick the same as slope_type
   if (slope_mag_type == -1) then
      slope_mag_type = slope_type
   endif

   ! Check chosen magnetic slope limiter is supported
   if(slope_mag_type<0.or.slope_mag_type>8)then
      if(myid==1)write(*,*)'unknown slope type'
      nml_ok=.false.
   else
      if(slope_mag_type>=3.and.slope_mag_type<=6)then
         if(myid==1)write(*,*)'slope_mag_type 3, 4, 5 and 6 not supported for MHD'
         nml_ok=.false.
#if NDIM<3
      else if(slope_mag_type==7.or.slope_mag_type==8)then
         if(myid==1)write(*,*)'slope_mag_type 7 and 8 are only supported in 3D for MHD'
         nml_ok=.false.
#endif
      endif
   endif
#else
   ! Supported slope types for hydro solver
   if(slope_type<0.or.slope_type>8)then
      if(myid==1)write(*,*)'unknown slope type'
      nml_ok=.false.
#if NDIM>1
   else
      if(slope_type==4.or.slope_type==5.or.slope_type==6)then
         if(myid==1)write(*,*)'slope type 4, 5 and 6 are only supported for NDIM==1'
         nml_ok=.false.
      endif
#endif
   endif
#endif

  !----------------------------------
  ! Check viscosity parameters
  !----------------------------------
  if (add_viscosity) then
     select case (viscosity_kind)
     case('constant_uniform')
      if (nu_viscosity_bulk + nu_viscosity_shear * (ndim - 1) == 0 &
          & .or. nu_viscosity_bulk < 0 .or. nu_viscosity_shear < 0) then
         if(myid==1)write(*,*)'nu_viscosity_bulk + nu_viscosity_shear * (ndim - 1) should be > 0 and both ≥ 0'
         nml_ok=.false.
      end if

     case default
        if(myid==1)write(*,*)'Error: unimplemented viscosity_kind selected'
        if(myid==1)write(*,*)'Implemented schemes are: constant_uniform'
        nml_ok=.false.
     end select
  end if

end subroutine read_solver_params
!###############################################################
!###############################################################
!###############################################################
subroutine read_refine_params(namelist_unit,nml_ok)
   use amr_parameters
   use amr_commons
   use hydro_parameters
   implicit none
   integer,intent(in)::namelist_unit
   logical,intent(inout)::nml_ok
   integer::nml_err,i

   ! Refinement parameters
   namelist/refine_params/x_refine,y_refine,z_refine,r_refine &
       & ,a_refine,b_refine,exp_refine,jeans_refine,mass_cut_refine &
       & ,collapse_jeans_refine,collapse_jeans_Tfloor &
       & ,collapse_jeans_rho_low,collapse_jeans_rho_high &
       & ,m_refine,mass_sph,err_grad_d,err_grad_p,err_grad_u &
       & ,floor_d,floor_u,floor_p,ivar_refine,var_cut_refine &
#ifdef SOLVERmhd
       & ,err_grad_A,err_grad_B,err_grad_C,err_grad_B2 &
       & ,floor_A,floor_B,floor_C,floor_B2,interpol_mag_type &
#endif
       & ,interpol_var,interpol_type,sink_refine

   ! Go to the beginning of the file
   rewind(namelist_unit)

   ! Read namelist
   read(namelist_unit,NML=refine_params,IOSTAT=nml_err)

   if(nml_err>0)then
      if(myid==1)write(*,*)'Error reading namelist &REFINE_PARAMS. Check formatting.'
      nml_ok=.false.
   endif

  !-----------------------------------
  ! Check interpolation settings
  !-----------------------------------

#ifdef SOLVERmhd
   if(interpol_var<0.or.interpol_var>1)THEN
      if(myid==1)write(*,*)'Choose interpol_var = 0 or 1'
      nml_ok=.false.
   endif

   if(interpol_type<0.or.interpol_type>3)then
      if(myid==1)write(*,*)'Choose 0<= interpol_type <= 3'
      nml_ok=.false.
   endif

   ! set interpol_mag_type the same as interpol_type if unset
   if(interpol_mag_type==-1)then
      interpol_mag_type = interpol_type
   endif

   if(interpol_mag_type<0.or.interpol_mag_type>3)then
      if(myid==1)write(*,*)'Choose 0<= interpol_mag_type <= 3'
      nml_ok=.false.
   endif

#else
   ! hydro solver case
   if(interpol_var<0.or.interpol_var>2)THEN
      if(myid==1)write(*,*)'Choose interpol_var = 0, 1 or 2'
      nml_ok=.false.
   endif

   if(interpol_type<0.or.interpol_type>4)then
      if(myid==1)write(*,*)'Choose 0<= interpol_type <= 4'
      nml_ok=.false.
   else
      if(interpol_type==4.and.interpol_var.ne.2)then
         if(myid==1)write(*,*)'interpol_type=4 is designed for interpol_var=2'
         nml_ok=.false.
      endif
   endif
#endif

   !-----------------------------------
   ! Rearrange level dependent arrays
   !-----------------------------------
   do i=nlevelmax,levelmin,-1
      jeans_refine(i)=jeans_refine(i-levelmin+1)
   end do
   do i=1,levelmin-1
      jeans_refine(i)=-1
   end do

end subroutine read_refine_params

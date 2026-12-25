!-------------------------------------------------------------------------------
!> module compare_nh3d_igw_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_nh3d_igw.cpp (C++ main
!!      program), which compares the driver of the regional nonhydrostatic 3D dynamical
!!      core (RHOT HEVE) with a mini-driver assembled from the Fortran parts:
!!
!!        felib_cmp_igw_f_init     HexahedralElement, MeshCubeDom3D, the element operator
!!                                 (with Setup_ModalFilter), the fields, the halo exchange
!!                                 (MeshFieldCommCubeDom3D), the RK scheme of each local mesh
!!                                 and AtmDynBnd (Init reads PARAM_ATMOS_DYN_BND of the
!!                                 configuration file given to ScaleSetup; SetBCInfo)
!!        felib_cmp_igw_f_sizes    Np, Ne, NeA of the 3D local mesh, Np, Ne, NeA of the 2D one
!!        felib_cmp_igw_f_mkinit   the initial state of the inertia gravity wave, as
!!                                 model/atm_nonhydro3d/test/case/inertia_gravity_wave
!!                                 (mod_user.F90), except that the potential temperature is
!!                                 evaluated at the nodes (no Galerkin projection)
!!        felib_cmp_igw_f_get/set  a field of a local mesh (with the halo), by its ID below
!!        felib_cmp_igw_f_get2d/set2d  the Coriolis parameter
!!        felib_cmp_igw_f_set_hydrostatic  the halo exchange of the hydrostatic fields and
!!                                 the horizontal gradient of the hydrostatic pressure
!!                                 (as AtmosVars_Read_restart_file and
!!                                 AtmDynDGMDriver_nonhydro3d_update_phyd_hgrad)
!!        felib_cmp_igw_f_step     nstep steps (see step below)
!!        felib_cmp_igw_f_final
!!
!!      lcdomID is 0-based (as in C++). The arrays are host arrays with the shapes of the
!!      Fortran fields: (Np, NeA), (Np2D, NeA2D) for the Coriolis parameter.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_nh3d_igw_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_const, only: &
    PI => CONST_PI, GRAV => CONST_GRAV, Rdry => CONST_Rdry, CPdry => CONST_CPdry, &
    CVdry => CONST_CVdry, PRES00 => CONST_PRE00
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_meshfield_base, only: MeshField2D, MeshField3D
  use scale_meshfieldcomm_base, only: MeshFieldContainer
  use scale_meshfieldcomm_cubedom3d, only: MeshFieldCommCubeDom3D
  use scale_timeint_rk, only: timeint_rk, timeint_rk_var
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd
  use scale_atm_dyn_dgm_modalfilter, only: atm_dyn_dgm_modalfilter_apply
  use scale_atm_dyn_dgm_spongelayer, only: AtmDynSpongeLayer
  use scale_atm_dyn_dgm_hydrostatic, only: hydrostatic_calc_basicstate_constBVFreq
  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    atm_dyn_dgm_nonhydro3d_common_calc_pressure,   &
    atm_dyn_dgm_nonhydro3d_common_calc_therm_phyd, &
    atm_dyn_dgm_nonhydro3d_common_calc_phyd_hgrad_lc
  use scale_atm_dyn_dgm_nonhydro3d_rhot_heve, only: atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend
  implicit none
  private

  ! IDs of the fields (felib_cmp_igw_f_get/set; the same in compare_nh3d_igw.cpp)
  integer, parameter :: DDENS_ID = 0, MOMX_ID = 1, MOMY_ID = 2, MOMZ_ID = 3, DRHOT_ID = 4
  integer, parameter :: PRES_hyd_ID = 5, DENS_hyd_ID = 6, THERM_hyd_ID = 7, PRES_hyd_ref_ID = 8
  integer, parameter :: PRES_ID = 9, Rtot_ID = 10, CVtot_ID = 11, CPtot_ID = 12
  integer, parameter :: DPRES_ID = 13, DPhydDx_ID = 14, DPhydDy_ID = 15
  integer, parameter :: FIELD_NUM = 16
  ! IDs of the variables in the RK scheme (as DENS_VID, ... of the Fortran driver)
  integer, parameter :: DENS_VID = 1, THERM_VID = 2, MOMZ_VID = 3, MOMX_VID = 4, MOMY_VID = 5
  integer, parameter :: PRGVAR_NUM = 5
  integer, parameter :: TP_NUM = 6

  type(HexahedralElement), target, save :: elem
  ! allocatable: deallocated after Final, because MeshCubeDom3D_Final keeps FZ once the
  ! mesh is generated (Init again would fail)
  type(MeshCubeDom3D), allocatable, target, save :: mesh
  type(SparseMat), target, save :: Dx, Dy, Dz, Lift
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr_tp
  type(ElementOperationGeneral), target, save :: optr_g
  class(ElementOperationBase3D), pointer, save :: optr => null()
  ! allocatable for the same reason: ATMOS_dyn_bnd_finalize keeps thermal_fixval
  type(AtmDynBnd), allocatable, save :: bnd
  type(MeshField3D), target, save :: fld(0:FIELD_NUM-1)
  type(MeshField3D), target, save :: tp(TP_NUM)
  type(MeshField2D), target, save :: coriolis
  type(MeshFieldCommCubeDom3D), save :: comm_prg, comm_dpres, comm_hyd
  type(timeint_rk), allocatable, save :: tint(:)
  type(AtmDynSpongeLayer), save :: sponge_layer
  logical, save :: modalfilter_flag = .false.
  logical, save :: spongelayer_flag = .false.
  logical, save :: initialized = .false.

  character(len=*), parameter :: fld_name(0:FIELD_NUM-1) = (/ &
    'DDENS       ', 'MOMX        ', 'MOMY        ', 'MOMZ        ', 'DRHOT       ', &
    'PRES_hyd    ', 'DENS_hyd    ', 'THERM_hyd   ', 'PRES_hyd_ref', 'PRES        ', &
    'Rtot        ', 'CVtot       ', 'CPtot       ', 'DPRES       ', 'DPhydDx     ', &
    'DPhydDy     ' /)

contains

  subroutine felib_cmp_igw_f_init( porder_h, porder_v, tensorprod, &
      NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, perx, pery,   &
      nlocal, nprcx, nprcy, nproc, myrank, dt, filter, sponge,            &
      etac_h, alpha_h, ord_h, etac_v, alpha_v, ord_v, ok ) bind(C, name="felib_cmp_igw_f_init")
    integer(c_int), value :: porder_h, porder_v, tensorprod
    integer(c_int), value :: NeGX, NeGY, NeGZ, perx, pery
    integer(c_int), value :: nlocal, nprcx, nprcy, nproc, myrank, filter, sponge
    real(c_double), value :: xmin, xmax, ymin, ymax, zmin, zmax, dt
    real(c_double), value :: etac_h, alpha_h, etac_v, alpha_v
    integer(c_int), value :: ord_h, ord_v
    integer(c_int), intent(out) :: ok

    integer :: i, n
    class(LocalMesh3D), pointer :: lc
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_igw_f_final()

    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1 )
    call Dy%Init( elem%Dx2 )
    call Dz%Init( elem%Dx3 )
    call Lift%Init( elem%Lift )
    if ( tensorprod /= 0 ) then
      call ElementOperationTensorprod3D_create( elem, optr_tp )
      optr => optr_tp
    else
      call optr_g%Init( elem, Dx, Dy, Dz, Lift )
      optr => optr_g
    end if
    modalfilter_flag = ( filter /= 0 )
    if ( modalfilter_flag ) &
      call optr%Setup_ModalFilter( etac_h, alpha_h, ord_h, etac_v, alpha_v, ord_v )

    allocate( mesh )
    call mesh%Init( NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, &
      perx /= 0, pery /= 0, .false., elem, nlocal, nprcx, nprcy, nproc=nproc, myrank=myrank )
    call mesh%Generate()

    do i=0, FIELD_NUM-1
      call fld(i)%Init( trim(fld_name(i)), "1", mesh )
    end do
    do i=1, TP_NUM
      call tp(i)%Init( "tp", "1", mesh )
    end do
    call coriolis%Init( "CORIOLIS", "1/s", mesh%mesh2D )

    ! the same as the C++ driver and the variable managers of the model:
    ! DDENS, THERM, MOMZ (scalar), MOMX, MOMY (horizontal vector); DPRES; the hydrostatic fields
    call comm_prg%Init( 3, 1, 0, mesh )
    call comm_dpres%Init( 1, 0, 0, mesh )
    call comm_hyd%Init( 4, 0, 0, mesh )

    allocate( tint(mesh%LOCAL_MESH_NUM) )
    do n=1, mesh%LOCAL_MESH_NUM
      lc => mesh%lcmesh_list(n)
      ! Base3D_Init of scale_atm_dyn_dgm_driver_nonhydro3d
      call tint(n)%Init( 'ERK_SSP_4s3o', dt, PRGVAR_NUM, 2, (/ elem%Np, lc%NeA /) )
    end do

    ! Init reads PARAM_ATMOS_DYN_SPONGELAYER
    spongelayer_flag = ( sponge /= 0 )
    if ( spongelayer_flag ) call sponge_layer%Init( mesh, dt )

    allocate( bnd )
    call bnd%Init()
    call bnd%SetBCInfo( mesh )

    initialized = .true.
    ok = 1
    return
  end subroutine felib_cmp_igw_f_init

  subroutine felib_cmp_igw_f_final() bind(C, name="felib_cmp_igw_f_final")
    integer :: i, n
    if ( .not. initialized ) return
    call bnd%Final()
    deallocate( bnd )
    do n=1, size(tint)
      call tint(n)%Final()
    end do
    deallocate( tint )
    call comm_prg%Final(); call comm_dpres%Final(); call comm_hyd%Final()
    call coriolis%Final()
    do i=1, TP_NUM
      call tp(i)%Final()
    end do
    do i=0, FIELD_NUM-1
      call fld(i)%Final()
    end do
    call optr%Final()
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    nullify( optr )
    call mesh%Final()
    deallocate( mesh )
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_cmp_igw_f_final

  subroutine felib_cmp_igw_f_sizes( lcdomID, Np, Ne, NeA, Np2D, Ne2D, NeA2D ) bind(C, name="felib_cmp_igw_f_sizes")
    integer(c_int), value :: lcdomID
    integer(c_int), intent(out) :: Np, Ne, NeA, Np2D, Ne2D, NeA2D
    Np = elem%Np
    Ne = mesh%lcmesh_list(lcdomID+1)%Ne
    NeA = mesh%lcmesh_list(lcdomID+1)%NeA
    Np2D = mesh%mesh2D%lcmesh_list(lcdomID+1)%refElem2D%Np
    Ne2D = mesh%mesh2D%lcmesh_list(lcdomID+1)%Ne
    NeA2D = mesh%mesh2D%lcmesh_list(lcdomID+1)%NeA
    return
  end subroutine felib_cmp_igw_f_sizes

  !> The initial state of the inertia gravity wave (exp_SetInitCond_inertia_gravity_wave
  !! of model/atm_nonhydro3d/test/case/inertia_gravity_wave/mod_user.F90 with the
  !! potential temperature at the nodes), the dry air (Rtot, CVtot, CPtot), PRES_hyd_ref = 0
  !! (AtmosVars_Read_restart_file), THERM_hyd (calc_therm_phyd), the Coriolis parameter
  !! f0 + beta (y - y0) and the pressure (calc_pressure). The halos are not set.
  subroutine felib_cmp_igw_f_mkinit( bv_freq, theta0, dtheta, x_c, y_c, r_x, r_y, &
      f0, beta, y0 ) bind(C, name="felib_cmp_igw_f_mkinit")
    real(c_double), value :: bv_freq, theta0, dtheta, x_c, y_c, r_x, r_y, f0, beta, y0

    integer :: n, ke, p, i
    class(LocalMesh3D), pointer :: lc
    real(RP) :: PT, DENS, RovCp, zmax, zmin
    !-------------------------------------------------------

    RovCp = Rdry / CPdry
    zmin = mesh%zmin_gl; zmax = mesh%zmax_gl
    do n=1, mesh%LOCAL_MESH_NUM
      lc => mesh%lcmesh_list(n)
      do i=0, FIELD_NUM-1
        fld(i)%local(n)%val(:,:) = 0.0_RP
      end do
      do i=1, TP_NUM
        tp(i)%local(n)%val(:,:) = 0.0_RP
      end do
      call hydrostatic_calc_basicstate_constBVFreq( fld(DENS_hyd_ID)%local(n)%val, fld(PRES_hyd_ID)%local(n)%val, &
        bv_freq, theta0, PRES00, lc%pos_en(:,:,1), lc%pos_en(:,:,2), lc%pos_en(:,:,3), lc, elem )
      do ke=lc%NeS, lc%NeE
        do p=1, elem%Np
          PT = theta0 * exp( bv_freq**2 / GRAV * lc%pos_en(p,ke,3) )                   &
             + dtheta * sin( PI * lc%pos_en(p,ke,3) / (zmax - zmin) )                   &
               / ( 1.0_RP + ((lc%pos_en(p,ke,1) - x_c)/r_x)**2 + ((lc%pos_en(p,ke,2) - y_c)/r_y)**2 )
          DENS = fld(PRES_hyd_ID)%local(n)%val(p,ke) &
               / ( Rdry * PT * (fld(PRES_hyd_ID)%local(n)%val(p,ke)/PRES00)**RovCp )
          fld(DDENS_ID)%local(n)%val(p,ke) = DENS - fld(DENS_hyd_ID)%local(n)%val(p,ke)
          fld(Rtot_ID)%local(n)%val(p,ke) = Rdry
          fld(CVtot_ID)%local(n)%val(p,ke) = CVdry
          fld(CPtot_ID)%local(n)%val(p,ke) = CPdry
        end do
      end do
      associate( lc2 => mesh%mesh2D%lcmesh_list(n) )
      do ke=lc2%NeS, lc2%NeE
        coriolis%local(n)%val(:,ke) = f0 + beta * ( lc2%pos_en(:,ke,2) - y0 )
      end do
      end associate
    end do
    call atm_dyn_dgm_nonhydro3d_common_calc_therm_phyd( fld(THERM_hyd_ID), &
      fld(PRES_hyd_ID), fld(DENS_hyd_ID), mesh, .false. )
    call atm_dyn_dgm_nonhydro3d_common_calc_pressure(                                          &
      fld(PRES_ID), fld(DPRES_ID),                                                             &
      fld(DDENS_ID), fld(MOMX_ID), fld(MOMY_ID), fld(MOMZ_ID), fld(DRHOT_ID),                  &
      fld(PRES_hyd_ID), fld(DENS_hyd_ID), fld(THERM_hyd_ID), fld(Rtot_ID), fld(CVtot_ID), fld(CPtot_ID), &
      mesh, .false. )
    return
  end subroutine felib_cmp_igw_f_mkinit

  subroutine felib_cmp_igw_f_get( lcdomID, id, Np, NeA, v ) bind(C, name="felib_cmp_igw_f_get")
    integer(c_int), value :: lcdomID, id, Np, NeA
    real(c_double), intent(out) :: v(Np,NeA)
    v(:,:) = fld(id)%local(lcdomID+1)%val(:,:)
    return
  end subroutine felib_cmp_igw_f_get

  subroutine felib_cmp_igw_f_set( lcdomID, id, Np, NeA, v ) bind(C, name="felib_cmp_igw_f_set")
    integer(c_int), value :: lcdomID, id, Np, NeA
    real(c_double), intent(in) :: v(Np,NeA)
    fld(id)%local(lcdomID+1)%val(:,:) = v(:,:)
    return
  end subroutine felib_cmp_igw_f_set

  subroutine felib_cmp_igw_f_get2d( lcdomID, Np2D, NeA2D, v ) bind(C, name="felib_cmp_igw_f_get2d")
    integer(c_int), value :: lcdomID, Np2D, NeA2D
    real(c_double), intent(out) :: v(Np2D,NeA2D)
    v(:,:) = coriolis%local(lcdomID+1)%val(:,:)
    return
  end subroutine felib_cmp_igw_f_get2d

  subroutine felib_cmp_igw_f_set2d( lcdomID, Np2D, NeA2D, v ) bind(C, name="felib_cmp_igw_f_set2d")
    integer(c_int), value :: lcdomID, Np2D, NeA2D
    real(c_double), intent(in) :: v(Np2D,NeA2D)
    coriolis%local(lcdomID+1)%val(:,:) = v(:,:)
    return
  end subroutine felib_cmp_igw_f_set2d

  !> The halo exchange of PRES_hyd, DENS_hyd, THERM_hyd, PRES_hyd_ref (in the model: the
  !! exchange of the auxiliary variables in AtmosVars_Read_restart_file) and DPhydDx, DPhydDy
  !! (AtmDynDGMDriver_nonhydro3d_update_phyd_hgrad).
  subroutine felib_cmp_igw_f_set_hydrostatic() bind(C, name="felib_cmp_igw_f_set_hydrostatic")
    type(MeshFieldContainer) :: list(4)
    integer :: n
    !-------------------------------------------------------
    list(1)%field3d => fld(PRES_hyd_ID)
    list(2)%field3d => fld(DENS_hyd_ID)
    list(3)%field3d => fld(THERM_hyd_ID)
    list(4)%field3d => fld(PRES_hyd_ref_ID)
    call comm_hyd%Put( list, 1 )
    call comm_hyd%Exchange()
    call comm_hyd%Get( list, 1 )
    do n=1, mesh%LOCAL_MESH_NUM
      call atm_dyn_dgm_nonhydro3d_common_calc_phyd_hgrad_lc( &
        fld(DPhydDx_ID)%local(n)%val, fld(DPhydDy_ID)%local(n)%val,      & ! (out)
        fld(PRES_hyd_ID)%local(n)%val, fld(PRES_hyd_ref_ID)%local(n)%val, & ! (in)
        optr, mesh%lcmesh_list(n), elem                                   ) ! (in)
    end do
    return
  end subroutine felib_cmp_igw_f_set_hydrostatic

  !> nstep steps of AtmDynDGMDriver_nonhydro3d_update (scale_atm_dyn_dgm_driver_nonhydro3d.F90)
  !! with EQS_TYPE NONHYDRO3D_HEVE, without the hiding of the halo exchange
  !! (hide_mpi_comm_flag = .false.), the energy-conserving scheme and
  !! tracers. The comments name the corresponding parts of the update.
  subroutine felib_cmp_igw_f_step( nstep ) bind(C, name="felib_cmp_igw_f_step")
    integer(c_int), value :: nstep

    type(MeshFieldContainer) :: list_prg(PRGVAR_NUM), list_dpres(1)
    type(timeint_rk_var) :: rkvar_list(PRGVAR_NUM, mesh%LOCAL_MESH_NUM)
    integer :: rkvar_IDs(PRGVAR_NUM)
    integer :: istep, rkstage, n, tintbuf_ind
    class(LocalMesh3D), pointer :: lc
    !-------------------------------------------------------

    ! the order of the prognostic variables in the halo exchange (PROG_VARS%MeshFieldComm_Exchange)
    list_prg(1)%field3d => fld(DDENS_ID)
    list_prg(2)%field3d => fld(DRHOT_ID)
    list_prg(3)%field3d => fld(MOMZ_ID)
    list_prg(4)%field3d => fld(MOMX_ID)
    list_prg(5)%field3d => fld(MOMY_ID)
    list_dpres(1)%field3d => fld(DPRES_ID)

    do n=1, mesh%LOCAL_MESH_NUM
      rkvar_list(1,n)%var2D => fld(DDENS_ID)%local(n)%val
      rkvar_list(2,n)%var2D => fld(DRHOT_ID)%local(n)%val
      rkvar_list(3,n)%var2D => fld(MOMZ_ID)%local(n)%val
      rkvar_list(4,n)%var2D => fld(MOMX_ID)%local(n)%val
      rkvar_list(5,n)%var2D => fld(MOMY_ID)%local(n)%val
    end do
    rkvar_IDs(:) = (/ DENS_VID, THERM_VID, MOMZ_VID, MOMX_VID, MOMY_VID /)

    do istep=1, nstep
      do rkstage=1, tint(1)%nstage

        !- Exchange halo data
        call comm_prg%Put( list_prg, 1 )
        call comm_prg%Exchange()
        call comm_prg%Get( list_prg, 1 )

        !- Calculate pressure perturbation
        call atm_dyn_dgm_nonhydro3d_common_calc_pressure(                                        &
          fld(PRES_ID), fld(DPRES_ID),                                                           &
          fld(DDENS_ID), fld(MOMX_ID), fld(MOMY_ID), fld(MOMZ_ID), fld(DRHOT_ID),                &
          fld(PRES_hyd_ID), fld(DENS_hyd_ID), fld(THERM_hyd_ID), fld(Rtot_ID), fld(CVtot_ID), fld(CPtot_ID), &
          mesh, .false. )

        !- Exchange halo data (AUXDYNVAR3D_manager: DPRES)
        call comm_dpres%Put( list_dpres, 1 )
        call comm_dpres%Exchange()
        call comm_dpres%Get( list_dpres, 1 )

        !- Apply boundary conditions
        do n=1, mesh%LOCAL_MESH_NUM
          lc => mesh%lcmesh_list(n)
          call bnd%ApplyBC_PROGVARS_lc( n,                                                     & ! (in)
            fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val,   & ! (inout)
            fld(MOMZ_ID)%local(n)%val, fld(DRHOT_ID)%local(n)%val,                              & ! (inout)
            fld(DENS_hyd_ID)%local(n)%val, fld(PRES_hyd_ID)%local(n)%val,                       & ! (in)
            lc%Gsqrt, lc%GsqrtH, lc%GIJ(:,:,1,1), lc%GIJ(:,:,1,2), lc%GIJ(:,:,2,2),             & ! (in)
            lc%GI3(:,:,1), lc%GI3(:,:,2),                                                       & ! (in)
            lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3),                      & ! (in)
            lc%VMapM, lc%VMapP, lc%VMapB, lc, lc%refElem3D, lc%lcmesh2D, lc%lcmesh2D%refElem2D  ) ! (in)
        end do

        !- Calculate the tendency with the explicit part
        do n=1, mesh%LOCAL_MESH_NUM
          lc => mesh%lcmesh_list(n)
          tintbuf_ind = tint(n)%tend_buf_indmap(rkstage)
          call atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend(                                       &
            tint(n)%tend_buf2D_ex(:,:,DENS_VID,tintbuf_ind),                                    & ! (out)
            tint(n)%tend_buf2D_ex(:,:,MOMX_VID,tintbuf_ind),                                    & ! (out)
            tint(n)%tend_buf2D_ex(:,:,MOMY_VID,tintbuf_ind),                                    & ! (out)
            tint(n)%tend_buf2D_ex(:,:,MOMZ_VID,tintbuf_ind),                                    & ! (out)
            tint(n)%tend_buf2D_ex(:,:,THERM_VID,tintbuf_ind),                                   & ! (out)
            fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val,   & ! (in)
            fld(MOMZ_ID)%local(n)%val, fld(DRHOT_ID)%local(n)%val, fld(DPRES_ID)%local(n)%val,  & ! (in)
            fld(DENS_hyd_ID)%local(n)%val, fld(PRES_hyd_ID)%local(n)%val,                       & ! (in)
            fld(PRES_hyd_ref_ID)%local(n)%val, fld(THERM_hyd_ID)%local(n)%val,                  & ! (in)
            coriolis%local(n)%val, fld(Rtot_ID)%local(n)%val, fld(CVtot_ID)%local(n)%val,       & ! (in)
            fld(CPtot_ID)%local(n)%val, fld(DPhydDx_ID)%local(n)%val, fld(DPhydDy_ID)%local(n)%val, & ! (in)
            tp(1)%local(n)%val, tp(2)%local(n)%val, tp(3)%local(n)%val,                         & ! (in)
            tp(4)%local(n)%val, tp(5)%local(n)%val, tp(6)%local(n)%val,                         & ! (in)
            optr, Dx, Dy, Dz, Dx, Dy, Dz, Lift,                                                 & ! (in) (Sx, Sy, Sz are not used)
            lc, lc%refElem3D, lc%lcmesh2D, lc%lcmesh2D%refElem2D                                ) ! (in)

          !- Sponge layer
          if ( spongelayer_flag ) then
            call sponge_layer%AddTend(                                                            &
              tint(n)%tend_buf2D_ex(:,:,MOMX_VID,tintbuf_ind),                                    & ! (inout)
              tint(n)%tend_buf2D_ex(:,:,MOMY_VID,tintbuf_ind),                                    & ! (inout)
              tint(n)%tend_buf2D_ex(:,:,MOMZ_VID,tintbuf_ind),                                    & ! (inout)
              fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, fld(MOMZ_ID)%local(n)%val,    & ! (in)
              lc, lc%refElem3D                                                                    ) ! (in)
          end if
        end do

        !- Advance (ATM_DYN_update_advance)
        do n=1, mesh%LOCAL_MESH_NUM
          lc => mesh%lcmesh_list(n)
          call tint(n)%Advance_varlist( rkstage, rkvar_list(:,n), rkvar_IDs, 1, elem%Np, lc%NeS, lc%NeE )
        end do
      end do ! end for RK loop

      !- Modal filter (ATM_DYN_update_modalfilter)
      if ( modalfilter_flag ) then
        do n=1, mesh%LOCAL_MESH_NUM
          call atm_dyn_dgm_modalfilter_apply(                                                 &
            fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, & ! (inout)
            fld(MOMZ_ID)%local(n)%val, fld(DRHOT_ID)%local(n)%val,                            & ! (inout)
            mesh%lcmesh_list(n), elem, optr, do_weight_Gsqrt = .true.                         ) ! (in)
        end do
      end if

      !- Pressure (ATM_DYN_update_post)
      call atm_dyn_dgm_nonhydro3d_common_calc_pressure(                                        &
        fld(PRES_ID), fld(DPRES_ID),                                                           &
        fld(DDENS_ID), fld(MOMX_ID), fld(MOMY_ID), fld(MOMZ_ID), fld(DRHOT_ID),                &
        fld(PRES_hyd_ID), fld(DENS_hyd_ID), fld(THERM_hyd_ID), fld(Rtot_ID), fld(CVtot_ID), fld(CPtot_ID), &
        mesh, .false. )
    end do
    return
  end subroutine felib_cmp_igw_f_step

end module compare_nh3d_igw_f

!-------------------------------------------------------------------------------
!> module compare_global_nonhydro3d_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_global_nonhydro3d.cpp
!!      (C++ main program), which compares the global nonhydrostatic 3D dynamical core
!!      (RHOT HEVE and HEVI, shallow atmosphere) on the cubed sphere:
!!
!!        felib_cmp_gnh_f_init        HexahedralElement, MeshCubedSphereDom3D, the element
!!                                    operator, the fields, the halo exchange, the RK scheme
!!        felib_cmp_gnh_f_vcoord      MeshCubedSphereDom3D%Set_geometric_with_vcoord
!!        felib_cmp_gnh_f_set, _get   the fields (IDs below)
!!        felib_cmp_gnh_f_numflux     numflux_get_generalhvc of HEVE or HEVI
!!        felib_cmp_gnh_f_cal_tend    the explicit tendencies of HEVE or HEVI
!!        felib_cmp_gnh_f_cal_vi      the implicit tendencies of HEVI
!!        felib_cmp_gnh_f_trc         the tracer advection: the coefficients of the stabilization
!!                                    term, the mass flux at the faces, the numerical flux,
!!                                    the FCT coefficients and the tendency
!!        felib_cmp_gnh_f_hydrostatic the halos of the hydrostatic fields, and DPhydDx, DPhydDy
!!        felib_cmp_gnh_f_step        time steps, the same procedure as
!!                                    AtmDynDGMDriver_nonhydro3d_update (which needs the
!!                                    variable managers of the model)
!!        felib_cmp_gnh_f_final
!!
!!      n (the local mesh) is 1-based. Host builds only.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_global_nonhydro3d_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_meshfield_base, only: MeshField2D, MeshField3D
  use scale_meshfieldcomm_base, only: MeshFieldContainer
  use scale_meshfieldcomm_cubedspheredom3d, only: MeshFieldCommCubedSphereDom3D
  use scale_timeint_rk, only: timeint_rk, timeint_rk_var
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd
  use scale_atm_dyn_dgm_modalfilter, only: atm_dyn_dgm_modalfilter_apply
  use scale_atm_dyn_dgm_hevi_vi_store, only: AtmDynDGM_HEVI_vi_store
  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    atm_dyn_dgm_nonhydro3d_common_calc_pressure, &
    atm_dyn_dgm_nonhydro3d_common_calc_phyd_hgrad_lc
  use scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux, only: &
    heve_numflux => atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalhvc
  use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux, only: &
    hevi_numflux => atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalhvc
  use scale_atm_dyn_dgm_trcadvect3d_heve, only: &
    atm_dyn_dgm_trcadvect3d_heve_Init, atm_dyn_dgm_trcadvect3d_heve_Final, &
    atm_dyn_dgm_trcadvect3d_save_massflux,                                 &
    atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest,                     &
    atm_dyn_dgm_trcadvect3d_heve_prep_massflux,                            &
    atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef,                            &
    atm_dyn_dgm_trcadvect3d_heve_cal_tend
  use scale_atm_dyn_dgm_globalnonhydro3d_rhot_heve, only: &
    heve_Init => atm_dyn_dgm_globalnonhydro3d_rhot_heve_Init,   &
    heve_Final => atm_dyn_dgm_globalnonhydro3d_rhot_heve_Final, &
    heve_cal_tend => atm_dyn_dgm_globalnonhydro3d_rhot_heve_cal_tend_shallow_atm
  use scale_atm_dyn_dgm_globalnonhydro3d_rhot_hevi, only: &
    hevi_Init => atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Init,         &
    hevi_Final => atm_dyn_dgm_globalnonhydro3d_rhot_hevi_Final,       &
    hevi_cal_tend => atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_tend, &
    hevi_cal_vi => atm_dyn_dgm_globalnonhydro3d_rhot_hevi_cal_vi
  implicit none
  private

  ! IDs of the fields (the same in compare_global_nonhydro3d.cpp)
  integer, parameter :: DDENS_ID = 0, MOMX_ID = 1, MOMY_ID = 2, MOMZ_ID = 3, DRHOT_ID = 4, DPRES_ID = 5
  integer, parameter :: DENS_hyd_ID = 6, PRES_hyd_ID = 7, PRES_hyd_ref_ID = 8, THERM_hyd_ID = 9
  integer, parameter :: Rtot_ID = 10, CVtot_ID = 11, CPtot_ID = 12, DPhydDx_ID = 13, DPhydDy_ID = 14
  integer, parameter :: TP_ID = 15       ! 15-20: DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p
  integer, parameter :: PRES_ID = 21
  integer, parameter :: Q0_ID = 22       ! 22-26: DDENS, MOMX, MOMY, MOMZ, DRHOT at the time level n
  integer, parameter :: DT_ID = 27       ! 27-31: DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
  integer, parameter :: FIELD_NUM = 32
  ! IDs of the variables in the RK scheme (as DENS_VID, ... of the Fortran driver)
  integer, parameter :: DENS_VID = 1, THERM_VID = 2, MOMZ_VID = 3, MOMX_VID = 4, MOMY_VID = 5
  integer, parameter :: PRGVAR_NUM = 5

  type(HexahedralElement), allocatable, target, save :: elem
  type(MeshCubedSphereDom3D), allocatable, target, save :: mesh
  type(SparseMat), target, save :: Dx, Dy, Dz, Lift
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr_tp
  ! allocatable: its Final keeps the modal filter
  type(ElementOperationGeneral), allocatable, target, save :: optr_g
  class(ElementOperationBase3D), pointer, save :: optr => null()
  type(AtmDynBnd), allocatable, save :: bnd
  type(MeshField3D), allocatable, target, save :: fld(:)
  type(MeshField2D), target, save :: coriolis
  type(MeshFieldCommCubedSphereDom3D), allocatable, save :: comm_prg, comm_dpres, comm_hyd
  type(timeint_rk), allocatable, save :: tint(:)
  type(AtmDynDGM_HEVI_vi_store), allocatable, target, save :: vi_store
  logical, save :: hevi = .false., modalfilter_flag = .false.

contains

  subroutine felib_cmp_gnh_f_init( porder_h, porder_v, tensorprod, NeG, NeGZ, RPlanet, zmax, &
      nlocal, nproc, myrank, hevi_, dt, filter, etac, alpha, ord, ok ) bind(C, name="felib_cmp_gnh_f_init")
    integer(c_int), value :: porder_h, porder_v, tensorprod, NeG, NeGZ, nlocal, nproc, myrank, hevi_, filter, ord
    real(c_double), value :: RPlanet, zmax, dt, etac, alpha
    integer(c_int), intent(out) :: ok

    integer :: i, n
    character(len=16) :: tint_type
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    hevi = ( hevi_ /= 0 )
    modalfilter_flag = ( filter /= 0 )

    allocate( elem, mesh, bnd, fld(0:FIELD_NUM-1), comm_prg, comm_dpres, comm_hyd )
    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1 )
    call Dy%Init( elem%Dx2 )
    call Dz%Init( elem%Dx3 )
    call Lift%Init( elem%Lift )
    if ( tensorprod /= 0 ) then
      call ElementOperationTensorprod3D_create( elem, optr_tp )
      optr => optr_tp
    else
      allocate( optr_g )
      call optr_g%Init( elem, Dx, Dy, Dz, Lift )
      optr => optr_g
    end if
    if ( modalfilter_flag ) call optr%Setup_ModalFilter( etac, alpha, ord, etac, alpha, ord )

    call mesh%Init( NeG, NeG, NeGZ, RPlanet, 0.0_RP, zmax, elem, nlocal, nproc=nproc, myrank=myrank, &
      shallow_approx=.true. )
    call mesh%Generate()

    do i=0, FIELD_NUM-1
      call fld(i)%Init( "fld", "1", mesh )
      do n=1, mesh%LOCAL_MESH_NUM
        fld(i)%local(n)%val(:,:) = 0.0_RP
      end do
    end do
    call coriolis%Init( "CORIOLIS", "1/s", mesh%mesh2D )
    do n=1, mesh%LOCAL_MESH_NUM
      coriolis%local(n)%val(:,:) = 0.0_RP
    end do

    call comm_prg%Init( 3, 1, 0, mesh )
    call comm_dpres%Init( 1, 0, 0, mesh )
    call comm_hyd%Init( 4, 0, 0, mesh )

    tint_type = 'ERK_SSP_4s3o'
    if ( hevi ) tint_type = 'IMEX_ARK324'
    allocate( tint(mesh%LOCAL_MESH_NUM) )
    do n=1, mesh%LOCAL_MESH_NUM
      call tint(n)%Init( tint_type, dt, PRGVAR_NUM, 2, (/ elem%Np, mesh%lcmesh_list(n)%NeA /) )
    end do

    call bnd%Init()
    call bnd%SetBCInfo( mesh )

    if ( hevi ) then
      call hevi_Init( mesh )
      allocate( vi_store )
      call vi_store%Init( mesh )
    else
      call heve_Init( mesh )
    end if
    ok = 1
    return
  end subroutine felib_cmp_gnh_f_init

  subroutine felib_cmp_gnh_f_final() bind(C, name="felib_cmp_gnh_f_final")
    integer :: i, n
    if ( hevi ) then
      call vi_store%Final()
      deallocate( vi_store )
      call hevi_Final()
    else
      call heve_Final()
    end if
    call bnd%Final()
    do n=1, size(tint)
      call tint(n)%Final()
    end do
    call comm_prg%Final(); call comm_dpres%Final(); call comm_hyd%Final()
    call coriolis%Final()
    do i=0, FIELD_NUM-1
      call fld(i)%Final()
    end do
    call optr%Final()
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    if ( allocated(optr_g) ) deallocate( optr_g )
    nullify( optr )
    call mesh%Final()
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    deallocate( tint, elem, mesh, bnd, fld, comm_prg, comm_dpres, comm_hyd )
    return
  end subroutine felib_cmp_gnh_f_final

  !> Ne, NeA, panelID of the local mesh n
  subroutine felib_cmp_gnh_f_info( n, info ) bind(C, name="felib_cmp_gnh_f_info")
    integer(c_int), value :: n
    integer(c_int), intent(out) :: info(3)
    info(:) = (/ mesh%lcmesh_list(n)%Ne, mesh%lcmesh_list(n)%NeA, mesh%lcmesh_list(n)%panelID /)
    return
  end subroutine felib_cmp_gnh_f_info

  subroutine felib_cmp_gnh_f_vcoord( n, Np, NeA, GsqrtV, zlev, G13, G23 ) bind(C, name="felib_cmp_gnh_f_vcoord")
    integer(c_int), value :: n, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    call mesh%Set_geometric_with_vcoord( n, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_gnh_f_vcoord

  subroutine felib_cmp_gnh_f_set( n, id, Np, NeA, v ) bind(C, name="felib_cmp_gnh_f_set")
    integer(c_int), value :: n, id, Np, NeA
    real(c_double), intent(in) :: v(Np,NeA)
    fld(id)%local(n)%val(:,:) = v(:,:)
    return
  end subroutine felib_cmp_gnh_f_set

  subroutine felib_cmp_gnh_f_get( n, id, Np, NeA, v ) bind(C, name="felib_cmp_gnh_f_get")
    integer(c_int), value :: n, id, Np, NeA
    real(c_double), intent(out) :: v(Np,NeA)
    v(:,:) = fld(id)%local(n)%val(:,:)
    return
  end subroutine felib_cmp_gnh_f_get

  subroutine felib_cmp_gnh_f_numflux( n, NfpTot, Ne, del_flux ) bind(C, name="felib_cmp_gnh_f_numflux")
    integer(c_int), value :: n, NfpTot, Ne
    real(c_double), intent(out) :: del_flux(NfpTot,PRGVAR_NUM,Ne)
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(n) )
    if ( hevi ) then
      call hevi_numflux( del_flux, &
        fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, fld(MOMZ_ID)%local(n)%val, &
        fld(DRHOT_ID)%local(n)%val, fld(DPRES_ID)%local(n)%val, fld(DENS_hyd_ID)%local(n)%val, &
        fld(PRES_hyd_ID)%local(n)%val, fld(THERM_hyd_ID)%local(n)%val, fld(Rtot_ID)%local(n)%val, &
        fld(CVtot_ID)%local(n)%val, fld(CPtot_ID)%local(n)%val, &
        lc%Gsqrt, lc%GIJ(:,:,1,1), lc%GIJ(:,:,1,2), lc%GIJ(:,:,2,2), lc%GsqrtH, lc%gam, lc%GI3(:,:,1), lc%GI3(:,:,2), &
        lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3), lc%VMapM, lc%VMapP, elem%IndexH2Dto3D_bnd, &
        lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    else
      call heve_numflux( del_flux, &
        fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, fld(MOMZ_ID)%local(n)%val, &
        fld(DRHOT_ID)%local(n)%val, fld(DPRES_ID)%local(n)%val, fld(DENS_hyd_ID)%local(n)%val, &
        fld(PRES_hyd_ID)%local(n)%val, fld(THERM_hyd_ID)%local(n)%val, fld(Rtot_ID)%local(n)%val, &
        fld(CVtot_ID)%local(n)%val, fld(CPtot_ID)%local(n)%val, &
        lc%Gsqrt, lc%GIJ(:,:,1,1), lc%GIJ(:,:,1,2), lc%GIJ(:,:,2,2), lc%GsqrtH, lc%gam, lc%GI3(:,:,1), lc%GI3(:,:,2), &
        lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3), lc%VMapM, lc%VMapP, elem%IndexH2Dto3D_bnd, &
        lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    end if
    end associate
    return
  end subroutine felib_cmp_gnh_f_numflux

  subroutine cal_tend( n, DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt )
    integer, intent(in) :: n
    real(RP), intent(inout), dimension(elem%Np,mesh%lcmesh_list(n)%NeA) :: DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(n) )
    if ( hevi ) then
      call hevi_cal_tend( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
        fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, fld(MOMZ_ID)%local(n)%val, &
        fld(DRHOT_ID)%local(n)%val, fld(DPRES_ID)%local(n)%val, fld(DENS_hyd_ID)%local(n)%val, &
        fld(PRES_hyd_ID)%local(n)%val, fld(PRES_hyd_ref_ID)%local(n)%val, fld(THERM_hyd_ID)%local(n)%val, &
        coriolis%local(n)%val, fld(Rtot_ID)%local(n)%val, fld(CVtot_ID)%local(n)%val, fld(CPtot_ID)%local(n)%val, &
        fld(DPhydDx_ID)%local(n)%val, fld(DPhydDy_ID)%local(n)%val, &
        fld(TP_ID)%local(n)%val, fld(TP_ID+1)%local(n)%val, fld(TP_ID+2)%local(n)%val, &
        fld(TP_ID+3)%local(n)%val, fld(TP_ID+4)%local(n)%val, fld(TP_ID+5)%local(n)%val, &
        optr, Dx, Dy, Dz, Dx, Dy, Dz, Lift, lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    else
      call heve_cal_tend( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
        fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, fld(MOMZ_ID)%local(n)%val, &
        fld(DRHOT_ID)%local(n)%val, fld(DPRES_ID)%local(n)%val, fld(DENS_hyd_ID)%local(n)%val, &
        fld(PRES_hyd_ID)%local(n)%val, fld(PRES_hyd_ref_ID)%local(n)%val, fld(THERM_hyd_ID)%local(n)%val, &
        coriolis%local(n)%val, fld(Rtot_ID)%local(n)%val, fld(CVtot_ID)%local(n)%val, fld(CPtot_ID)%local(n)%val, &
        fld(DPhydDx_ID)%local(n)%val, fld(DPhydDy_ID)%local(n)%val, &
        fld(TP_ID)%local(n)%val, fld(TP_ID+1)%local(n)%val, fld(TP_ID+2)%local(n)%val, &
        fld(TP_ID+3)%local(n)%val, fld(TP_ID+4)%local(n)%val, fld(TP_ID+5)%local(n)%val, &
        optr, Dx, Dy, Dz, Dx, Dy, Dz, Lift, lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    end if
    end associate
    return
  end subroutine cal_tend

  !> The explicit tendencies into the fields DT_ID, ...
  subroutine felib_cmp_gnh_f_cal_tend( n ) bind(C, name="felib_cmp_gnh_f_cal_tend")
    integer(c_int), value :: n
    call cal_tend( n, fld(DT_ID)%local(n)%val, fld(DT_ID+1)%local(n)%val, fld(DT_ID+2)%local(n)%val, &
      fld(DT_ID+3)%local(n)%val, fld(DT_ID+4)%local(n)%val )
    return
  end subroutine felib_cmp_gnh_f_cal_tend

  subroutine cal_vi( n, DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
      DDENS0, MOMX0, MOMY0, MOMZ0, DRHOT0, impl_fac, dt )
    integer, intent(in) :: n
    real(RP), intent(inout), dimension(elem%Np,mesh%lcmesh_list(n)%NeA) :: DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
    real(RP), intent(in), dimension(elem%Np,mesh%lcmesh_list(n)%NeA) :: DDENS0, MOMX0, MOMY0, MOMZ0, DRHOT0
    real(RP), intent(in) :: impl_fac, dt
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(n) )
    call hevi_cal_vi( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
      fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, fld(MOMZ_ID)%local(n)%val, &
      fld(DRHOT_ID)%local(n)%val, fld(DENS_hyd_ID)%local(n)%val, fld(PRES_hyd_ID)%local(n)%val, &
      fld(THERM_hyd_ID)%local(n)%val, DDENS0, MOMX0, MOMY0, MOMZ0, DRHOT0, &
      fld(Rtot_ID)%local(n)%val, fld(CVtot_ID)%local(n)%val, fld(CPtot_ID)%local(n)%val, &
      optr, Dz, Lift, vi_store, impl_fac, dt, lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    end associate
    return
  end subroutine cal_vi

  !> The implicit tendencies into the fields DT_ID, ..., with q^n in Q0_ID, ...
  subroutine felib_cmp_gnh_f_cal_vi( n, impl_fac, dt ) bind(C, name="felib_cmp_gnh_f_cal_vi")
    integer(c_int), value :: n
    real(c_double), value :: impl_fac, dt
    call vi_store%Release()
    call cal_vi( n, fld(DT_ID)%local(n)%val, fld(DT_ID+1)%local(n)%val, fld(DT_ID+2)%local(n)%val, &
      fld(DT_ID+3)%local(n)%val, fld(DT_ID+4)%local(n)%val, fld(Q0_ID)%local(n)%val, fld(Q0_ID+1)%local(n)%val, &
      fld(Q0_ID+2)%local(n)%val, fld(Q0_ID+3)%local(n)%val, fld(Q0_ID+4)%local(n)%val, impl_fac, dt )
    call vi_store%Release()
    return
  end subroutine felib_cmp_gnh_f_cal_vi

  subroutine felib_cmp_gnh_f_hydrostatic() bind(C, name="felib_cmp_gnh_f_hydrostatic")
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
  end subroutine felib_cmp_gnh_f_hydrostatic

  subroutine calc_pressure()
    call atm_dyn_dgm_nonhydro3d_common_calc_pressure( fld(PRES_ID), fld(DPRES_ID),             &
      fld(DDENS_ID), fld(MOMX_ID), fld(MOMY_ID), fld(MOMZ_ID), fld(DRHOT_ID),                  &
      fld(PRES_hyd_ID), fld(DENS_hyd_ID), fld(THERM_hyd_ID), fld(Rtot_ID), fld(CVtot_ID), fld(CPtot_ID), &
      mesh, .false. )
    return
  end subroutine calc_pressure

  !> The tracer advection on the local mesh n, with the mass flux (MOMX, MOMY, MOMZ), the tracer in
  !! Q0_ID+4, DDENS0 in Q0_ID, RHOQ_tp in TP_ID.
  !! mode = 0: atm_dyn_dgm_trcadvect3d_save_massflux with the scheme of felib_cmp_gnh_f_init (one
  !! stage with the weights wh and wv), 1: ..._cal_alphdens_advtest
  subroutine felib_cmp_gnh_f_trc( n, mode, Np, NeA, NfpTot, Ne, wh, wv, rk_c, dt, &
      alph_M, alph_P, momflx_M, momflx_P, numflux, fct_coef, QTRC_dt ) bind(C, name="felib_cmp_gnh_f_trc")
    integer(c_int), value :: n, mode, Np, NeA, NfpTot, Ne
    real(c_double), value :: wh, wv, rk_c, dt
    real(c_double), intent(inout), dimension(NfpTot,Ne) :: alph_M, alph_P, momflx_M, momflx_P, numflux
    real(c_double), intent(inout) :: fct_coef(Np,NeA) !< in: the halo, out: the interior
    real(c_double), intent(inout) :: QTRC_dt(Np,NeA)

    type(SparseMat) :: FaceIntMat
    real(RP), allocatable, dimension(:,:) :: mx, my, mz, cx, cy, cz, JFscale, upw_sign, alph_vi
    !-------------------------------------------------------
    allocate( mx(Np,NeA), my(Np,NeA), mz(Np,NeA), cx(Np,NeA), cy(Np,NeA), cz(Np,NeA) )
    allocate( JFscale(NfpTot,Ne), upw_sign(NfpTot,Ne), alph_vi(NfpTot,Ne) )
    associate( lc => mesh%lcmesh_list(n), DDENS => fld(DDENS_ID)%local(n)%val, MOMX => fld(MOMX_ID)%local(n)%val, &
      MOMY => fld(MOMY_ID)%local(n)%val, MOMZ => fld(MOMZ_ID)%local(n)%val,                                       &
      DENS_hyd => fld(DENS_hyd_ID)%local(n)%val, QTRC => fld(Q0_ID+4)%local(n)%val )
    call atm_dyn_dgm_trcadvect3d_heve_Init( mesh, FaceIntMat )
    if ( mode == 0 ) then
      call atm_dyn_dgm_trcadvect3d_save_massflux( mx, my, mz, alph_M, alph_P, alph_vi, &
        DDENS, MOMX, MOMY, MOMZ, fld(DPRES_ID)%local(n)%val, DENS_hyd, fld(PRES_hyd_ID)%local(n)%val,       &
        fld(Rtot_ID)%local(n)%val, fld(CVtot_ID)%local(n)%val, fld(CPtot_ID)%local(n)%val, lc, elem, 1, wh, wv, hevi )
    else
      call atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest( alph_M, alph_P, DDENS, MOMX, MOMY, MOMZ, DENS_hyd, &
        lc%Gsqrt, lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3), lc%VMapM, lc%VMapP, lc, elem )
    end if
    call atm_dyn_dgm_trcadvect3d_heve_prep_massflux( momflx_M, momflx_P, JFscale, cx, cy, cz, MOMX, MOMY, MOMZ, &
      lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    call atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef( fct_coef, numflux, upw_sign, QTRC, momflx_M, momflx_P, JFscale, &
      fld(TP_ID)%local(n)%val, alph_M, alph_P, DENS_hyd, DDENS, fld(Q0_ID)%local(n)%val, rk_c, dt, FaceIntMat,       &
      lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D, .false. )
    call atm_dyn_dgm_trcadvect3d_heve_cal_tend( QTRC_dt, QTRC, cx, cy, cz, numflux, momflx_M, upw_sign, fct_coef, &
      fld(TP_ID)%local(n)%val, optr, lc, elem, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    call FaceIntMat%Final()
    call atm_dyn_dgm_trcadvect3d_heve_Final()
    end associate
    return
  end subroutine felib_cmp_gnh_f_trc

  !> nstep steps of AtmDynDGMDriver_nonhydro3d_update (scale_atm_dyn_dgm_driver_nonhydro3d.F90)
  !! without the hiding of the halo exchange, the sponge layer and tracers.
  subroutine felib_cmp_gnh_f_step( nstep ) bind(C, name="felib_cmp_gnh_f_step")
    integer(c_int), value :: nstep

    type(MeshFieldContainer) :: list_prg(PRGVAR_NUM), list_dpres(1)
    type(timeint_rk_var) :: rkvar_list(PRGVAR_NUM, mesh%LOCAL_MESH_NUM)
    integer :: rkvar_IDs(PRGVAR_NUM), fids(PRGVAR_NUM)
    integer :: istep, rkstage, n, iv, ib
    class(LocalMesh3D), pointer :: lc
    !-------------------------------------------------------

    ! the order of the prognostic variables in the halo exchange (PROG_VARS%MeshFieldComm_Exchange)
    fids(:) = (/ DDENS_ID, DRHOT_ID, MOMZ_ID, MOMX_ID, MOMY_ID /)
    rkvar_IDs(:) = (/ DENS_VID, THERM_VID, MOMZ_VID, MOMX_VID, MOMY_VID /)
    do iv=1, PRGVAR_NUM
      list_prg(iv)%field3d => fld(fids(iv))
      do n=1, mesh%LOCAL_MESH_NUM
        rkvar_list(iv,n)%var2D => fld(fids(iv))%local(n)%val
      end do
    end do
    list_dpres(1)%field3d => fld(DPRES_ID)

    do istep=1, nstep
      if ( hevi ) then
        do n=1, mesh%LOCAL_MESH_NUM
          lc => mesh%lcmesh_list(n)
          do iv=1, PRGVAR_NUM
            call tint(n)%StoreVar0( fld(fids(iv))%local(n)%val, rkvar_IDs(iv), 1, elem%Np, lc%NeS, lc%NeE )
          end do
        end do
      end if

      do rkstage=1, tint(1)%nstage
        if ( hevi ) then
          do n=1, mesh%LOCAL_MESH_NUM
            lc => mesh%lcmesh_list(n)
            ib = tint(n)%tend_buf_indmap(rkstage)
            call cal_vi( n, &
              tint(n)%tend_buf2D_im(:,:,DENS_VID,ib), tint(n)%tend_buf2D_im(:,:,MOMX_VID,ib), &
              tint(n)%tend_buf2D_im(:,:,MOMY_VID,ib), tint(n)%tend_buf2D_im(:,:,MOMZ_VID,ib), &
              tint(n)%tend_buf2D_im(:,:,THERM_VID,ib),                                        &
              tint(n)%var0_2D(:,:,DENS_VID), tint(n)%var0_2D(:,:,MOMX_VID), tint(n)%var0_2D(:,:,MOMY_VID), &
              tint(n)%var0_2D(:,:,MOMZ_VID), tint(n)%var0_2D(:,:,THERM_VID),                  &
              tint(n)%Get_implicit_diagfac(rkstage), tint(n)%Get_deltime() )
            do iv=1, PRGVAR_NUM
              call tint(n)%StoreImplicit( rkstage, fld(fids(iv))%local(n)%val, rkvar_IDs(iv), 1, elem%Np, lc%NeS, lc%NeE )
            end do
          end do
        end if

        call comm_prg%Put( list_prg, 1 )
        call comm_prg%Exchange()
        call comm_prg%Get( list_prg, 1 )

        call calc_pressure()

        call comm_dpres%Put( list_dpres, 1 )
        call comm_dpres%Exchange()
        call comm_dpres%Get( list_dpres, 1 )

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

        do n=1, mesh%LOCAL_MESH_NUM
          ib = tint(n)%tend_buf_indmap(rkstage)
          call cal_tend( n, &
            tint(n)%tend_buf2D_ex(:,:,DENS_VID,ib), tint(n)%tend_buf2D_ex(:,:,MOMX_VID,ib), &
            tint(n)%tend_buf2D_ex(:,:,MOMY_VID,ib), tint(n)%tend_buf2D_ex(:,:,MOMZ_VID,ib), &
            tint(n)%tend_buf2D_ex(:,:,THERM_VID,ib) )
        end do
        do n=1, mesh%LOCAL_MESH_NUM
          lc => mesh%lcmesh_list(n)
          call tint(n)%Advance_varlist( rkstage, rkvar_list(:,n), rkvar_IDs, 1, elem%Np, lc%NeS, lc%NeE )
        end do
      end do ! end for RK loop
      if ( hevi ) call vi_store%Release()

      if ( modalfilter_flag ) then
        do n=1, mesh%LOCAL_MESH_NUM
          call atm_dyn_dgm_modalfilter_apply(                                                 &
            fld(DDENS_ID)%local(n)%val, fld(MOMX_ID)%local(n)%val, fld(MOMY_ID)%local(n)%val, & ! (inout)
            fld(MOMZ_ID)%local(n)%val, fld(DRHOT_ID)%local(n)%val,                            & ! (inout)
            mesh%lcmesh_list(n), elem, optr, do_weight_Gsqrt = .true.                         ) ! (in)
        end do
      end if
      call calc_pressure()
    end do
    return
  end subroutine felib_cmp_gnh_f_step

end module compare_global_nonhydro3d_f

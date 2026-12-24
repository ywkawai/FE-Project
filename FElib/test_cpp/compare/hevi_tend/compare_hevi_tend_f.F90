!-------------------------------------------------------------------------------
!> module compare_hevi_tend_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_hevi_tend.cpp
!!      (C++ main program), which compares the HEVI tendencies of the regional
!!      nonhydrostatic 3D dynamical core with the RHOT scheme on the same inputs:
!!
!!        felib_cmp_hevi_f_init        HexahedralElement, MeshCubeDom3D (one process, Generate),
!!                                     the element operator (tensor-product or general) and
!!                                     atm_dyn_dgm_nonhydro3d_rhot_hevi_Init
!!        felib_cmp_hevi_f_set_vcoord  MeshCubeDom3D%Set_geometric_with_vcoord
!!        felib_cmp_hevi_f_numflux     atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc
!!        felib_cmp_hevi_f_cal_tend    atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend
!!        felib_cmp_hevi_f_set_reuse   the flags of the reuse of the LU factors in the vi_store
!!        felib_cmp_hevi_f_cal_vi      atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi
!!        felib_cmp_hevi_f_release     vi_store%Release
!!        felib_cmp_hevi_f_final
!!
!!      The arrays come from C++ (host arrays) with the shapes of the Fortran
!!      dummy arguments: (Np, NeA) for the 3D fields, (Np2D, NeA2D) for the 2D ones.
!!      Host builds only (the OpenACC build of FElib is compared on the host side too:
!!      the arrays are not on the device).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_hevi_tend_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_localmesh_2d, only: LocalMesh2D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi, only: &
    atm_dyn_dgm_nonhydro3d_rhot_hevi_Init, atm_dyn_dgm_nonhydro3d_rhot_hevi_Final, &
    atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend, atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi
  use scale_atm_dyn_dgm_hevi_vi_store, only: AtmDynDGM_HEVI_vi_store
  use scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux, only: &
    atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc
  implicit none
  private

  integer, parameter :: PRGVAR_NUM = 5

  type(HexahedralElement), target, save :: elem
  ! allocatable: deallocated after Final, because MeshCubeDom3D_Final keeps FZ once the
  ! mesh is generated (Init again would fail)
  type(MeshCubeDom3D), allocatable, target, save :: mesh
  type(SparseMat), target, save :: Dx, Dy, Dz, Lift
  type(SparseMat), save :: Dx2D, Dy2D, Lift2D
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr_tp
  type(ElementOperationGeneral), target, save :: optr_g
  class(ElementOperationBase3D), pointer, save :: optr => null()
  type(AtmDynDGM_HEVI_vi_store), target, save :: vi_store
  logical, save :: reuse_var3 = .false.  !< The kernels support the reuse of the LU factors of var3
  logical, save :: initialized = .false.

contains

  !> Set up the element, the mesh (periodic flags: 0 or 1) and the operator
  !! (tensorprod /= 0: ElementOperationTensorProd3D, which needs porder_h = porder_v;
  !! otherwise ElementOperationGeneral). Returns the sizes, and ok = 0 if the
  !! Fortran side is not built with RP = double.
  subroutine felib_cmp_hevi_f_init( porder_h, porder_v, lumped, tensorprod, &
      NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, perx, pery, perz,     &
      Np, Ne, NeA, NfpTot, Np2D, NeA2D, ok ) bind(C, name="felib_cmp_hevi_f_init")
    integer(c_int), value :: porder_h, porder_v, lumped, tensorprod
    integer(c_int), value :: NeGX, NeGY, NeGZ, perx, pery, perz
    real(c_double), value :: xmin, xmax, ymin, ymax, zmin, zmax
    integer(c_int), intent(out) :: Np, Ne, NeA, NfpTot, Np2D, NeA2D, ok
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_hevi_f_final()

    call elem%Init( porder_h, porder_v, lumped /= 0 )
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

    allocate( mesh )
    call mesh%Init( NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, &
      perx /= 0, pery /= 0, perz /= 0, elem, 1, 1, 1, nproc=1, myrank=0 )
    call mesh%Generate()

    call Dx2D%Init( mesh%refElem2D%Dx1 )
    call Dy2D%Init( mesh%refElem2D%Dx2 )
    call Lift2D%Init( mesh%refElem2D%Lift )

    call atm_dyn_dgm_nonhydro3d_rhot_hevi_Init( mesh )
    call vi_store%Init( mesh )
    reuse_var3 = vi_store%step_store_list(1)%var3%reuse_enabled

    Np = elem%Np
    Ne = mesh%lcmesh_list(1)%Ne
    NeA = mesh%lcmesh_list(1)%NeA
    NfpTot = elem%NfpTot
    Np2D = mesh%refElem2D%Np
    NeA2D = mesh%mesh2D%lcmesh_list(1)%NeA
    initialized = .true.
    ok = 1
    return
  end subroutine felib_cmp_hevi_f_init

  subroutine felib_cmp_hevi_f_final() bind(C, name="felib_cmp_hevi_f_final")
    if ( .not. initialized ) return
    call vi_store%Final()
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_Final()
    call optr%Final()
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    nullify( optr )
    call Dx2D%Final(); call Dy2D%Final(); call Lift2D%Final()
    call mesh%Final()
    deallocate( mesh )
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_cmp_hevi_f_final

  subroutine felib_cmp_hevi_f_set_vcoord( Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_hevi_f_set_vcoord")
    integer(c_int), value :: Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    !-------------------------------------------------------
    call mesh%Set_geometric_with_vcoord( 1, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_hevi_f_set_vcoord

  !> del_flux (NfpTot, 5, Ne) of the numerical flux.
  subroutine felib_cmp_hevi_f_numflux( Np, NeA, NfpTot, Ne, del_flux, &
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot ) &
      bind(C, name="felib_cmp_hevi_f_numflux")
    integer(c_int), value :: Np, NeA, NfpTot, Ne
    real(c_double), intent(out) :: del_flux(NfpTot,PRGVAR_NUM,Ne)
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, &
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(1) )
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_numflux_get_generalvc( del_flux, &
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot, &
      lc%Gsqrt, lc%GI3(:,:,1), lc%GI3(:,:,2),                                                &
      lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3),                         &
      lc%VMapM, lc%VMapP, lc, elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    end associate
    return
  end subroutine felib_cmp_hevi_f_numflux

  !> The tendencies (Np, NeA; the interior elements are written).
  subroutine felib_cmp_hevi_f_cal_tend( Np, NeA, Np2D, NeA2D,       &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  &
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES,                        &
      DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,                  &
      CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,               &
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p )         &
      bind(C, name="felib_cmp_hevi_f_cal_tend")
    integer(c_int), value :: Np, NeA, Np2D, NeA2D
    real(c_double), intent(inout), dimension(Np,NeA) :: DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, &
      DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,   &
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p
    real(c_double), intent(in) :: CORIOLIS(Np2D,NeA2D)
    !-------------------------------------------------------
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_tend(       &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES,               & ! (in)
      DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
      CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
      optr, Dx, Dy, Dz, Dx, Dy, Dz, Lift,                  & ! (in) (Sx, Sy, Sz are not used)
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    return
  end subroutine felib_cmp_hevi_f_cal_tend

  !> Whether alpha and the LU factors are reused until the release (VI_reuse_lu_flag). As in
  !! vi_store%Init, those of var3 are not reused if the kernels do not support it (p_v /= p_h).
  subroutine felib_cmp_hevi_f_set_reuse( reuse ) bind(C, name="felib_cmp_hevi_f_set_reuse")
    integer(c_int), value :: reuse
    !-------------------------------------------------------
    call vi_store%Release()
    vi_store%step_store_list(1)%var3%reuse_enabled = reuse /= 0 .and. reuse_var3
    vi_store%step_store_list(1)%uv%reuse_enabled   = reuse /= 0
    vi_store%step_store_list(1)%alph%reuse_enabled = reuse /= 0
    return
  end subroutine felib_cmp_hevi_f_set_reuse

  subroutine felib_cmp_hevi_f_release() bind(C, name="felib_cmp_hevi_f_release")
    call vi_store%Release()
    return
  end subroutine felib_cmp_hevi_f_release

  !> The implicit tendencies (Np, NeA; the interior elements are written). *0: the state at the time level n.
  subroutine felib_cmp_hevi_f_cal_vi( Np, NeA,       &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,   &
      DDENS, MOMX, MOMY, MOMZ, DRHOT,                &
      DENS_hyd, PRES_hyd, THERM_hyd,                 &
      DDENS0, MOMX0, MOMY0, MOMZ0, DRHOT0,           &
      Rtot, CVtot, CPtot, impl_fac, dt )             &
      bind(C, name="felib_cmp_hevi_f_cal_vi")
    integer(c_int), value :: Np, NeA
    real(c_double), intent(inout), dimension(Np,NeA) :: DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DRHOT, &
      DENS_hyd, PRES_hyd, THERM_hyd, DDENS0, MOMX0, MOMY0, MOMZ0, DRHOT0, Rtot, CVtot, CPtot
    real(c_double), value :: impl_fac, dt
    !-------------------------------------------------------
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_cal_vi(  &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, & ! (out)
      DDENS, MOMX, MOMY, MOMZ, DRHOT,              & ! (in)
      DENS_hyd, PRES_hyd, THERM_hyd,               & ! (in)
      DDENS0, MOMX0, MOMY0, MOMZ0, DRHOT0,         & ! (in)
      Rtot, CVtot, CPtot,                          & ! (in)
      optr, Dz, Lift, vi_store, impl_fac, dt,      & ! (in)
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    return
  end subroutine felib_cmp_hevi_f_cal_vi

end module compare_hevi_tend_f

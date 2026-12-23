!-------------------------------------------------------------------------------
!> module compare_heve_tend_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_heve_tend.cpp
!!      (C++ main program), which compares the HEVE tendency of the regional
!!      nonhydrostatic 3D dynamical core with the RHOT scheme on the same inputs:
!!
!!        felib_cmp_heve_f_init        HexahedralElement, MeshCubeDom3D (one process, Generate),
!!                                     the element operator (tensor-product or general) and
!!                                     atm_dyn_dgm_nonhydro3d_rhot_heve_Init
!!        felib_cmp_heve_f_get_mesh    the arrays of the local mesh (for the comparison of the meshes)
!!        felib_cmp_heve_f_get_metric  MeshUtil_VCoord_GetMetric (terrain-following coordinate)
!!        felib_cmp_heve_f_set_vcoord  MeshCubeDom3D%Set_geometric_with_vcoord
!!        felib_cmp_heve_f_numflux     atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc
!!        felib_cmp_heve_f_cal_tend    atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend
!!        felib_cmp_heve_f_final
!!
!!      The arrays come from C++ (host arrays) with the shapes of the Fortran
!!      dummy arguments: (Np, NeA) for the 3D fields, (Np2D, NeA2D) for the 2D ones.
!!      Host builds only (the OpenACC build of FElib is compared on the host side too:
!!      the arrays are not on the device).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_heve_tend_f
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
  use scale_meshutil_vcoord, only: &
    MeshUtil_VCoord_GetMetric, MESH_VCOORD_TERRAIN_FOLLOWING_ID
  use scale_atm_dyn_dgm_nonhydro3d_rhot_heve, only: &
    atm_dyn_dgm_nonhydro3d_rhot_heve_Init, atm_dyn_dgm_nonhydro3d_rhot_heve_Final, &
    atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend
  use scale_atm_dyn_dgm_nonhydro3d_rhot_heve_numflux, only: &
    atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc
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
  logical, save :: initialized = .false.

contains

  !> Set up the element, the mesh (periodic flags: 0 or 1) and the operator
  !! (tensorprod /= 0: ElementOperationTensorProd3D, which needs porder_h = porder_v;
  !! otherwise ElementOperationGeneral). Returns the sizes, and ok = 0 if the
  !! Fortran side is not built with RP = double.
  subroutine felib_cmp_heve_f_init( porder_h, porder_v, lumped, tensorprod, &
      NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, perx, pery, perz,     &
      Np, Ne, NeA, NfpTot, Np2D, NeA2D, ok ) bind(C, name="felib_cmp_heve_f_init")
    integer(c_int), value :: porder_h, porder_v, lumped, tensorprod
    integer(c_int), value :: NeGX, NeGY, NeGZ, perx, pery, perz
    real(c_double), value :: xmin, xmax, ymin, ymax, zmin, zmax
    integer(c_int), intent(out) :: Np, Ne, NeA, NfpTot, Np2D, NeA2D, ok
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_heve_f_final()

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

    call atm_dyn_dgm_nonhydro3d_rhot_heve_Init( mesh )

    Np = elem%Np
    Ne = mesh%lcmesh_list(1)%Ne
    NeA = mesh%lcmesh_list(1)%NeA
    NfpTot = elem%NfpTot
    Np2D = mesh%refElem2D%Np
    NeA2D = mesh%mesh2D%lcmesh_list(1)%NeA
    initialized = .true.
    ok = 1
    return
  end subroutine felib_cmp_heve_f_init

  subroutine felib_cmp_heve_f_final() bind(C, name="felib_cmp_heve_f_final")
    if ( .not. initialized ) return
    call atm_dyn_dgm_nonhydro3d_rhot_heve_Final()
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
  end subroutine felib_cmp_heve_f_final

  !> The arrays of the local mesh (VMapM and VMapP are 1-based, as in Fortran).
  subroutine felib_cmp_heve_f_get_mesh( Np, Ne, NeA, NfpTot, &
      VMapM, VMapP, normal_fn, Fscale, Escale, Gsqrt, GI3, zlev, EMap3Dto2D ) &
      bind(C, name="felib_cmp_heve_f_get_mesh")
    integer(c_int), value :: Np, Ne, NeA, NfpTot
    integer(c_int), intent(out) :: VMapM(NfpTot,Ne), VMapP(NfpTot,Ne), EMap3Dto2D(Ne)
    real(c_double), intent(out) :: normal_fn(NfpTot,Ne,3), Fscale(NfpTot,Ne), Escale(Np,Ne,3,3)
    real(c_double), intent(out) :: Gsqrt(Np,NeA), GI3(Np,NeA,2), zlev(Np,Ne)
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(1) )
    VMapM(:,:) = lc%VMapM(1:NfpTot,1:Ne)
    VMapP(:,:) = lc%VMapP(1:NfpTot,1:Ne)
    EMap3Dto2D(:) = lc%EMap3Dto2D(1:Ne)
    normal_fn(:,:,:) = lc%normal_fn(1:NfpTot,1:Ne,1:3)
    Fscale(:,:) = lc%Fscale(1:NfpTot,1:Ne)
    Escale(:,:,:,:) = lc%Escale(1:Np,1:Ne,1:3,1:3)
    Gsqrt(:,:) = lc%Gsqrt(1:Np,1:NeA)
    GI3(:,:,:) = lc%GI3(1:Np,1:NeA,1:2)
    zlev(:,:) = lc%zlev(1:Np,1:Ne)
    end associate
    return
  end subroutine felib_cmp_heve_f_get_mesh

  !> The metrics of the terrain-following coordinate from topo (Np2D, NeA2D).
  subroutine felib_cmp_heve_f_get_metric( Np, NeA, Np2D, NeA2D, topo, zTop, &
      G13, G23, zlev, GsqrtV ) bind(C, name="felib_cmp_heve_f_get_metric")
    integer(c_int), value :: Np, NeA, Np2D, NeA2D
    real(c_double), intent(in) :: topo(Np2D,NeA2D)
    real(c_double), value :: zTop
    real(c_double), intent(out) :: G13(Np,NeA), G23(Np,NeA), zlev(Np,NeA)
    real(c_double), intent(inout) :: GsqrtV(Np,NeA)
    !-------------------------------------------------------
    call MeshUtil_VCoord_GetMetric( G13, G23, zlev, GsqrtV,                  & ! (out)
      topo, zTop, MESH_VCOORD_TERRAIN_FOLLOWING_ID,                           & ! (in)
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D,  & ! (in)
      Dx2D, Dy2D, Lift2D                                                      ) ! (in)
    return
  end subroutine felib_cmp_heve_f_get_metric

  subroutine felib_cmp_heve_f_set_vcoord( Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_heve_f_set_vcoord")
    integer(c_int), value :: Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    !-------------------------------------------------------
    call mesh%Set_geometric_with_vcoord( 1, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_heve_f_set_vcoord

  !> del_flux (NfpTot, 5, Ne) of the numerical flux.
  subroutine felib_cmp_heve_f_numflux( Np, NeA, NfpTot, Ne, del_flux, &
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot ) &
      bind(C, name="felib_cmp_heve_f_numflux")
    integer(c_int), value :: Np, NeA, NfpTot, Ne
    real(c_double), intent(out) :: del_flux(NfpTot,PRGVAR_NUM,Ne)
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, &
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(1) )
    call atm_dyn_dgm_nonhydro3d_rhot_heve_numflux_get_generalvc( del_flux, &
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CVtot, CPtot, &
      lc%Gsqrt, lc%GI3(:,:,1), lc%GI3(:,:,2),                                                &
      lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3),                         &
      lc%VMapM, lc%VMapP, lc, elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    end associate
    return
  end subroutine felib_cmp_heve_f_numflux

  !> The tendencies (Np, NeA; the interior elements are written).
  subroutine felib_cmp_heve_f_cal_tend( Np, NeA, Np2D, NeA2D,       &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  &
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES,                        &
      DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,                  &
      CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,               &
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p )         &
      bind(C, name="felib_cmp_heve_f_cal_tend")
    integer(c_int), value :: Np, NeA, Np2D, NeA2D
    real(c_double), intent(inout), dimension(Np,NeA) :: DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES, &
      DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,   &
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p
    real(c_double), intent(in) :: CORIOLIS(Np2D,NeA2D)
    !-------------------------------------------------------
    call atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend(       &
      DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,         & ! (out)
      DDENS, MOMX, MOMY, MOMZ, DRHOT, DPRES,               & ! (in)
      DENS_hyd, PRES_hyd, PRES_hyd_ref, THERM_hyd,         & ! (in)
      CORIOLIS, Rtot, CVtot, CPtot, DPhydDx, DPhydDy,      & ! (in)
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p, & ! (in)
      optr, Dx, Dy, Dz, Dx, Dy, Dz, Lift,                  & ! (in) (Sx, Sy, Sz are not used)
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    return
  end subroutine felib_cmp_heve_f_cal_tend

end module compare_heve_tend_f

!-------------------------------------------------------------------------------
!> module compare_bnd_modalfilter_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_bnd_modalfilter.cpp
!!      (C++ main program), which compares the boundary conditions and the modal
!!      filter of the atmospheric dynamical cores on the same inputs:
!!
!!        felib_cmp_bnd_f_init         HexahedralElement, MeshCubeDom3D (one process,
!!                                     NLocalMeshPerPrc local meshes along x), the element
!!                                     operator with Setup_ModalFilter, and AtmDynBnd
!!                                     (Init reads PARAM_ATMOS_DYN_BND of the configuration
!!                                     file given to ScaleSetup; SetBCInfo)
!!        felib_cmp_bnd_f_sizes        Ne, NeA of a local mesh
!!        felib_cmp_bnd_f_set_vcoord   MeshCubeDom3D%Set_geometric_with_vcoord
!!        felib_cmp_bnd_f_bcinfo       the boundary lists of AtmDynBnd and Inquire_bound_flag
!!        felib_cmp_bnd_f_applybc      AtmDynBnd%ApplyBC_PROGVARS_lc
!!        felib_cmp_bnd_f_modalfilter  atm_dyn_dgm_modalfilter_apply
!!        felib_cmp_bnd_f_final
!!
!!      lcdomID is 0-based (as in C++). The arrays are host arrays with the shapes of
!!      the Fortran dummy arguments: (Np, NeA) for the fields.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_bnd_modalfilter_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd
  use scale_atm_dyn_dgm_modalfilter, only: atm_dyn_dgm_modalfilter_apply
  implicit none
  private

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
  logical, save :: initialized = .false.

contains

  subroutine felib_cmp_bnd_f_init( porder_h, porder_v, tensorprod, &
      NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, perx, pery, perz, nlocal, &
      etac_h, alpha_h, ord_h, etac_v, alpha_v, ord_v, ok ) bind(C, name="felib_cmp_bnd_f_init")
    integer(c_int), value :: porder_h, porder_v, tensorprod
    integer(c_int), value :: NeGX, NeGY, NeGZ, perx, pery, perz, nlocal
    real(c_double), value :: xmin, xmax, ymin, ymax, zmin, zmax
    real(c_double), value :: etac_h, alpha_h, etac_v, alpha_v
    integer(c_int), value :: ord_h, ord_v
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_bnd_f_final()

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
    call optr%Setup_ModalFilter( etac_h, alpha_h, ord_h, etac_v, alpha_v, ord_v )

    allocate( mesh )
    call mesh%Init( NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, &
      perx /= 0, pery /= 0, perz /= 0, elem, nlocal, nlocal, 1, nproc=1, myrank=0 )
    call mesh%Generate()

    allocate( bnd )
    call bnd%Init()
    call bnd%SetBCInfo( mesh )

    initialized = .true.
    ok = 1
    return
  end subroutine felib_cmp_bnd_f_init

  subroutine felib_cmp_bnd_f_final() bind(C, name="felib_cmp_bnd_f_final")
    if ( .not. initialized ) return
    call bnd%Final()
    deallocate( bnd )
    call optr%Final()
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    nullify( optr )
    call mesh%Final()
    deallocate( mesh )
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_cmp_bnd_f_final

  subroutine felib_cmp_bnd_f_sizes( lcdomID, Ne, NeA, list_size, fnode_num ) bind(C, name="felib_cmp_bnd_f_sizes")
    integer(c_int), value :: lcdomID
    integer(c_int), intent(out) :: Ne, NeA, list_size, fnode_num
    Ne = mesh%lcmesh_list(lcdomID+1)%Ne
    NeA = mesh%lcmesh_list(lcdomID+1)%NeA
    list_size = size( bnd%VelBC_list(lcdomID+1)%list )
    fnode_num = bnd%VelBC_list(lcdomID+1)%fnode_num
    return
  end subroutine felib_cmp_bnd_f_sizes

  subroutine felib_cmp_bnd_f_set_vcoord( lcdomID, Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_bnd_f_set_vcoord")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    call mesh%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_bnd_f_set_vcoord

  !> The boundary lists (types and values) and the face nodes with a velocity boundary
  !! condition (fnode_p and fnode_ke 1-based), and Inquire_bound_flag (0 or 1).
  subroutine felib_cmp_bnd_f_bcinfo( lcdomID, list_size, fnode_num, NfpTotNe, &
      vel_list, thermal_list, thermal_val, fnode_p, fnode_ke, fnode_type, is_bound ) &
      bind(C, name="felib_cmp_bnd_f_bcinfo")
    integer(c_int), value :: lcdomID, list_size, fnode_num, NfpTotNe
    integer(c_int), intent(out) :: vel_list(list_size), thermal_list(list_size)
    real(c_double), intent(out) :: thermal_val(list_size)
    integer(c_int), intent(out) :: fnode_p(fnode_num), fnode_ke(fnode_num), fnode_type(fnode_num)
    integer(c_int), intent(out) :: is_bound(NfpTotNe)
    logical :: flag(NfpTotNe)
    !-------------------------------------------------------
    associate( vbc => bnd%VelBC_list(lcdomID+1), tbc => bnd%ThermalBC_list(lcdomID+1), &
               lc => mesh%lcmesh_list(lcdomID+1) )
    vel_list(:) = vbc%list(:)
    thermal_list(:) = tbc%list(:)
    thermal_val(:) = tbc%val(:)
    if ( fnode_num > 0 ) then
      fnode_p(:) = vbc%fnode_p(:)
      fnode_ke(:) = vbc%fnode_ke(:)
      fnode_type(:) = vbc%fnode_type(:)
    end if
    call bnd%Inquire_bound_flag( flag, lcdomID+1, lc%VMapM, lc%VMapP, lc%VMapB, lc, elem )
    is_bound(:) = merge( 1, 0, flag(:) )
    end associate
    return
  end subroutine felib_cmp_bnd_f_bcinfo

  subroutine felib_cmp_bnd_f_applybc( lcdomID, Np, NeA, DDENS, MOMX, MOMY, MOMZ, THERM, DENS_hyd, PRES_hyd ) &
      bind(C, name="felib_cmp_bnd_f_applybc")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(inout), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, THERM
    real(c_double), intent(in), dimension(Np,NeA) :: DENS_hyd, PRES_hyd
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(lcdomID+1) )
    call bnd%ApplyBC_PROGVARS_lc( lcdomID+1,                                     & ! (in)
      DDENS, MOMX, MOMY, MOMZ, THERM,                                             & ! (inout)
      DENS_hyd, PRES_hyd,                                                         & ! (in)
      lc%Gsqrt, lc%GsqrtH, lc%GIJ(:,:,1,1), lc%GIJ(:,:,1,2), lc%GIJ(:,:,2,2),     & ! (in)
      lc%GI3(:,:,1), lc%GI3(:,:,2),                                               & ! (in)
      lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3),              & ! (in)
      lc%VMapM, lc%VMapP, lc%VMapB, lc, lc%refElem3D, lc%lcmesh2D, lc%lcmesh2D%refElem2D )
    end associate
    return
  end subroutine felib_cmp_bnd_f_applybc

  subroutine felib_cmp_bnd_f_modalfilter( lcdomID, Np, NeA, DDENS, MOMX, MOMY, MOMZ, DRHOT, weight ) &
      bind(C, name="felib_cmp_bnd_f_modalfilter")
    integer(c_int), value :: lcdomID, Np, NeA, weight
    real(c_double), intent(inout), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DRHOT
    !-------------------------------------------------------
    call atm_dyn_dgm_modalfilter_apply( DDENS, MOMX, MOMY, MOMZ, DRHOT, &
      mesh%lcmesh_list(lcdomID+1), elem, optr, do_weight_Gsqrt = (weight /= 0) )
    return
  end subroutine felib_cmp_bnd_f_modalfilter

end module compare_bnd_modalfilter_f

!-------------------------------------------------------------------------------
!> module compare_bl_turbulence_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_bl_turbulence.cpp (C++ main program),
!!      which compares the boundary layer turbulence on the regional and global domains:
!!
!!        felib_cmp_bl_f_init        HexahedralElement, MeshCubeDom3D (one process, nlocal local meshes
!!                                   along x) or, for RPlanet > 0, MeshCubedSphereDom3D, and
!!                                   atm_phy_bl_dgm_mynn_lv2_Init
!!        felib_cmp_bl_f_set_vcoord  Set_geometric_with_vcoord of the mesh
!!        felib_cmp_bl_f_coef        atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef on a local mesh
!!        felib_cmp_bl_f_final
!!
!!      lcdomID is 0-based (as in C++).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_bl_turbulence_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_atm_phy_bl_dgm_mynn_lv2, only: &
    atm_phy_bl_dgm_mynn_lv2_Init, atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef
  implicit none
  private

  type(HexahedralElement), target, save :: elem
  ! allocatable: made again for each case (see compare_bnd_modalfilter_f.F90)
  type(MeshCubeDom3D), allocatable, target, save :: mesh_r         ! one of the two is allocated
  type(MeshCubedSphereDom3D), allocatable, target, save :: mesh_g
  type(SparseMat), save :: Dx, Dy, Dz, Lift

contains

  subroutine felib_cmp_bl_f_init( porder_h, porder_v, NeGX, NeGY, NeGZ, xmax, ymax, zmax, nlocal, &
      RPlanet, ok ) bind(C, name="felib_cmp_bl_f_init")
    integer(c_int), value :: porder_h, porder_v, NeGX, NeGY, NeGZ, nlocal
    real(c_double), value :: xmax, ymax, zmax, RPlanet
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return

    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1 )
    call Dy%Init( elem%Dx2 )
    call Dz%Init( elem%Dx3 )
    call Lift%Init( elem%Lift )

    if ( RPlanet > 0.0_RP ) then
      allocate( mesh_g )
      call mesh_g%Init( NeGX, NeGY, NeGZ, RPlanet, 0.0_RP, zmax, elem, nlocal, nproc=1, myrank=0, shallow_approx=.true. )
      call mesh_g%Generate()
      call atm_phy_bl_dgm_mynn_lv2_Init( mesh_g )
    else
      allocate( mesh_r )
      call mesh_r%Init( NeGX, NeGY, NeGZ, 0.0_RP, xmax, 0.0_RP, ymax, 0.0_RP, zmax, &
        .true., .true., .false., elem, nlocal, nlocal, 1, nproc=1, myrank=0 )
      call mesh_r%Generate()
      call atm_phy_bl_dgm_mynn_lv2_Init( mesh_r )
    end if
    ok = 1
    return
  end subroutine felib_cmp_bl_f_init

  subroutine felib_cmp_bl_f_final() bind(C, name="felib_cmp_bl_f_final")
    if ( allocated(mesh_g) ) then
      call mesh_g%Final()
      deallocate( mesh_g )
    else
      call mesh_r%Final()
      deallocate( mesh_r )
    end if
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    return
  end subroutine felib_cmp_bl_f_final

  subroutine felib_cmp_bl_f_set_vcoord( lcdomID, Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_bl_f_set_vcoord")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    if ( allocated(mesh_g) ) then
      call mesh_g%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    else
      call mesh_r%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    end if
    return
  end subroutine felib_cmp_bl_f_set_vcoord

  subroutine felib_cmp_bl_f_coef( lcdomID, Np, Ne, NeA, DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot, Nu, Kh, TKE ) &
      bind(C, name="felib_cmp_bl_f_coef")
    integer(c_int), value :: lcdomID, Np, Ne, NeA
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot
    real(c_double), intent(out), dimension(Np,Ne) :: Nu, Kh, TKE

    type(LocalMesh3D), pointer :: lmesh
    real(RP), allocatable, dimension(:,:) :: NuA, KhA, TKEA, zero
    logical, allocatable :: is_bound(:,:)
    !-------------------------------------------------------
    call get_lcmesh( lcdomID, lmesh )
    allocate( NuA(Np,NeA), KhA(Np,NeA), TKEA(Np,NeA), zero(Np,NeA), is_bound(elem%NfpTot,Ne) )
    zero(:,:) = 0.0_RP; is_bound(:,:) = .false.   ! no effect on the results
    call atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef( NuA, KhA, TKEA, &
      DDENS, MOMX, MOMY, zero, zero, DENS_hyd, zero, Rtot, zero, PT, Dz, Lift, lmesh, elem, is_bound )
    Nu(:,:) = NuA(:,1:Ne); Kh(:,:) = KhA(:,1:Ne); TKE(:,:) = TKEA(:,1:Ne)
    return
  end subroutine felib_cmp_bl_f_coef

!- private ------

  subroutine get_lcmesh( lcdomID, lmesh )
    integer, intent(in) :: lcdomID
    type(LocalMesh3D), pointer, intent(out) :: lmesh
    if ( allocated(mesh_g) ) then
      lmesh => mesh_g%lcmesh_list(lcdomID+1)
    else
      lmesh => mesh_r%lcmesh_list(lcdomID+1)
    end if
    return
  end subroutine get_lcmesh

end module compare_bl_turbulence_f

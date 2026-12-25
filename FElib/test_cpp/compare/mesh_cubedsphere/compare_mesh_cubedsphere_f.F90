!-------------------------------------------------------------------------------
!> module compare_mesh_cubedsphere_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_mesh_cubedsphere.cpp
!!      (C++ main program):
!!
!!        felib_cmp_csmesh_f_init    MeshCubedSphereDom3D (shallow atmosphere) of any rank
!!        felib_cmp_csmesh_f_maps    the maps of the tiles
!!        felib_cmp_csmesh_f_vcoord  MeshCubedSphereDom3D%Set_geometric_with_vcoord
!!        felib_cmp_csmesh_f_lc2d    the arrays of a 2D local mesh
!!        felib_cmp_csmesh_f_lc3d    the arrays of a 3D local mesh
!!        felib_cmp_csmesh_f_final
!!
!!      All the IDs and indices are 1-based, as in Fortran; n is the local mesh.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_mesh_cubedsphere_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  implicit none
  private

  type(HexahedralElement), allocatable, target, save :: elem
  type(MeshCubedSphereDom3D), allocatable, target, save :: mesh

contains

  subroutine felib_cmp_csmesh_f_init( porder_h, porder_v, NeG, NeGZ, RPlanet, zmin, zmax, FZ, &
      nlocal, nprocs, myrank, dom_vol, ok ) bind(C, name="felib_cmp_csmesh_f_init")
    integer(c_int), value :: porder_h, porder_v, NeG, NeGZ, nlocal, nprocs, myrank
    real(c_double), value :: RPlanet, zmin, zmax
    real(c_double), intent(in) :: FZ(NeGZ+1)
    real(c_double), intent(out) :: dom_vol(2)
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return
    ok = 1
    allocate( elem, mesh )
    call elem%Init( porder_h, porder_v, .false. )
    call mesh%Init( NeG, NeG, NeGZ, RPlanet, zmin, zmax, elem, nlocal, nproc=nprocs, myrank=myrank, FZ=FZ, &
      shallow_approx=.true. )
    call mesh%Generate()
    dom_vol(1) = mesh%mesh2D%dom_vol
    dom_vol(2) = mesh%dom_vol
    return
  end subroutine felib_cmp_csmesh_f_init

  subroutine felib_cmp_csmesh_f_final() bind(C, name="felib_cmp_csmesh_f_final")
    !-------------------------------------------------------
    call mesh%Final()
    call elem%Final()
    deallocate( mesh, elem )
    return
  end subroutine felib_cmp_csmesh_f_final

  subroutine felib_cmp_csmesh_f_maps( Ntile, t3, f3, p3, t2, f2, p2, lc, rank ) &
      bind(C, name="felib_cmp_csmesh_f_maps")
    integer(c_int), value :: Ntile
    integer(c_int), intent(out) :: t3(6,Ntile), f3(6,Ntile), p3(6,Ntile)
    integer(c_int), intent(out) :: t2(4,Ntile), f2(4,Ntile), p2(4,Ntile)
    integer(c_int), intent(out) :: lc(Ntile), rank(Ntile)
    !-------------------------------------------------------
    t3(:,:) = mesh%tileID_globalMap(:,:)
    f3(:,:) = mesh%tileFaceID_globalMap(:,:)
    p3(:,:) = mesh%tilePanelID_globalMap(:,:)
    t2(:,:) = mesh%mesh2D%tileID_globalMap(:,:)
    f2(:,:) = mesh%mesh2D%tileFaceID_globalMap(:,:)
    p2(:,:) = mesh%mesh2D%tilePanelID_globalMap(:,:)
    lc(:) = mesh%tileID_global2localMap(:)
    rank(:) = mesh%PRCRank_globalMap(:)
    return
  end subroutine felib_cmp_csmesh_f_maps

  subroutine felib_cmp_csmesh_f_vcoord( n, Np, NeA, GsqrtV, zlev, G13, G23 ) bind(C, name="felib_cmp_csmesh_f_vcoord")
    integer(c_int), value :: n, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    !-------------------------------------------------------
    call mesh%Set_geometric_with_vcoord( n, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_csmesh_f_vcoord

  subroutine felib_cmp_csmesh_f_lc2d( n, Np, Ne, NeA, NfpTot, NB, ids, ext, pos_en, normal_fn, sJ, J, Escale, Fscale, &
      Gsqrt, G_ij, GIJ, lon, lat, VMapM, VMapP, VMapB ) bind(C, name="felib_cmp_csmesh_f_lc2d")
    integer(c_int), value :: n, Np, Ne, NeA, NfpTot, NB
    integer(c_int), intent(out) :: ids(7)
    real(c_double), intent(out) :: ext(4), pos_en(Np,Ne,2), normal_fn(NfpTot,Ne,2), sJ(NfpTot,Ne), J(Np,Ne)
    real(c_double), intent(out) :: Escale(Np,Ne,2,2), Fscale(NfpTot,Ne), Gsqrt(Np,NeA)
    real(c_double), intent(out) :: G_ij(Np,Ne,2,2), GIJ(Np,Ne,2,2), lon(Np,Ne), lat(Np,Ne)
    integer(c_int), intent(out) :: VMapM(NfpTot,Ne), VMapP(NfpTot,Ne), VMapB(NB)
    !-------------------------------------------------------
    associate( lc => mesh%mesh2D%lcmesh_list(n) )
    ids(:) = (/ lc%tileID, lc%panelID, lc%Ne, lc%NeA, lc%NeX, lc%NeY, size(lc%VMapB) /)
    if ( Ne /= lc%Ne .or. NeA /= lc%NeA .or. NB /= size(lc%VMapB) ) return
    ext(:) = (/ lc%xmin, lc%xmax, lc%ymin, lc%ymax /)
    pos_en(:,:,:) = lc%pos_en(:,:,:); normal_fn(:,:,:) = lc%normal_fn(:,:,:)
    sJ(:,:) = lc%sJ(:,:); J(:,:) = lc%J(:,:); Escale(:,:,:,:) = lc%Escale(:,:,:,:); Fscale(:,:) = lc%Fscale(:,:)
    Gsqrt(:,:) = lc%Gsqrt(:,:); G_ij(:,:,:,:) = lc%G_ij(:,:,:,:); GIJ(:,:,:,:) = lc%GIJ(:,:,:,:)
    lon(:,:) = lc%lon(:,:); lat(:,:) = lc%lat(:,:)
    VMapM(:,:) = lc%VMapM(:,:); VMapP(:,:) = lc%VMapP(:,:); VMapB(:) = lc%VMapB(:)
    end associate
    return
  end subroutine felib_cmp_csmesh_f_lc2d

  subroutine felib_cmp_csmesh_f_lc3d( n, Np, Ne, NeA, NfpTot, NB, Np2, Ne2, ids, ext, pos_en, normal_fn, sJ, J, Escale, &
      Fscale, Gsqrt, G_ij, GIJ, lon, lat, VMapM, VMapP, VMapB, GsqrtH, zlev, gam, GI3, EMap ) &
      bind(C, name="felib_cmp_csmesh_f_lc3d")
    integer(c_int), value :: n, Np, Ne, NeA, NfpTot, NB, Np2, Ne2
    integer(c_int), intent(out) :: ids(7)
    real(c_double), intent(out) :: ext(6), pos_en(Np,Ne,3), normal_fn(NfpTot,Ne,3), sJ(NfpTot,Ne), J(Np,Ne)
    real(c_double), intent(out) :: Escale(Np,Ne,3,3), Fscale(NfpTot,Ne), Gsqrt(Np,NeA)
    real(c_double), intent(out) :: G_ij(Np2,Ne2,2,2), GIJ(Np2,Ne2,2,2), lon(Np2,Ne2), lat(Np2,Ne2)
    integer(c_int), intent(out) :: VMapM(NfpTot,Ne), VMapP(NfpTot,Ne), VMapB(NB)
    real(c_double), intent(out) :: GsqrtH(Np2,Ne2), zlev(Np,Ne), gam(Np,NeA), GI3(Np,NeA,2)
    integer(c_int), intent(out) :: EMap(Ne)
    !-------------------------------------------------------
    associate( lc => mesh%lcmesh_list(n) )
    ids(:) = (/ lc%tileID, lc%panelID, lc%Ne, lc%NeA, lc%NeX, lc%NeZ, size(lc%VMapB) /)
    if ( Ne /= lc%Ne .or. NeA /= lc%NeA .or. NB /= size(lc%VMapB) .or. Ne2 /= lc%Ne2D ) return
    ext(:) = (/ lc%xmin, lc%xmax, lc%ymin, lc%ymax, lc%zmin, lc%zmax /)
    pos_en(:,:,:) = lc%pos_en(:,:,:); normal_fn(:,:,:) = lc%normal_fn(:,:,:)
    sJ(:,:) = lc%sJ(:,:); J(:,:) = lc%J(:,:); Escale(:,:,:,:) = lc%Escale(:,:,:,:); Fscale(:,:) = lc%Fscale(:,:)
    Gsqrt(:,:) = lc%Gsqrt(:,:); G_ij(:,:,:,:) = lc%G_ij(:,:,:,:); GIJ(:,:,:,:) = lc%GIJ(:,:,:,:)
    lon(:,:) = lc%lon2D(:,:); lat(:,:) = lc%lat2D(:,:)
    VMapM(:,:) = lc%VMapM(:,:); VMapP(:,:) = lc%VMapP(:,:); VMapB(:) = lc%VMapB(:)
    GsqrtH(:,:) = lc%GsqrtH(:,:); zlev(:,:) = lc%zlev(:,:); gam(:,:) = lc%gam(:,:); GI3(:,:,:) = lc%GI3(:,:,:)
    EMap(:) = lc%EMap3Dto2D(:)
    end associate
    return
  end subroutine felib_cmp_csmesh_f_lc3d

end module compare_mesh_cubedsphere_f

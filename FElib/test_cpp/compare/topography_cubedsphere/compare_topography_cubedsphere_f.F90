!-------------------------------------------------------------------------------
!> module compare_topography_cubedsphere_f
!!
!! @par Description
!!      bind(C) entry point to the Fortran version for
!!      compare_topography_cubedsphere.cpp (C++ main program): the metrics of the
!!      terrain-following coordinate on the cubed sphere.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_topography_cubedsphere_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_base2d, only: MeshBase2D
  use scale_mesh_cubedspheredom2d, only: MeshCubedSphereDom2D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_mesh_topography, only: MeshTopography
  use scale_meshutil_vcoord, only: MeshUtil_get_VCoord_TypeID
  use scale_meshfieldcomm_cubedspheredom2d, only: MeshFieldCommCubedSphereDom2D
  use scale_meshfieldcomm_cubedspheredom3d, only: MeshFieldCommCubedSphereDom3D
  implicit none
  private

contains

  !> topo(Np2D*Ne2D,LocalMeshNum); zlev(Np*Ne,LocalMeshNum), Gsqrt and GI3(Np*NeA,..)
  subroutine felib_cmp_topo_f( porder_h, porder_v, NeG, NeGZ, RPlanet, zTop, nlocal, len2D, lenI, lenA, &
      topo, zlev, Gsqrt, GI3, ok ) bind(C, name="felib_cmp_topo_f")
    integer(c_int), value :: porder_h, porder_v, NeG, NeGZ, nlocal, len2D, lenI, lenA
    real(c_double), value :: RPlanet, zTop
    real(c_double), intent(in) :: topo(len2D,nlocal)
    real(c_double), intent(out) :: zlev(lenI,nlocal), Gsqrt(lenA,nlocal), GI3(lenA,2,nlocal)
    integer(c_int), intent(out) :: ok

    type(HexahedralElement), target :: elem
    type(MeshCubedSphereDom3D), allocatable, target :: mesh
    class(MeshBase2D), pointer :: mesh2D
    type(MeshTopography) :: topography
    type(MeshFieldCommCubedSphereDom2D) :: comm2D
    type(MeshFieldCommCubedSphereDom3D) :: comm3D
    integer :: n, i, Ne2D
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return
    allocate( mesh )
    call elem%Init( porder_h, porder_v, .true. )
    call mesh%Init( NeG, NeG, NeGZ, RPlanet, 0.0_RP, zTop, elem, nlocal, shallow_approx=.true. )
    call mesh%Generate()
    call mesh%GetMesh2D( mesh2D )

    call topography%Init( "topo", mesh2D )
    do n=1, nlocal
      Ne2D = mesh2D%lcmesh_list(n)%Ne
      if ( elem%Nfp_v * Ne2D /= len2D ) return
      topography%topo%local(n)%val(:,1:Ne2D) = reshape( topo(:,n), (/ elem%Nfp_v, Ne2D /) )
      !$acc update device(topography%topo%local(n)%val)
    end do
    select type( mesh2D )
    type is ( MeshCubedSphereDom2D )
      call comm2D%Init( 1, 0, 0, mesh2D )
    class default
      return
    end select
    call comm3D%Init( 2, 1, 0, mesh )
    call topography%SetVCoordinate( mesh, MeshUtil_get_VCoord_TypeID( 'TERRAIN_FOLLOWING' ), zTop, comm3D, comm2D )

    do n=1, nlocal
      !$acc update host(mesh%lcmesh_list(n)%zlev, mesh%lcmesh_list(n)%Gsqrt, mesh%lcmesh_list(n)%GI3)
      zlev(:,n) = reshape( mesh%lcmesh_list(n)%zlev(:,1:mesh%lcmesh_list(n)%Ne), (/ lenI /) )
      Gsqrt(:,n) = reshape( mesh%lcmesh_list(n)%Gsqrt, (/ lenA /) )
      do i=1, 2
        GI3(:,i,n) = reshape( mesh%lcmesh_list(n)%GI3(:,:,i), (/ lenA /) )
      end do
    end do
    call comm3D%Final()
    call comm2D%Final()
    call topography%Final()
    call mesh%Final()
    call elem%Final()
    ok = 1
    return
  end subroutine felib_cmp_topo_f

end module compare_topography_cubedsphere_f

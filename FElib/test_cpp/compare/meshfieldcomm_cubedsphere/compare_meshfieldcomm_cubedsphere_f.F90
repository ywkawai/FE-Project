!-------------------------------------------------------------------------------
!> module compare_meshfieldcomm_cubedsphere_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for
!!      compare_meshfieldcomm_cubedsphere.cpp (C++ main program): the halo exchange of
!!      ns scalar, nv vector and nt tensor fields on the 2D and 3D cubed-sphere meshes.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_meshfieldcomm_cubedsphere_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_element_quadrilateral, only: QuadrilateralElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_mesh_cubedspheredom2d, only: MeshCubedSphereDom2D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_meshfield_base, only: MeshField2D, MeshField3D
  use scale_meshfieldcomm_base, only: MeshFieldContainer
  use scale_meshfieldcomm_cubedspheredom2d, only: MeshFieldCommCubedSphereDom2D
  use scale_meshfieldcomm_cubedspheredom3d, only: MeshFieldCommCubedSphereDom3D
  implicit none
  private

contains

  !> q(Np*NeA,LocalMeshNum,ns+2*nv+4*nt): the values, whose halo is set.
  !! u(Np*NeA,LocalMeshNum,2): the covariant components of the first vector (the halo only).
  subroutine felib_cmp_cscomm_f_2d( porder, NeG, RPlanet, nlocal, ns, nv, nt, halo, len, q, u, ok ) &
      bind(C, name="felib_cmp_cscomm_f_2d")
    integer(c_int), value :: porder, NeG, nlocal, ns, nv, nt, halo, len
    real(c_double), value :: RPlanet
    real(c_double), intent(inout) :: q(len,nlocal,ns+2*nv+4*nt), u(len,nlocal,2)
    integer(c_int), intent(out) :: ok

    type(QuadrilateralElement), target :: elem
    type(MeshCubedSphereDom2D), target :: mesh
    type(MeshField2D), allocatable, target :: f(:), uc(:)
    type(MeshFieldContainer), allocatable :: list(:)
    type(MeshFieldCommCubedSphereDom2D) :: comm
    integer :: n, v, nvar
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return
    call elem%Init( porder, .true. )
    call mesh%Init( NeG, NeG, RPlanet, elem, nlocal )
    call mesh%Generate()
    nvar = size(q,3)
    allocate( f(nvar), uc(2), list(nvar) )
    do v=1, 2
      call uc(v)%Init( "u", "1", mesh )
      do n=1, nlocal
        uc(v)%local(n)%val(:,:) = 0.0_RP ! the nodes of the halo elements that are not received
        !$acc update device(uc(v)%local(n)%val)
      end do
    end do
    do v=1, nvar
      call f(v)%Init( "q", "1", mesh )
      list(v)%field2d => f(v)
      do n=1, nlocal
        if ( size(f(v)%local(n)%val) /= len ) return
        f(v)%local(n)%val(:,:) = reshape( q(:,n,v), shape(f(v)%local(n)%val) )
        !$acc update device(f(v)%local(n)%val)
      end do
    end do

    call comm%Init( ns, nv, nt, mesh, halo )
    if ( nv > 0 ) call comm%SetCovariantVec( 1, uc(1), uc(2) )
    call comm%Put( list, 1 )
    call comm%Exchange()
    call comm%Get( list, 1 )

    do n=1, nlocal
      do v=1, nvar
        !$acc update host(f(v)%local(n)%val)
        q(:,n,v) = reshape( f(v)%local(n)%val, (/ len /) )
      end do
      do v=1, 2
        !$acc update host(uc(v)%local(n)%val)
        u(:,n,v) = reshape( uc(v)%local(n)%val, (/ len /) )
      end do
    end do
    call comm%Final()
    do v=1, nvar
      call f(v)%Final()
    end do
    do v=1, 2
      call uc(v)%Final()
    end do
    call mesh%Final()
    call elem%Final()
    ok = 1
    return
  end subroutine felib_cmp_cscomm_f_2d

  !> The same in 3D, with NeGZ layers in [0,1].
  subroutine felib_cmp_cscomm_f_3d( porder_h, porder_v, NeG, NeGZ, RPlanet, nlocal, ns, nv, nt, halo, len, q, u, ok ) &
      bind(C, name="felib_cmp_cscomm_f_3d")
    integer(c_int), value :: porder_h, porder_v, NeG, NeGZ, nlocal, ns, nv, nt, halo, len
    real(c_double), value :: RPlanet
    real(c_double), intent(inout) :: q(len,nlocal,ns+2*nv+4*nt), u(len,nlocal,2)
    integer(c_int), intent(out) :: ok

    type(HexahedralElement), target :: elem
    type(MeshCubedSphereDom3D), allocatable, target :: mesh
    type(MeshField3D), allocatable, target :: f(:), uc(:)
    type(MeshFieldContainer), allocatable :: list(:)
    type(MeshFieldCommCubedSphereDom3D) :: comm
    integer :: n, v, nvar
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return
    allocate( mesh )
    call elem%Init( porder_h, porder_v, .true. )
    call mesh%Init( NeG, NeG, NeGZ, RPlanet, 0.0_RP, 1.0_RP, elem, nlocal, shallow_approx=.true. )
    call mesh%Generate()
    nvar = size(q,3)
    allocate( f(nvar), uc(2), list(nvar) )
    do v=1, 2
      call uc(v)%Init( "u", "1", mesh )
      do n=1, nlocal
        uc(v)%local(n)%val(:,:) = 0.0_RP ! the nodes of the halo elements that are not received
        !$acc update device(uc(v)%local(n)%val)
      end do
    end do
    do v=1, nvar
      call f(v)%Init( "q", "1", mesh )
      list(v)%field3d => f(v)
      do n=1, nlocal
        if ( size(f(v)%local(n)%val) /= len ) return
        f(v)%local(n)%val(:,:) = reshape( q(:,n,v), shape(f(v)%local(n)%val) )
        !$acc update device(f(v)%local(n)%val)
      end do
    end do

    call comm%Init( ns, nv, nt, mesh, halo, 1 )
    if ( nv > 0 ) call comm%SetCovariantVec( 1, uc(1), uc(2) )
    call comm%Put( list, 1 )
    call comm%Exchange()
    call comm%Get( list, 1 )

    do n=1, nlocal
      do v=1, nvar
        !$acc update host(f(v)%local(n)%val)
        q(:,n,v) = reshape( f(v)%local(n)%val, (/ len /) )
      end do
      do v=1, 2
        !$acc update host(uc(v)%local(n)%val)
        u(:,n,v) = reshape( uc(v)%local(n)%val, (/ len /) )
      end do
    end do
    call comm%Final()
    do v=1, nvar
      call f(v)%Final()
    end do
    do v=1, 2
      call uc(v)%Final()
    end do
    call mesh%Final()
    call elem%Final()
    ok = 1
    return
  end subroutine felib_cmp_cscomm_f_3d

end module compare_meshfieldcomm_cubedsphere_f

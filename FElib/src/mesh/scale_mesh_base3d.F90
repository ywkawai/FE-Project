!-------------------------------------------------------------------------------
!> module FElib / Mesh / Base 3D
!!
!! @par Description
!!      Base module to manage 3D meshes for element-based methods
!!
!! @author Yuta Kawai, Team SCALE
!<
#include "scaleFElib.h"
module scale_mesh_base3d

  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision

  use scale_localmesh_3d, only: &
    LocalMesh3D, LocalMesh3D_Init, LocalMesh3D_Final
  use scale_localmesh_2d, only: &
    LocalMesh2D
  use scale_mesh_base, only: &
    MeshBase, MeshBase_Init, MeshBase_Final
  use scale_mesh_base2d, only: &
    MeshBase2D
  use scale_element_base, only: ElementBase3D

  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  ! 
  !> Derived type to manage a computational mesh (base type for 3D domain)
  type, abstract, public, extends(MeshBase) :: MeshBase3D
    type(LocalMesh3D), allocatable :: lcmesh_list(:)
    type(ElementBase3D), pointer :: refElem3D
  contains
    procedure(MeshBase3D_generate), deferred :: Generate 
    procedure(MeshBase3D_getMesh2D), deferred  :: GetMesh2D
    procedure(MeshBase3D_set_geometric_with_vcoord), deferred :: Set_geometric_with_vcoord
    procedure :: GetLocalMesh => MeshBase3D_get_localmesh
  end type MeshBase3D

  interface 
    subroutine MeshBase3D_generate(this)
      import MeshBase3D
      class(MeshBase3D), intent(inout), target :: this
    end subroutine MeshBase3D_generate

    subroutine MeshBase3D_getMesh2D(this, ptr_mesh2D)
      import MeshBase3D
      import MeshBase2D
      class(MeshBase3D), intent(in), target :: this
      class(MeshBase2D), pointer, intent(out) :: ptr_mesh2D
    end subroutine MeshBase3D_getMesh2D

    subroutine MeshBase3D_set_geometric_with_vcoord(this, lcdomID, GsqrtV_lc, zlev_lc, G13_lc, G23_lc)
      import RP
      import MeshBase3D
      class(MeshBase3D), intent(inout), target :: this
      integer, intent(in) :: lcdomID
      real(RP), intent(in) :: GsqrtV_lc(this%refElem3D%Np,this%lcmesh_list(lcdomID)%NeA)
      real(RP), intent(in) :: zlev_lc(this%refElem3D%Np,this%lcmesh_list(lcdomID)%NeA)
      real(RP), intent(in) :: G13_lc(this%refElem3D%Np,this%lcmesh_list(lcdomID)%NeA)
      real(RP), intent(in) :: G23_lc(this%refElem3D%Np,this%lcmesh_list(lcdomID)%NeA)
    end subroutine MeshBase3D_set_geometric_with_vcoord
  end interface

  public :: MeshBase3D_Init, MeshBase3D_Final
  public :: MeshBase3D_setGeometricInfo

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public :: MESHBASE3D_DIMTYPE_NUM    = 8
  integer, public :: MESHBASE3D_DIMTYPEID_X    = 1
  integer, public :: MESHBASE3D_DIMTYPEID_Y    = 2
  integer, public :: MESHBASE3D_DIMTYPEID_Z    = 3
  integer, public :: MESHBASE3D_DIMTYPEID_ZT   = 4
  integer, public :: MESHBASE3D_DIMTYPEID_XY   = 5
  integer, public :: MESHBASE3D_DIMTYPEID_XYT  = 6
  integer, public :: MESHBASE3D_DIMTYPEID_XYZ  = 7
  integer, public :: MESHBASE3D_DIMTYPEID_XYZT = 8
  
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !

contains
!OCL SERIAL
  subroutine MeshBase3D_Init(this,        &
    refElem, NLocalMeshPerPrc, NsideTile, &
    nproc, myrank )
    
    implicit none

    class(MeshBase3D), intent(inout) :: this
    class(ElementBase3D), intent(in), target :: refElem
    integer, intent(in) :: NLocalMeshPerPrc
    integer, intent(in) :: NsideTile
    integer, intent(in), optional :: nproc
    integer, intent(in), optional :: myrank

    integer :: n
    !-----------------------------------------------------------------------------
    
    this%refElem3D => refElem
    call MeshBase_Init( this,            &
      MESHBASE3D_DIMTYPE_NUM, refElem,   &
      NLocalMeshPerPrc, NsideTile, nproc )

    allocate( this%lcmesh_list(this%LOCAL_MESH_NUM) )
    do n=1, this%LOCAL_MESH_NUM
      call LocalMesh3D_Init( this%lcmesh_list(n), n, refElem, myrank )
    end do

    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_X, "x", "m", "X-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_Y, "y", "m", "Y-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_Z, "z", "m", "Z-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_ZT, "z", "m", "Z-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_XY, "xy", "m", "XY-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_XYT, "xyt", "m", "XY-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_XYZ, "xyz", "m", "XYZ-coordinate" )
    call this%SetDimInfo( MESHBASE3D_DIMTYPEID_XYZT, "xyzt", "m", "XYZ-coordinate" )

    return
  end subroutine MeshBase3D_Init

!OCL SERIAL
  subroutine MeshBase3D_Final( this )
    implicit none
    class(MeshBase3D), intent(inout) :: this

    integer :: n
    !-----------------------------------------------------------------------------
    
    if ( allocated ( this%lcmesh_list ) ) then 
      do n=1, this%LOCAL_MESH_NUM
        call LocalMesh3D_Final( this%lcmesh_list(n), this%isGenerated )
      end do
  
      deallocate( this%lcmesh_list )
    end if
    
    call MeshBase_Final(this)

    return
  end subroutine MeshBase3D_Final
  
!OCL SERIAL
  subroutine MeshBase3D_get_localmesh( this, id, ptr_lcmesh )
    use scale_localmesh_base, only: LocalMeshBase
    implicit none

    class(MeshBase3D), target, intent(in) :: this
    integer, intent(in) :: id
    class(LocalMeshBase), pointer, intent(out) :: ptr_lcmesh
    !-------------------------------------------------------------

    ptr_lcmesh => this%lcmesh_list(id)
    return
  end subroutine MeshBase3D_get_localmesh

!OCL SERIAL
  subroutine MeshBase3D_setGeometricInfo( lcmesh, coord_conv, calc_normal )
    use scale_mesh_base, only: MeshBase_setGeometricInfo
    implicit none
    
    type(LocalMesh3D), intent(inout) :: lcmesh
    interface
      subroutine coord_conv( x, y, z, xX, xY, xZ, yX, yY, yZ, zX, zY, zZ, &
        vx, vy, vz, elem )
        import ElementBase3D
        import RP
        type(ElementBase3D), intent(in) :: elem
        real(RP), intent(out) :: x(elem%Np), y(elem%Np), z(elem%Np)
        real(RP), intent(out) :: xX(elem%Np), xY(elem%Np), xZ(elem%Np)
        real(RP), intent(out) :: yX(elem%Np), yY(elem%Np), yZ(elem%Np)
        real(RP), intent(out) :: zX(elem%Np), zY(elem%Np), zZ(elem%Np)
        real(RP), intent(in) :: vx(elem%Nv), vy(elem%Nv), vz(elem%Nv)        
      end subroutine coord_conv
      subroutine calc_normal( normal_fn, &
        Escale_f, fid_h, fid_v, elem )
        import ElementBase3D
        import RP
        type(ElementBase3D), intent(in) :: elem
        real(RP), intent(out) :: normal_fn(elem%NfpTot,3)
        integer, intent(in) :: fid_h(elem%Nfp_h,elem%Nfaces_h)
        integer, intent(in) :: fid_v(elem%Nfp_v,elem%Nfaces_v)        
        real(RP), intent(in) :: Escale_f(elem%NfpTot,3,3)
      end subroutine calc_normal
    end interface

    class(ElementBase3D), pointer :: refElem
    integer :: ke, ke2D
    integer :: f
    integer :: i, j
    integer :: d
    integer :: fmask(lcmesh%refElem%NfpTot)
    integer :: fid_h(lcmesh%refElem3D%Nfp_h,lcmesh%refElem3D%Nfaces_h)
    integer :: fid_v(lcmesh%refElem3D%Nfp_v,lcmesh%refElem3D%Nfaces_v)
    real(RP) :: Escale_f(lcmesh%refElem%NfpTot,3,3)

    integer :: node_ids(lcmesh%refElem%Nv)
    real(RP) :: vx(lcmesh%refElem%Nv), vy(lcmesh%refElem%Nv), vz(lcmesh%refElem%Nv)    
    real(RP) :: xX(lcmesh%refElem%Np), xY(lcmesh%refElem%Np), xZ(lcmesh%refElem%Np)
    real(RP) :: yX(lcmesh%refElem%Np), yY(lcmesh%refElem%Np), yZ(lcmesh%refElem%Np)
    real(RP) :: zX(lcmesh%refElem%Np), zY(lcmesh%refElem%Np), zZ(lcmesh%refElem%Np)
    !-----------------------------------------------------------------------------

    refElem => lcmesh%refElem3D

    call MeshBase_setGeometricInfo( lcmesh, 3 )

    allocate( lcmesh%zS(refElem%Np,lcmesh%Ne) )
    allocate( lcmesh%Sz(refElem%Np,lcmesh%Ne) )
    allocate( lcmesh%zlev(refElem%Np,lcmesh%Ne) )
    allocate( lcmesh%gam(refElem%Np,lcmesh%NeA) )
    allocate( lcmesh%GsqrtH(refElem%Nfp_v,lcmesh%Ne2D) )
    allocate( lcmesh%G_ij(refElem%Nfp_v,lcmesh%Ne2D,2,2) )
    allocate( lcmesh%GIJ (refElem%Nfp_v,lcmesh%Ne2D,2,2) )
    allocate( lcmesh%GI3 (refElem%Np,lcmesh%NeA,2) )
    allocate( lcmesh%lon2D(refElem%Nfp_v,lcmesh%Ne2D) )
    allocate( lcmesh%lat2D(refElem%Nfp_v,lcmesh%Ne2D) )
    !$acc enter data create( lcmesh%zS, lcmesh%Sz, lcmesh%zlev, lcmesh%gam, &
    !$acc   lcmesh%GsqrtH, lcmesh%G_ij, lcmesh%GIJ, lcmesh%GI3,             &
    !$acc   lcmesh%lon2D, lcmesh%lat2D )

    do f=1, refElem%Nfaces_h
    do i=1, refElem%Nfp_h
      fid_h(i,f) = i + (f-1)*refElem%Nfp_h
      fmask(fid_h(i,f)) = refElem%Fmask_h(i,f)
    end do
    end do
    do f=1, refElem%Nfaces_v
    do i=1, refElem%Nfp_v
      fid_v(i,f) = i + refElem%Nfaces_h*refElem%Nfp_h + (f-1)*refElem%Nfp_v
      fmask(fid_v(i,f)) = refElem%Fmask_v(i,f)
    end do
    end do

    !$omp parallel private( ke, node_ids, vx, vy, vz,    &
    !$omp xX, xY, xZ, yX, yY, yZ, zX, zY, zZ,            &
    !$omp i, j, Escale_f, d                              )

    !$omp do
    do ke=1, lcmesh%Ne
      node_ids(:) = lcmesh%EToV(ke,:)
      vx(:) = lcmesh%pos_ev(node_ids(:),1)
      vy(:) = lcmesh%pos_ev(node_ids(:),2)
      vz(:) = lcmesh%pos_ev(node_ids(:),3)
      call coord_conv( &
        lcmesh%pos_en(:,ke,1), lcmesh%pos_en(:,ke,2), lcmesh%pos_en(:,ke,3), & ! (out)
        xX, xY, xZ, yX, yY, yZ, zX, zY, zZ,                                  & ! (out)
        vx, vy, vz, refElem )                                                  ! (in)

      lcmesh%J(:,ke) =   xX(:)*(yY(:)*zZ(:) - zY(:)*yZ) & 
                       - yX(:)*(xY(:)*zZ(:) - zY(:)*xZ) &
                       + zX(:)*(xY(:)*yZ(:) - yY(:)*xZ)

      lcmesh%Escale(:,ke,1,1) =   (yY(:)*zZ(:) - zY(:)*yZ(:))/lcmesh%J(:,ke)
      lcmesh%Escale(:,ke,1,2) = - (xY(:)*zZ(:) - zY(:)*xZ(:))/lcmesh%J(:,ke)
      lcmesh%Escale(:,ke,1,3) =   (xY(:)*yZ(:) - yY(:)*xZ(:))/lcmesh%J(:,ke)
      
      lcmesh%Escale(:,ke,2,1) = - (yX(:)*zZ(:) - zX(:)*YZ(:))/lcmesh%J(:,ke)
      lcmesh%Escale(:,ke,2,2) =   (xX(:)*zZ(:) - zX(:)*xZ(:))/lcmesh%J(:,ke)
      lcmesh%Escale(:,ke,2,3) = - (xX(:)*yZ(:) - yX(:)*xZ(:))/lcmesh%J(:,ke)
      
      lcmesh%Escale(:,ke,3,1) =   (yX(:)*zY(:) - zX(:)*yY(:))/lcmesh%J(:,ke)
      lcmesh%Escale(:,ke,3,2) = - (xX(:)*zY(:) - zX(:)*xY(:))/lcmesh%J(:,ke)
      lcmesh%Escale(:,ke,3,3) =   (xX(:)*yY(:) - yX(:)*xY(:))/lcmesh%J(:,ke)
      
      !* Face

      !
      !mesh%fx(:,n) = mesh%x(fmask(:),n)
      !mesh%fy(:,n) = mesh%y(fmask(:),n)

      ! Calculate normal vectors
      do j=1, 3
      do i=1, 3
        Escale_f(:,i,j) = lcmesh%Escale(fmask(:),ke,i,j)
      end do
      end do
      call calc_normal( lcmesh%normal_fn(:,ke,:), & ! (out)
         Escale_f, fid_h, fid_v, refElem )          ! (in)

      lcmesh%sJ(:,ke) = sqrt( &
        lcmesh%normal_fn(:,ke,1)**2 + lcmesh%normal_fn(:,ke,2)**2 + lcmesh%normal_fn(:,ke,3)**2 )
      do d=1, 3
        lcmesh%normal_fn(:,ke,d) = lcmesh%normal_fn(:,ke,d)/lcmesh%sJ(:,ke)
      end do
      lcmesh%sJ(:,ke) = lcmesh%sJ(:,ke)*lcmesh%J(fmask(:),ke)

      lcmesh%Fscale(:,ke) = lcmesh%sJ(:,ke)/lcmesh%J(fmask(:),ke)
      lcmesh%zlev(:,ke) = lcmesh%pos_en(:,ke,3)
    end do
    !$omp end do
    !$acc update device(lcmesh%pos_en, lcmesh%normal_fn, lcmesh%sJ, lcmesh%J, lcmesh%Escale, lcmesh%Fscale, lcmesh%zlev)

    !$omp workshare
    lcmesh%Gsqrt (:,:)   = 1.0_RP
    lcmesh%GsqrtH(:,:)   = 1.0_RP
    lcmesh%GIJ   (:,:,1,1) = 1.0_RP
    lcmesh%GIJ   (:,:,2,1) = 0.0_RP
    lcmesh%GIJ   (:,:,1,2) = 0.0_RP
    lcmesh%GIJ   (:,:,2,2) = 1.0_RP
    lcmesh%G_ij  (:,:,1,1) = 1.0_RP
    lcmesh%G_ij  (:,:,2,1) = 0.0_RP
    lcmesh%G_ij  (:,:,1,2) = 0.0_RP
    lcmesh%G_ij  (:,:,2,2) = 1.0_RP
    lcmesh%GI3   (:,:,1)   = 0.0_RP
    lcmesh%GI3   (:,:,2)   = 0.0_RP
    lcmesh%gam   (:,:)     = 1.0_RP
    ! The cubed-sphere mesh sets lon2D and lat2D after this
    lcmesh%lon2D (:,:)     = 0.0_RP
    lcmesh%lat2D (:,:)     = 0.0_RP
    !$omp end workshare
    !$acc update device(lcmesh%Gsqrt, lcmesh%GsqrtH, lcmesh%GIJ, lcmesh%G_ij, lcmesh%GI3, lcmesh%gam, lcmesh%lon2D, lcmesh%lat2D)
    
    !$omp end parallel

    return
  end subroutine MeshBase3D_setGeometricInfo
  
end module scale_mesh_base3d
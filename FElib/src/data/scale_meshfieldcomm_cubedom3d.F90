!-------------------------------------------------------------------------------
!> module FElib / Data / Communication 3D cubic domain
!!
!! @par Description
!!      A module to manage data communication with 3D cubic domain for element-based methods
!!
!! @author Yuta Kawai, Team SCALE
!<
#include "scaleFElib.h"
module scale_meshfieldcomm_cubedom3d

  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io

  use scale_element_base, only: ElementBase, ElementBase3D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_meshfield_base, only: MeshField3D
  use scale_meshfieldcomm_base, only: &
    MeshFieldCommBase,                               &
    MeshFieldCommBase_Init, MeshFieldCommBase_Final, &
    MeshFieldContainer
  use scale_localmesh_3d, only: Localmesh3d
  use scale_prof
  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  ! 

  !> Base derived type to manage data communication with 3D cubic domain
  type, public, extends(MeshFieldCommBase) :: MeshFieldCommCubeDom3D
    class(MeshCubeDom3D), pointer :: mesh3d  !< Pointer to an object representing 3D cubic computational mesh

    integer :: haloSize_h1D !< Halo size for 1D horizontal direction
    integer :: haloSize_v   !< Halo size for vertical direction
  contains
    procedure, public :: Init => MeshFieldCommCubeDom3D_Init
    procedure, public :: Put => MeshFieldCommCubeDom3D_put
    procedure, public :: Get => MeshFieldCommCubeDom3D_get
    procedure, public :: Exchange => MeshFieldCommCubeDom3D_exchange  
    procedure, public :: Final => MeshFieldCommCubeDom3D_Final
  end type MeshFieldCommCubeDom3D

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer, parameter :: COMM_FACE_NUM = 6  !< Number of faces with data communication

contains
!> Initialize an object to manage data communication with 3D cubic domain
  subroutine MeshFieldCommCubeDom3D_Init( this,        &
    sfield_num, hvfield_num, htensorfield_num, mesh3d, &
    haloSize_h1D, haloSize_v )

    use scale_meshutil_3d, only: MeshUtil3D_genPatchBoundaryMap_wide
    implicit none
    
    class(MeshFieldCommCubeDom3D), intent(inout) :: this
    integer, intent(in) :: sfield_num                    !< Number of scalar fields
    integer, intent(in) :: hvfield_num                   !< Number of horizontal vector fields
    integer, intent(in) :: htensorfield_num              !< Number of horizontal vector fields
    class(MeshCubeDom3D), intent(in), target :: mesh3d   !< Object to manage a 3D cubic computational mesh
    integer, intent(in), optional :: haloSize_h1D        !< Halo size for 1D horizontal direction (if not given, halo size of mesh3d is used)
    integer, intent(in), optional :: haloSize_v          !< Halo size for vertical direction (if not given, halo size of mesh3d is used)
    
    type(LocalMesh3D), pointer :: lcmesh
    type(ElementBase3D), pointer :: elem
    integer :: n
    integer :: Nnode_LCMeshFace(COMM_FACE_NUM,mesh3d%LOCAL_MESH_NUM)
    integer :: bufsize_per_field
    logical :: use_vmap_wide_flag
    !-----------------------------------------------------------------------------
    
    this%mesh3d => mesh3d
    lcmesh => mesh3d%lcmesh_list(1)
    elem => lcmesh%refElem3D

    !-
    if ( present(haloSize_h1D) ) then
      this%haloSize_h1D = haloSize_h1D
    else
      this%haloSize_h1D = 1
    end if
    if ( present(haloSize_v) ) then
      this%haloSize_v = haloSize_v
    else
      this%haloSize_v = 1
    end if

    if ( this%haloSize_h1D > 1 .or. this%haloSize_v > 1 ) then
      use_vmap_wide_flag = .true.
    else
      use_vmap_wide_flag = .false.
    end if

    !-
    bufsize_per_field =  2 * (lcmesh%NeX + lcmesh%NeY) * lcmesh%NeZ*elem%Nfp_h*this%haloSize_h1D &
                      +  2 * lcmesh%NeX*lcmesh%NeY * elem%Nfp_v*this%haloSize_v
    

    do n=1, this%mesh3d%LOCAL_MESH_NUM
      lcmesh => this%mesh3d%lcmesh_list(n)
      Nnode_LCMeshFace(:,n) = &
          (/ lcmesh%NeX, lcmesh%NeY, lcmesh%NeX, lcmesh%NeY, 0, 0 /) * lcmesh%NeZ * lcmesh%refElem3D%Nfp_h*this%haloSize_h1D &
        + (/ 0, 0, 0, 0, 1, 1 /) * lcmesh%NeX*lcmesh%NeY * lcmesh%refElem3D%Nfp_v*this%haloSize_v
    end do

    call MeshFieldCommBase_Init( this, &
      sfield_num, hvfield_num, htensorfield_num,          &
      bufsize_per_field, COMM_FACE_NUM, Nnode_LCMeshFace, &
      mesh3d, use_vmap_wide_flag )  
  
    !-
    if ( use_vmap_wide_flag ) then
      lcmesh => this%mesh3d%lcmesh_list(1)      
      call MeshUtil3D_genPatchBoundaryMap_wide( this%VMapB2, &
        lcmesh%VMapB, this%haloSize_h1D, this%haloSize_v,    &
        lcmesh%NeX, lcmesh%NeY, lcmesh%NeZ,                  &
        elem%Nfp_h, elem%Nfp_v, elem%Nnode_h1D, elem%Nnode_v )
      !$acc update device(this%VMapB2)
    end if

    do n=1, this%mesh3d%LOCAL_MESH_NUM
      lcmesh => this%mesh3d%lcmesh_list(n)
      if ( this%use_vmap_wide_flag ) then
        this%VMapB_size(n) = size(this%VMapB2)        
      else
        this%VMapB_size(n) = size(lcmesh%VMapB)
      end if
    end do
    !$acc update device(this%VMapB_size)

    return
  end subroutine MeshFieldCommCubeDom3D_Init

!> Finalize an object to manage data communication with 3D cubic domain
  subroutine MeshFieldCommCubeDom3D_Final( this )
    implicit none    
    class(MeshFieldCommCubeDom3D), intent(inout) :: this
    !-----------------------------------------------------------------------------        
    call MeshFieldCommBase_Final( this )
    return
  end subroutine MeshFieldCommCubeDom3D_Final

!> Put field data into the sending buffers
!!
!! Halo data are gathered directly into the sending buffer of each LocalMeshCommData object.
!! Put, Exchange, and Get must be called in this order.
  subroutine MeshFieldCommCubeDom3D_put(this, field_list, varid_s)
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_put_facebuf
    implicit none
    class(MeshFieldCommCubeDom3D), intent(inout) :: this
    type(MeshFieldContainer), intent(in) :: field_list(:)  !< Array of objects with 3D mesh field
    integer, intent(in) :: varid_s                         !< Start index with variables when field_list(1) is written to buffers for data communication
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_put_facebuf( this, field_list, 3, varid_s, this%mesh3d%lcmesh_list )
    return
  end subroutine MeshFieldCommCubeDom3D_put

!> Get field data from the receiving buffers
!!
!! The completion of the data communication started in Exchange is waited here, and
!! halo data are copied directly from the receiving buffer of each LocalMeshCommData object into the fields.
  subroutine MeshFieldCommCubeDom3D_get(this, field_list, varid_s)
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_get_facebuf
    implicit none
    class(MeshFieldCommCubeDom3D), intent(inout) :: this
    type(MeshFieldContainer), intent(inout) :: field_list(:)  !< Array of objects with 3D mesh field
    integer, intent(in) :: varid_s                            !< Start index with variables when field_list(1) is written to buffers for data communication
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_get_facebuf( this, field_list, 3, varid_s, this%mesh3d%lcmesh_list )
    return
  end subroutine MeshFieldCommCubeDom3D_get

!> Exchange field data between neighboring MPI processes
!!
!! The data communication is only started here. Its completion is waited in Get, which must be called after Exchange.
!!
!! @param do_wait Not used (kept for the common interface). The completion of the data communication is always waited in Get.
!OCL SERIAL
  subroutine MeshFieldCommCubeDom3D_exchange( this, do_wait )
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_exchange_start
    implicit none
    class(MeshFieldCommCubeDom3D), intent(inout), target :: this
    logical, intent(in), optional :: do_wait
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_exchange_start( this )
    return
  end subroutine MeshFieldCommCubeDom3D_exchange

end module scale_meshfieldcomm_cubedom3d
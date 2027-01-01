!-------------------------------------------------------------------------------
!> module FElib / Data / Communication 2D rectangle domain
!!
!! @par Description
!!      A module to manage data communication with 2D rectangle domain for element-based methods
!!
!! @author Yuta Kawai, Team SCALE
!<
#include "scaleFElib.h"
module scale_meshfieldcomm_rectdom2d

  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof

  use scale_element_base, only: &
    ElementBase, ElementBase2D
  use scale_mesh_rectdom2d, only: MeshRectDom2D
  use scale_meshfield_base, only: MeshField2D
  use scale_meshfieldcomm_base, only: &
    MeshFieldCommBase,                               &
    MeshFieldCommBase_Init, MeshFieldCommBase_Final, &
    MeshFieldContainer
  use scale_localmesh_2d, only: Localmesh2d
   
  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  ! 

  !> Base derived type to manage data communication with 2D rectangle domain
  type, public, extends(MeshFieldCommBase) :: MeshFieldCommRectDom2D
    class(MeshRectDom2D), pointer :: mesh2d  !< Pointer to an object representing 2D rectangular computational mesh

    integer :: haloSize_1D  !< Halo size in 1D direction
  contains
    procedure, public :: Init => MeshFieldCommRectDom2D_Init
    procedure, public :: Put => MeshFieldCommRectDom2D_put
    procedure, public :: Get => MeshFieldCommRectDom2D_get
    procedure, public :: Exchange => MeshFieldCommRectDom2D_exchange  
    procedure, public :: Final => MeshFieldCommRectDom2D_Final
  end type MeshFieldCommRectDom2D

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
  integer, parameter :: COMM_FACE_NUM = 4  !< Number of faces with data communication


contains
!> Initialize an object to manage data communication with 2D rectangle domain
  subroutine MeshFieldCommRectDom2D_Init( this,        &
    sfield_num, hvfield_num, htensorfield_num, mesh2d, &
    haloSize_1D )

    use scale_meshutil_2d, only: MeshUtil2D_genPatchBoundaryMap_wide
    implicit none
    
    class(MeshFieldCommRectDom2D), intent(inout) :: this
    integer, intent(in) :: sfield_num                    !< Number of scalar fields
    integer, intent(in) :: hvfield_num                   !< Number of horizontal vector fields
    integer, intent(in) :: htensorfield_num              !< Number of horizontal vector fields
    class(MeshRectDom2D), intent(in), target :: mesh2d   !< Object to manage a 2D rectangular computational mesh
    integer, intent(in), optional :: haloSize_1D         !< Halo size in 1D direction (default: 1)
    
    type(LocalMesh2D), pointer :: lcmesh
    type(ElementBase2D), pointer :: elem
    integer :: n
    integer :: Nnode_LCMeshFace(COMM_FACE_NUM,mesh2d%LOCAL_MESH_NUM)
    integer :: bufsize_per_field
    logical :: use_vmap_wide_flag
    !-----------------------------------------------------------------------------
    
    this%mesh2d => mesh2d
    lcmesh => mesh2d%lcmesh_list(1)
    elem => lcmesh%refElem2D

    !-
    if ( present(haloSize_1D) ) then
      this%haloSize_1D = haloSize_1D
    else
      this%haloSize_1D = 1
    end if

    if ( this%haloSize_1D > 1 ) then
      use_vmap_wide_flag = .true.
    else
      use_vmap_wide_flag = .false.
    end if

    !-
    bufsize_per_field = 2 * (lcmesh%NeX + lcmesh%NeY) * elem%Nfp*this%haloSize_1D

    do n=1, this%mesh2d%LOCAL_MESH_NUM
      lcmesh => this%mesh2d%lcmesh_list(n)
      Nnode_LCMeshFace(:,n) = (/ lcmesh%NeX, lcmesh%NeY, lcmesh%NeX, lcmesh%NeY /) * lcmesh%refElem2D%Nfp*this%haloSize_1D
    end do

    call MeshFieldCommBase_Init( this, &
      sfield_num, hvfield_num, htensorfield_num,          &
      bufsize_per_field, COMM_FACE_NUM, Nnode_LCMeshFace, &
      mesh2d, use_vmap_wide_flag )  
  
    !-
    if ( use_vmap_wide_flag ) then
      lcmesh => this%mesh2d%lcmesh_list(1)      
      call MeshUtil2D_genPatchBoundaryMap_wide( this%VMapB2, &
        lcmesh%VMapB, this%haloSize_1D,                      &
        lcmesh%NeX, lcmesh%NeY,                              &
        elem%Nfp )
      !$acc update device(this%VMapB2)
    end if

    do n=1, this%mesh2d%LOCAL_MESH_NUM
      lcmesh => this%mesh2d%lcmesh_list(n)
      if ( use_vmap_wide_flag ) then
        this%VMapB_size(n) = size(this%VMapB2)        
      else
        this%VMapB_size(n) = size(lcmesh%VMapB)
      end if
    end do
    !$acc update device(this%VMapB_size)

    return
  end subroutine MeshFieldCommRectDom2D_Init

!> Finalize an object to manage data communication with 2D rectangle domain
  subroutine MeshFieldCommRectDom2D_Final( this )
    implicit none
    class(MeshFieldCommRectDom2D), intent(inout) :: this
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_Final( this )
    return
  end subroutine MeshFieldCommRectDom2D_Final

!> Put field data into the sending buffers
!!
!! Halo data are gathered directly into the sending buffer of each LocalMeshCommData object.
!! Put, Exchange, and Get must be called in this order.
  subroutine MeshFieldCommRectDom2D_put(this, field_list, varid_s)
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_put_facebuf
    implicit none
    class(MeshFieldCommRectDom2D), intent(inout) :: this
    type(MeshFieldContainer), intent(in) :: field_list(:)  !< Array of objects with 2D mesh field
    integer, intent(in) :: varid_s                         !< Start index with variables when field_list(1) is written to buffers for data communication
    !-----------------------------------------------------------------------------
    call PROF_rapstart( 'comm_put', 1)
    call MeshFieldCommBase_put_facebuf( this, field_list, 2, varid_s, this%mesh2d%lcmesh_list )
    call PROF_rapend( 'comm_put', 1)
    return
  end subroutine MeshFieldCommRectDom2D_put

!> Get field data from the receiving buffers
!!
!! The completion of the data communication started in Exchange is waited here, and
!! halo data are copied directly from the receiving buffer of each LocalMeshCommData object into the fields.
  subroutine MeshFieldCommRectDom2D_get(this, field_list, varid_s)
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_get_facebuf
    implicit none
    class(MeshFieldCommRectDom2D), intent(inout) :: this
    type(MeshFieldContainer), intent(inout) :: field_list(:)  !< Array of objects with 2D mesh field
    integer, intent(in) :: varid_s                            !< Start index with variables when field_list(1) is written to buffers for data communication
    !-----------------------------------------------------------------------------
    call PROF_rapstart( 'comm_get', 1)
    call MeshFieldCommBase_get_facebuf( this, field_list, 2, varid_s, this%mesh2d%lcmesh_list )
    call PROF_rapend( 'comm_get', 1)
    return
  end subroutine MeshFieldCommRectDom2D_get

!> Exchange field data between neighboring MPI processes
!!
!! The data communication is only started here. Its completion is waited in Get, which must be called after Exchange.
!!
!! @param do_wait Not used (kept for the common interface). The completion of the data communication is always waited in Get.
!OCL SERIAL
  subroutine MeshFieldCommRectDom2D_exchange( this, do_wait )
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_exchange_start
    implicit none
    class(MeshFieldCommRectDom2D), intent(inout), target :: this
    logical, intent(in), optional :: do_wait
    !-----------------------------------------------------------------------------
    call PROF_rapstart( 'comm_exchange', 1)
    call MeshFieldCommBase_exchange_start( this )
    call PROF_rapend( 'comm_exchange', 1)
    return
  end subroutine MeshFieldCommRectDom2D_exchange

end module scale_meshfieldcomm_rectdom2d
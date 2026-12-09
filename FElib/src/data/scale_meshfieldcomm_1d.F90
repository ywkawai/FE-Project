!-------------------------------------------------------------------------------
!> module FElib / Data / Communication 1D
!!
!! @par Description
!!      A module to manage 1D data communication for element-based methods
!!
!! @author Yuta Kawai, Team SCALE
!<
#include "scaleFElib.h"
module scale_meshfieldcomm_1d

  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io

  use scale_element_base, only: ElementBase, ElementBase1d
  use scale_mesh_base1d, only: MeshBase1D
  use scale_meshfield_base, only: MeshField1D
  use scale_meshfieldcomm_base, only: &
    MeshFieldCommBase,                               &
    MeshFieldCommBase_Init, MeshFieldCommBase_Final, &
    MeshFieldContainer
  use scale_localmesh_1d, only: LocalMesh1D
   
  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  ! 

  !> Base derived type to manage data communication with 1D domain
  type, public, extends(MeshFieldCommBase) :: MeshFieldComm1D
    class(MeshBase1D), pointer :: mesh1d  !< Pointer to an object representing 1D computational mesh

    integer :: haloSize_1D  !< Halo size in 1D direction
  contains
    procedure, public :: Init => MeshFieldComm1D_Init
    procedure, public :: Put => MeshFieldComm1D_put
    procedure, public :: Get => MeshFieldComm1D_get
    procedure, public :: Exchange => MeshFieldComm1D_exchange  
    procedure, public :: Final => MeshFieldComm1D_Final
  end type MeshFieldComm1D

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
  integer, parameter :: COMM_FACE_NUM = 2  !< Number of faces with data communication

contains
!> Initialize an object to manage data communication with 1D domain
  subroutine MeshFieldComm1D_Init( this, &
    sfield_num, hvfield_num, mesh1d,     &
    haloSize_1D )

    use scale_meshutil_1d, only: MeshUtil1D_genPatchBoundaryMap_wide
    implicit none
    
    class(MeshFieldComm1D), intent(inout) :: this
    integer, intent(in) :: sfield_num                    !< Number of scalar fields
    integer, intent(in) :: hvfield_num                   !< Number of vector fields
    class(MeshBase1D), intent(in), target :: mesh1d      !< Object to manage a 1D computational mesh
    integer, intent(in), optional :: haloSize_1D         !< Halo size in 1D direction (default: 1)

    type(LocalMesh1D), pointer :: lcmesh
    type(ElementBase1D), pointer :: elem
    integer :: n
    integer :: Nnode_LCMeshFace(COMM_FACE_NUM,mesh1d%LOCAL_MESH_NUM)
    integer :: bufsize_per_field
    logical :: use_vmap_wide_flag
    !-----------------------------------------------------------------------------
    
    this%mesh1d => mesh1d 
    lcmesh => mesh1d%lcmesh_list(1)
    elem => lcmesh%refElem1D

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
    bufsize_per_field =  mesh1d%refElem1D%Nfp * 2 * this%haloSize_1D

    do n=1, this%mesh1d%LOCAL_MESH_NUM
      Nnode_LCMeshFace(:,n) = (/ 1, 1 /) * this%haloSize_1D
    end do
    
    call MeshFieldCommBase_Init( this, &
      sfield_num, hvfield_num, 0,                         &
      bufsize_per_field, COMM_FACE_NUM, Nnode_LCMeshFace, &
      mesh1d, use_vmap_wide_flag                          )  
  
    if ( use_vmap_wide_flag ) then
      lcmesh => this%mesh1d%lcmesh_list(1)      
      call MeshUtil1D_genPatchBoundaryMap_wide( this%VMapB2, &
        lcmesh%VMapB, this%haloSize_1D,                      &
        lcmesh%Ne,                                           &
        elem%Np )
      !$acc update device(this%VMapB2)
    end if

    do n=1, this%mesh1d%LOCAL_MESH_NUM
      lcmesh => this%mesh1d%lcmesh_list(n)
      if ( this%use_vmap_wide_flag ) then
        this%VMapB_size(n) = size(this%VMapB2)        
      else
        this%VMapB_size(n) = size(lcmesh%VMapB)
      end if
    end do
    !$acc update device(this%VMapB_size)

    return
  end subroutine MeshFieldComm1D_Init

!> Finalize an object to manage data communication with 1D domain  
  subroutine MeshFieldComm1D_Final( this )
    implicit none
    class(MeshFieldComm1D), intent(inout) :: this
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_Final( this )
    return
  end subroutine MeshFieldComm1D_Final

!> Put field data into the sending buffers
!!
!! Halo data are gathered directly into the sending buffer of each LocalMeshCommData object.
!! Put, Exchange, and Get must be called in this order.
  subroutine MeshFieldComm1D_put(this, field_list, varid_s)
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_put_facebuf
    implicit none
    class(MeshFieldComm1D), intent(inout) :: this
    type(MeshFieldContainer), intent(in) :: field_list(:)  !< Array of objects with 1D mesh field
    integer, intent(in) :: varid_s                         !< Start index with variables when field_list(1) is written to buffers for data communication
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_put_facebuf( this, field_list, 1, varid_s, this%mesh1d%lcmesh_list )
    return
  end subroutine MeshFieldComm1D_put

!> Get field data from the receiving buffers
!!
!! The completion of the data communication started in Exchange is waited here, and
!! halo data are copied directly from the receiving buffer of each LocalMeshCommData object into the fields.
  subroutine MeshFieldComm1D_get(this, field_list, varid_s)
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_get_facebuf
    implicit none
    class(MeshFieldComm1D), intent(inout) :: this
    type(MeshFieldContainer), intent(inout) :: field_list(:)  !< Array of objects with 1D mesh field
    integer, intent(in) :: varid_s                            !< Start index with variables when field_list(1) is written to buffers for data communication
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_get_facebuf( this, field_list, 1, varid_s, this%mesh1d%lcmesh_list )
    return
  end subroutine MeshFieldComm1D_get

!> Exchange field data between neighboring MPI processes
!!
!! The data communication is only started here. Its completion is waited in Get, which must be called after Exchange.
!!
!! @param do_wait Not used (kept for the common interface). The completion of the data communication is always waited in Get.
!OCL SERIAL
  subroutine MeshFieldComm1D_exchange( this, do_wait )
    use scale_meshfieldcomm_base, only: MeshFieldCommBase_exchange_start
    implicit none
    class(MeshFieldComm1D), intent(inout), target :: this
    logical, intent(in), optional :: do_wait
    !-----------------------------------------------------------------------------
    call MeshFieldCommBase_exchange_start( this )
    return
  end subroutine MeshFieldComm1D_exchange

end module scale_meshfieldcomm_1d
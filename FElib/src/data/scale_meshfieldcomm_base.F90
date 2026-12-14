!-------------------------------------------------------------------------------
!> module FElib / Data / Communication base
!!
!! @par Description
!!      Base module to manage data communication for element-based methods
!!
!! @author Yuta Kawai, Team SCALE
!<
#include "scaleFElib.h"
module scale_meshfieldcomm_base

  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prc, only: &
    PRC_abort

  use scale_element_base, only: ElementBase
  use scale_mesh_base, only: MeshBase
  use scale_meshfield_base, only: &
    MeshFieldBase, MeshField1D, MeshField2D, MeshField3D
  use scale_localmesh_base, only: &
    LocalMeshBase

  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  ! 

  !> Derived type to manage data communication at a face between adjacent local meshes
  type, public :: LocalMeshCommData
    class(LocalMeshBase), pointer :: lcmesh
    real(RP), allocatable :: send_buf(:,:) !< Buffer for sending data
    real(RP), allocatable :: recv_buf(:,:) !< Buffer for receiving data
    integer :: Nnode_LCMeshFace !< Number of nodes at a face
    integer :: s_tileID       !< Destination tile ID
    integer :: s_faceID       !< Destination face ID
    integer :: s_panelID      !< Destination panel ID
    integer :: s_rank         !< Destination MPI rank
    integer :: s_tilelocalID  !< Destination local tile ID 
    integer :: faceID         !< Own face ID
  contains
    procedure, public :: Init => LocalMeshCommData_Init
    procedure, public :: Final => LocalMeshCommData_Final
    procedure, public :: SendRecv => LocalMeshCommData_SendRecv
    procedure, public :: PC_Init_recv => LocalMeshCommData_pc_init_recv
    procedure, public :: PC_Init_send => LocalMeshCommData_pc_init_send
  end type

  !> Base derived type to manage data communication
  type, abstract, public :: MeshFieldCommBase
    integer :: sfield_num        !< Number of scalar fields
    integer :: hvfield_num       !< Number of horizontal vector fields
    integer :: htensorfield_num  !< Number of horizontal tensor fields
    integer :: field_num_tot     !< Total number of fields
    integer :: nfaces_comm       !< Number of faces where halo data is communicated

    integer :: bufsize_per_field !< Buffer size per a field data

    class(MeshBase), pointer :: mesh
    real(RP), allocatable :: send_buf(:,:,:) !< Buffer for sending data
    real(RP), allocatable :: recv_buf(:,:,:) !< Buffer for receiving data
    integer, allocatable :: request_send(:)
    integer, allocatable :: request_recv(:)

    type(LocalMeshCommData), allocatable :: commdata_list(:,:)
    integer, allocatable :: is_f(:,:)              
    integer, allocatable :: Nnode_LCMeshAllFace(:) !< Array to store the number of nodes for all faces of local meshes

    logical :: MPI_pc_flag                !< Flag whether persistent communication is used
    logical :: use_mpi_pc_fujitsu_ext     !< Flag whether Fujitsu extension routines are used for persistent communication
    integer, allocatable :: request_pc(:)

    integer :: req_counter
    logical :: call_wait_flag_sub_get     !< Flag whether MPI_wait need to be called before getting halo data from recv_buf

    integer :: obj_ind

    !-
    logical :: use_vmap_wide_flag          !< Flag whether to use wide VMapB
    integer, allocatable :: VMapB_size(:)  !< Array to store the size of VMapB for each local mesh
    integer, allocatable :: VMapB2(:)      !< Array to store the mapping of VMapB for each local mesh

    !- Device-resident copies of the halo index ranges used by MeshFieldCommBase_wait_core (GPU only)
    integer, allocatable :: irs_fld(:,:)   !< Start index of halo data for each face (field_list case)
    integer, allocatable :: ire_fld(:,:)   !< End index of halo data for each face (field_list case)

    !- List of faces whose destination is on the same process (GPU only)
    integer :: nloc_comm = 0               !< Number of such faces (with Nnode_LCMeshFace > 0)
    integer, allocatable :: loc_list(:,:)  !< (1:2) source face and local mesh, (3:4) destination face and local mesh, (5) Nnode_LCMeshFace
    integer, allocatable :: loc_ofs(:)     !< Offset (0-based) of each face in the flattened index of (node, field); loc_ofs(nloc_comm+1) is the total size
  contains
    procedure(MeshFieldCommBase_put), public, deferred :: Put   
    procedure(MeshFieldCommBase_get), public, deferred :: Get
    procedure(MeshFieldCommBase_exchange), public, deferred :: Exchange
    procedure, public :: Prepare_PC => MeshFieldCommBase_prepare_PC
  end type MeshFieldCommBase

  public :: MeshFieldCommBase_Init, MeshFieldCommBase_Final
  public :: MeshFieldCommBase_exchange_core
  public :: MeshFieldCommBase_wait_core
  public :: MeshFieldCommBase_put_facebuf
  public :: MeshFieldCommBase_exchange_start
  public :: MeshFieldCommBase_get_facebuf
  private :: check_call_order
  public :: MeshFieldCommBase_extract_bounddata
  public :: MeshFieldCommBase_extract_bounddata2
  public :: MeshFieldCommBase_extract_bounddata_2
  public :: MeshFieldCommBase_extract_bounddata_3
  public :: MeshFieldCommBase_set_bounddata
  public :: MeshFieldCommBase_set_bounddata_3

  !> Container to save a pointer of MeshField(1D, 2D, 3D) object
  type, public :: MeshFieldContainer
    class(MeshField1D), pointer :: field1d
    class(MeshField2D), pointer :: field2d
    class(MeshField3D), pointer :: field3d        
  end type
  
  interface
    subroutine MeshFieldCommBase_put(this, field_list, varid_s)
      import MeshFieldCommBase
      import MeshFieldContainer
      class(MeshFieldCommBase), intent(inout) :: this
      type(MeshFieldContainer), intent(in) :: field_list(:)
      integer, intent(in) :: varid_s
    end subroutine MeshFieldCommBase_put

    subroutine MeshFieldCommBase_get(this, field_list, varid_s)
      import MeshFieldCommBase
      import MeshFieldContainer
      class(MeshFieldCommBase), intent(inout) :: this
      type(MeshFieldContainer), intent(inout) :: field_list(:)
      integer, intent(in) :: varid_s
    end subroutine MeshFieldCommBase_get

    subroutine MeshFieldCommBase_Exchange(this, do_wait)
        import MeshFieldCommBase
        class(MeshFieldCommBase), intent(inout), target :: this
        logical, intent(in), optional :: do_wait
    end subroutine MeshFieldCommBase_Exchange

    subroutine MeshFieldComm_Final(this)
      import MeshFieldCommBase  
      class(MeshFieldCommBase), intent(inout) :: this
    end subroutine MeshFieldComm_Final    
  end interface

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

  integer            :: obj_ind       = 0
  integer, parameter :: OBJ_INDEX_MAX = 8192

contains

  !> Initialize a base object to manage data communication of fields
  !!
  !! @param sfield_num Number of scalar fields
  !! @param hvfield_num Number of horizontal vector fields
  !! @param htensorfield_num Number of horizontal tensor fields
  !! @param bufsize_per_field Buffer size per a field
  !! @param comm_face_num Number of faces on a local mesh which perform data communication
  !! @param Nnode_LCMeshFace Array to store the number of nodes  
  !! @param mesh Object to manage the computational mesh
  !! @param use_vmap_wide_flag Flag to indicate whether to use wide halo mapping
!OCL SERIAL
  subroutine MeshFieldCommBase_Init( this, &
    sfield_num, hvfield_num, htensorfield_num,          &
    bufsize_per_field, comm_face_num, Nnode_LCMeshFace, &
    mesh, use_vmap_wide_flag )

    implicit none    
    class(MeshFieldCommBase), intent(inout) :: this
    class(Meshbase), intent(in), target :: mesh
    integer, intent(in) :: sfield_num
    integer, intent(in) :: hvfield_num
    integer, intent(in) :: htensorfield_num
    integer, intent(in) :: bufsize_per_field
    integer, intent(in) :: comm_face_num
    integer, intent(in) :: Nnode_LCMeshFace(comm_face_num,mesh%LOCAL_MESH_NUM)
    logical, intent(in) :: use_vmap_wide_flag

    integer :: n, f
    class(LocalMeshBase), pointer :: lcmesh
    !-----------------------------------------------------------------------------

    !$acc enter data create(this)
    this%mesh => mesh
    this%sfield_num = sfield_num
    this%hvfield_num = hvfield_num
    this%htensorfield_num = htensorfield_num
    this%field_num_tot = sfield_num + hvfield_num*2 + htensorfield_num*4
    this%nfaces_comm = comm_face_num
    this%bufsize_per_field = bufsize_per_field

    this%use_vmap_wide_flag = use_vmap_wide_flag
    this%call_wait_flag_sub_get = .false.
    !$acc update device(this%sfield_num, this%hvfield_num, this%htensorfield_num, this%field_num_tot, this%nfaces_comm, this%bufsize_per_field)
    !$acc update device(this%use_vmap_wide_flag)
    !$acc enter data attach(this%mesh)

    if (this%field_num_tot > 0) then
      allocate( this%send_buf(bufsize_per_field, this%field_num_tot, mesh%LOCAL_MESH_NUM) )
      allocate( this%recv_buf(bufsize_per_field, this%field_num_tot, mesh%LOCAL_MESH_NUM) )
      allocate( this%request_send(comm_face_num*mesh%LOCAL_MESH_NUM) )
      allocate( this%request_recv(comm_face_num*mesh%LOCAL_MESH_NUM) )
      !$acc enter data create(this%send_buf, this%recv_buf, this%request_send, this%request_recv)

      allocate( this%commdata_list(comm_face_num,mesh%LOCAL_MESH_NUM) )
      allocate( this%is_f(comm_face_num,mesh%LOCAL_MESH_NUM) ) 
      allocate( this%Nnode_LCMeshAllFace(mesh%LOCAL_MESH_NUM) )
      allocate( this%VMapB_size(this%mesh%LOCAL_MESH_NUM) )
      !$acc enter data create(this%is_f, this%Nnode_LCMeshAllFace, this%VMapB_size)

      do n=1, mesh%LOCAL_MESH_NUM
        this%is_f(1,n) = 1
        do f=2, this%nfaces_comm
          this%is_f(f,n) = this%is_f(f-1,n) + Nnode_LCMeshFace(f-1,n)
        end do
        this%Nnode_LCMeshAllFace(n) = sum(Nnode_LCMeshFace(:,n))

        call mesh%GetLocalMesh(n, lcmesh)
        do f=1, this%nfaces_comm
          call this%commdata_list(f,n)%Init( this, lcmesh, f, Nnode_LCMeshFace(f,n) )
        end do
      end do
      !$acc update device(this%is_f, this%Nnode_LCMeshAllFace)
      !$acc enter data copyin(this%commdata_list)

#ifdef _OPENACC
      do n=1, mesh%LOCAL_MESH_NUM
      do f=1, this%nfaces_comm
        call LocalMeshCommData_SetupForGPU( this%commdata_list(f,n) )
      end do
      end do
      call setup_local_face_list( this )
#endif

      if ( this%use_vmap_wide_flag ) then
        allocate( this%VMapB2(bufsize_per_field) )
        !$acc enter data create(this%VMapB2)
      end if

    else
      LOG_ERROR("MeshFieldCommBase_Init",*) 'field_num_tot <= 0. Check!'
      call PRC_abort
    end if 

    this%MPI_pc_flag = .false.

    obj_ind = obj_ind + 1
    if ( obj_ind > OBJ_INDEX_MAX ) then
      LOG_ERROR("MeshFieldCommBase_Init",*) 'obj_ind > OBJ_INDEX_MAX. Check!'
      call PRC_abort
    end if
    this%obj_ind = obj_ind
    
    return
  end subroutine MeshFieldCommBase_Init

  !> Finalize a base object to manage data communication of fields
  !!
!OCL SERIAL
  subroutine MeshFieldCommBase_Final( this )
    implicit none
    class(MeshFieldCommBase), intent(inout) :: this

    integer :: n, f
    integer :: ireq
    integer :: ierr
    !-----------------------------------------------------------------------------

    if (this%field_num_tot > 0) then
      
      !$acc exit data delete(this%send_buf, this%recv_buf)
      deallocate( this%send_buf, this%recv_buf )
      !$acc exit data delete(this%request_send, this%request_recv)
      deallocate( this%request_send, this%request_recv )

      do n=1, this%mesh%LOCAL_MESH_NUM
      do f=1, this%nfaces_comm
        call this%commdata_list(f,n)%Final()
      end do
      end do     
      !$acc exit data delete(this%commdata_list, this%is_f, this%Nnode_LCMeshAllFace)
      deallocate( this%commdata_list, this%is_f, this%Nnode_LCMeshAllFace )

      if ( this%MPI_pc_flag ) then
        do ireq=1, this%req_counter
          call MPI_request_free( this%request_pc(ireq), ierr )
        end do           
        deallocate( this%request_pc ) 
      end if
    end if

    if ( allocated(this%VMapB_size) ) then
      !$acc exit data delete(this%VMapB_size)
      deallocate(this%VMapB_size)
    end if
    if ( this%use_vmap_wide_flag ) then
      !$acc exit data delete(this%VMapB2)
      deallocate( this%VMapB2 )
    end if
    if ( allocated(this%irs_fld) ) then
      !$acc exit data delete(this%irs_fld, this%ire_fld)
      deallocate( this%irs_fld, this%ire_fld )
    end if
    if ( allocated(this%loc_list) ) then
      !$acc exit data delete(this%loc_list, this%loc_ofs)
      deallocate( this%loc_list, this%loc_ofs )
    end if
    this%nloc_comm = 0

    return
  end subroutine MeshFieldCommBase_Final

  !> Prepare persistent communication
  !!
  !! @param use_mpi_pc_fujitsu_ext Flag whether the extension routines of Fujitsu MPI are used
  !!
!OCL SERIAL
  subroutine MeshFieldCommBase_prepare_PC( this, &
    use_mpi_pc_fujitsu_ext )
    use mpi, only: &
      MPI_COMM_WORLD, MPI_ADDRESS_KIND, MPI_TAG_UB
    ! MPI_Comm_get_attr is not imported: the mpi module of some MPI libraries
    ! (e.g., Intel MPI) does not provide its explicit interface.
    implicit none
    class(MeshFieldCommBase), intent(inout) :: this
    logical, intent(in), optional :: use_mpi_pc_fujitsu_ext

    integer :: n, f
    integer :: tag
    integer :: ierr
    integer(kind=MPI_ADDRESS_KIND) :: tag_ub
    logical :: flag
    !-----------------------------------------------------------------------------

    this%MPI_pc_flag = .true.

#ifdef __FUJITSU
    this%use_mpi_pc_fujitsu_ext = .true.
#else
    this%use_mpi_pc_fujitsu_ext = .false.
#endif
    if ( present(use_mpi_pc_fujitsu_ext) ) then
      this%use_mpi_pc_fujitsu_ext = use_mpi_pc_fujitsu_ext
#ifndef __FUJITSU
      if ( use_mpi_pc_fujitsu_ext ) then
        LOG_ERROR("MeshFieldCommBase_prepare_PC",*) 'use_mpi_pc_fujitsu_ext=.true., but Fujitsu MPI is unavailable. Check!'
        call PRC_abort
      end if
#endif
    end if

    if (this%field_num_tot > 0) then
      allocate( this%request_pc(2*this%nfaces_comm*this%mesh%LOCAL_MESH_NUM) )
    end if

    ! The receiver uses its own (n,f), and the sender uses (s_tilelocalID, abs(s_faceID)) of the destination
    ! face to make the tag (see get_pc_tag). The largest tag is checked against MPI_TAG_UB
    ! (the attribute is defined on MPI_COMM_WORLD; 32767 is the lower bound guaranteed by the MPI standard).
    call MPI_Comm_get_attr( MPI_COMM_WORLD, MPI_TAG_UB, tag_ub, flag, ierr )
    if ( .not. flag ) tag_ub = 32767
    tag = get_pc_tag( this, this%mesh%LOCAL_MESH_NUM, this%nfaces_comm )
    if ( tag > tag_ub ) then
      LOG_ERROR("MeshFieldCommBase_prepare_PC",*) 'The tag for persistent communication exceeds MPI_TAG_UB. Check!', &
        tag, tag_ub
      call PRC_abort
    end if

    this%req_counter = 0
    do n=1, this%mesh%LOCAL_MESH_NUM
    do f=1, this%nfaces_comm
      tag = get_pc_tag( this, n, f )
      call this%commdata_list(f,n)%PC_Init_recv( &
        this%req_counter, this%request_pc(:),     & ! (inout)
        tag, this%use_mpi_pc_fujitsu_ext          ) ! (in)
    end do
    end do    
    do n=1, this%mesh%LOCAL_MESH_NUM
    do f=1, this%nfaces_comm
      tag = get_pc_tag( this, this%commdata_list(f,n)%s_tilelocalID, abs(this%commdata_list(f,n)%s_faceID) )
      call this%commdata_list(f,n)%PC_Init_send( &
        this%req_counter, this%request_pc(:),     & ! (inout)
        tag, this%use_mpi_pc_fujitsu_ext          ) ! (in)
    end do
    end do

    return
  end subroutine MeshFieldCommBase_prepare_PC

  !> Get the tag of a message in persistent communication
  !!
  !! The tag identifies the communication object and the face which receives the message
  !! (local mesh ID and face ID on the receiving process), because several faces can be exchanged between
  !! the same pair of processes and the order of starting the requests in MPI_Startall is not specified.
  !! LOCAL_MESH_NUM is the same among the processes.
  !!
  !! @param lcmesh_id Local mesh ID on the receiving process
  !! @param face_id Face ID on the receiving process
!OCL SERIAL
  function get_pc_tag( this, lcmesh_id, face_id ) result( tag )
    implicit none
    class(MeshFieldCommBase), intent(in) :: this
    integer, intent(in) :: lcmesh_id
    integer, intent(in) :: face_id
    integer :: tag
    !-----------------------------------------------------------------------------

    tag = ( ( this%obj_ind - 1 ) * this%mesh%LOCAL_MESH_NUM + lcmesh_id - 1 ) * this%nfaces_comm + face_id
    return
  end function get_pc_tag

!> Exchange halo data
!!
!! @param commdata_list Array of LocalMeshCommData objects which manage information and halo data 
!! @param do_wait Flag whether MPI_waitall is called and move tmp data of LocalMeshCommData object to a recv buffer
!OCL SERIAL
  subroutine MeshFieldCommBase_exchange_core( this, commdata_list, do_wait )
#ifdef __FUJITSU
    use mpi_ext, only: &
      FJMPI_prequest_startall
#endif
!    use mpi, only: &
!      MPI_startall
    use scale_prof
    implicit none
  
    class(MeshFieldCommBase), intent(inout) :: this
    type(LocalMeshCommData), intent(inout), target :: commdata_list(this%nfaces_comm, this%mesh%LOCAL_MESH_NUM)
    logical, intent(in), optional :: do_wait
  
    integer :: n, f    
    integer :: ierr
    logical :: do_wait_

    integer :: i
    type(LocalMeshCommData), pointer :: lcommdata
    !-----------------------------------------------------------------------------

    if ( present(do_wait) ) then
      do_wait_ = do_wait
    else
      do_wait_ = .true.
    end if    
    
!    call PROF_rapstart( 'meshfiled_comm_ex_core', 3)
    !
    if ( this%MPI_pc_flag ) then
#ifdef _OPENACC
#ifndef GPU_AWARE_MPI
      do n=1, this%mesh%LOCAL_MESH_NUM      
      do f=1, this%nfaces_comm
        lcommdata => commdata_list(f,n)
        if ( lcommdata%s_rank /= lcommdata%lcmesh%PRC_myrank ) then
          !$acc update host(lcommdata%send_buf) async(1)
        end if
      end do
      end do
#endif
      !$acc wait(1)
#endif

      !$omp parallel
      !$omp master
      if ( this%use_mpi_pc_fujitsu_ext ) then
#ifdef __FUJITSU
        ! Use Fujitsu MPI extension for persistent communication
        call FJMPI_prequest_startall( this%req_counter, this%request_pc(1:this%req_counter), ierr )
#endif
      else
        call MPI_startall( this%req_counter, this%request_pc(1:this%req_counter), ierr )
      end if
#ifdef _OPENACC
      ! The faces whose destination is on the same process are copied by a single kernel
      call copy_local_faces_gpu( this, commdata_list )
#endif
      !$omp end master
      
#ifndef _OPENACC
      !$omp do collapse(2) private(lcommdata)
      do n=1, this%mesh%LOCAL_MESH_NUM      
      do f=1, this%nfaces_comm
        lcommdata => commdata_list(f,n)
        if ( lcommdata%s_rank == lcommdata%lcmesh%PRC_myrank ) then
          commdata_list(abs(lcommdata%s_faceID), lcommdata%s_tilelocalID)%recv_buf(:,:) &
            = lcommdata%send_buf(:,:)
        end if
      end do 
      end do
#endif
      !$acc wait(1)
      !$omp end parallel
    else

#if defined(_OPENACC) && defined(GPU_AWARE_MPI)
      !$acc wait(1)
#endif
      this%req_counter = 0
      do n=1, this%mesh%LOCAL_MESH_NUM      
      do f=1, this%nfaces_comm
        call commdata_list(f,n)%SendRecv( &
          this%req_counter, this%request_send, this%request_recv, & ! (inout)
          commdata_list                                           ) ! (inout) 
      end do
      end do
#ifdef _OPENACC
      ! The faces whose destination is on the same process are copied by a single kernel
      call copy_local_faces_gpu( this, commdata_list )
#endif
    end if

!    call PROF_rapend( 'meshfiled_comm_ex_core', 3)

    if ( do_wait_ ) then
      call MeshFieldCommBase_wait_core( this, commdata_list )
      this%call_wait_flag_sub_get = .false.
    else
      this%call_wait_flag_sub_get = .true.
    end if

    return
  end subroutine MeshFieldCommBase_exchange_core

!> Wait data communication and move tmp data of LocalMeshCommData object to a recv buffer
!! 
!! @param commdata_list Array of LocalMeshCommData objects which manage information and halo data 
!OCL SERIAL
  subroutine MeshFieldCommBase_wait_core( this, commdata_list, &
    field_list, dim, varid_s, lcmesh_list )
    use mpi, only: &
!      MPI_waitall,    &
      MPI_STATUS_SIZE
    use scale_prof
    implicit none
  
    class(MeshFieldCommBase), intent(inout) :: this
    type(LocalMeshCommData), intent(inout), target :: commdata_list(this%nfaces_comm, this%mesh%LOCAL_MESH_NUM)
    type(MeshFieldContainer), intent(inout), optional :: field_list(:)
    integer, intent(in), optional :: dim
    integer, intent(in), optional :: varid_s
    class(LocalMeshBase), intent(in), optional, target :: lcmesh_list(:)

    integer :: ierr
    integer :: stat_send(MPI_STATUS_SIZE, this%req_counter)
    integer :: stat_recv(MPI_STATUS_SIZE, this%req_counter)
    integer :: stat_pc(MPI_STATUS_SIZE, this%req_counter)

    integer :: n, f
    integer :: i, var_id
    integer :: irs(this%nfaces_comm,this%mesh%LOCAL_MESH_NUM), ire(this%nfaces_comm,this%mesh%LOCAL_MESH_NUM)

    class(LocalMeshBase), pointer :: lcmesh
    integer :: val_size(this%mesh%LOCAL_MESH_NUM)
    integer :: ofs
    !----------------------------

!   call PROF_rapstart( 'meshfiled_comm_wait_core', 2)
    if ( this%MPI_pc_flag ) then
      if (this%req_counter > 0) then
        call MPI_waitall( this%req_counter, this%request_pc(1:this%req_counter), stat_pc, ierr )
      end if
    else
      if ( this%req_counter > 0 ) then
        call MPI_waitall( this%req_counter, this%request_recv(1:this%req_counter), stat_recv, ierr )
        call MPI_waitall( this%req_counter, this%request_send(1:this%req_counter), stat_send, ierr )
      end if
    end if

#if defined(_OPENACC) && !defined(GPU_AWARE_MPI)
    do n=1, this%mesh%LOCAL_MESH_NUM
    do f=1, this%nfaces_comm
        if ( commdata_list(f,n)%s_rank /= commdata_list(f,n)%lcmesh%PRC_myrank ) then
          !$acc update device( commdata_list(f,n)%recv_buf ) async(1)
        end if
    end do
    end do
#endif

!   call PROF_rapend( 'meshfiled_comm_wait_core', 2)
  
    !---------------------

!   call PROF_rapstart( 'meshfiled_comm_wait_post', 2)

    if ( present(field_list) ) then
      do n=1, this%mesh%LOCAL_MESH_NUM
        lcmesh => lcmesh_list(n)
        val_size(n) = lcmesh%refElem%Np * lcmesh%NeA
        ofs = lcmesh%refElem%Np * lcmesh%Ne + 1
        do f=1, this%nfaces_comm
          irs(f,n) = ofs
          ire(f,n) = ofs + commdata_list(f,n)%Nnode_LCMeshFace - 1
          ofs = ire(f,n) + 1
        end do
      end do

#ifdef _OPENACC
      ! field_list and MeshField objects themselves are not present on the device
      ! (only local(n) and their val arrays are). Thus, the val array of each field
      ! is passed from the host to a kernel as an actual argument.
      ! irs and ire depend only on the mesh, so they are kept on the device and sent again only when they change.
      if ( .not. allocated(this%irs_fld) ) then
        allocate( this%irs_fld(this%nfaces_comm,this%mesh%LOCAL_MESH_NUM) )
        allocate( this%ire_fld(this%nfaces_comm,this%mesh%LOCAL_MESH_NUM) )
        this%irs_fld(:,:) = irs(:,:); this%ire_fld(:,:) = ire(:,:)
        !$acc enter data copyin(this%irs_fld, this%ire_fld)
      else if ( any(this%irs_fld(:,:) /= irs(:,:)) .or. any(this%ire_fld(:,:) /= ire(:,:)) ) then
        this%irs_fld(:,:) = irs(:,:); this%ire_fld(:,:) = ire(:,:)
        !$acc update device(this%irs_fld, this%ire_fld)
      end if
      do n=1, this%mesh%LOCAL_MESH_NUM
      do i=1, size(field_list)
        var_id = varid_s + i - 1
        select case( dim )
        case (1)
          call scatter_faces_gpu( field_list(i)%field1d%local(n)%val, val_size(n), n, var_id )
        case (2)
          call scatter_faces_gpu( field_list(i)%field2d%local(n)%val, val_size(n), n, var_id )
        case (3)
          call scatter_faces_gpu( field_list(i)%field3d%local(n)%val, val_size(n), n, var_id )
        end select
      end do
      end do
#else
      !$omp parallel do private(var_id,n,i,f) collapse(3)
      do n=1, this%mesh%LOCAL_MESH_NUM
      do i=1, size(field_list)
      do f=1, this%nfaces_comm
        var_id = varid_s + i - 1

        if (dim==1) then
          call set_bounddata( field_list(i)%field1d%local(n)%val, val_size(n), irs(f,n), ire(f,n), commdata_list(f,n)%recv_buf(:,var_id) )
        else if (dim==2) then
          call set_bounddata( field_list(i)%field2d%local(n)%val, val_size(n), irs(f,n), ire(f,n), commdata_list(f,n)%recv_buf(:,var_id) )
        else if (dim==3) then
          call set_bounddata( field_list(i)%field3d%local(n)%val, val_size(n), irs(f,n), ire(f,n), commdata_list(f,n)%recv_buf(:,var_id) )
        end if
      end do ! end loop for face
      end do
      end do
#endif

    else
      
      do n=1, this%mesh%LOCAL_MESH_NUM
        ofs = 1
        do f=1, this%nfaces_comm
          irs(f,n) = ofs
          ire(f,n) = ofs + commdata_list(f,n)%Nnode_LCMeshFace - 1
          ofs = ire(f,n) + 1
        end do
      end do

      !$omp parallel do private(n,var_id,f) collapse(3)
      !$acc parallel loop gang collapse(3) present(this%recv_buf, commdata_list) copyin(irs, ire) async(1)
      do n=1, this%mesh%LOCAL_MESH_NUM
      do var_id=1, this%field_num_tot
      do f=1, this%nfaces_comm
#ifdef _OPENACC
        call set_bounddata( this%recv_buf(:,var_id,n), size(this%recv_buf(:,var_id,n)), irs(f,n), ire(f,n), commdata_list(f,n)%recv_buf(:,var_id) )
#else        
        this%recv_buf(irs(f,n):ire(f,n),var_id,n) = commdata_list(f,n)%recv_buf(:,var_id)
#endif
      end do ! end loop for face
      end do
      end do
    end if

    !$acc wait(1)
!   call PROF_rapend( 'meshfiled_comm_wait_post', 2)
    return
  contains
#ifdef _OPENACC
    subroutine scatter_faces_gpu( var, IA, n_, varid )
      implicit none
      integer, intent(in) :: IA
      real(RP), intent(inout) :: var(IA)
      integer, intent(in) :: n_
      integer, intent(in) :: varid
      !-----------------------------
      call scatter_faces_gpu_core( commdata_list, this%nfaces_comm, this%mesh%LOCAL_MESH_NUM, n_, varid, &
        var, IA, this%irs_fld, this%ire_fld )
      return
    end subroutine scatter_faces_gpu
    !> GPU version of the loop with set_bounddata (the same irs and ire as the CPU version are used)
    !!
    !! To expose enough parallelism, the halo nodes of all the faces (irs(1,n_):ire(nf,n_), which are contiguous)
    !! are processed in a single loop, and the face to which each node belongs is found from irs.
    subroutine scatter_faces_gpu_core( commdata_list_, nf, nl, n_, varid, var, IA, irs_, ire_ )
      implicit none
      integer, intent(in) :: nf, nl, n_, varid
      type(LocalMeshCommData), intent(in) :: commdata_list_(nf,nl)
      integer, intent(in) :: IA
      real(RP), intent(inout) :: var(IA)
      integer, intent(in) :: irs_(nf,nl), ire_(nf,nl)

      integer :: k, f, ff
      integer :: ks, ke
      !-----------------------------
      ks = irs_(1,n_); ke = ire_(nf,n_)
      !$acc parallel loop gang vector present(commdata_list_, var, irs_) private(f) async(1)
      do k=ks, ke
        f = 1
        !$acc loop seq
        do ff=2, nf
          if ( k >= irs_(ff,n_) ) f = ff
        end do
        var(k) = commdata_list_(f,n_)%recv_buf(k-irs_(f,n_)+1,varid)
      end do
      return
    end subroutine scatter_faces_gpu_core
#endif
!OCL SERIAL
    subroutine set_bounddata( var, IA, irs_, ire_, recv_buf )
      implicit none
      integer, intent(in) :: IA
      real(RP), intent(inout) :: var(IA)
      integer, intent(in) :: irs_, ire_
      real(RP), intent(in) :: recv_buf(ire_-irs_+1)

      integer :: ii
      !-----------------------------
      !$acc routine vector

      !$acc loop vector
      do ii=1, size(recv_buf)
        var(irs_+ii-1) = recv_buf(ii)
      end do
      return
    end subroutine set_bounddata
  end subroutine MeshFieldCommBase_wait_core

!> Put field data directly into the sending buffers of LocalMeshCommData objects
!!
!! This is the first step of the data communication with put_facebuf, exchange_start, and get_facebuf,
!! which must be called in this order.
!OCL SERIAL
  subroutine MeshFieldCommBase_put_facebuf( this, field_list, dim, varid_s, lcmesh_list )
    implicit none
    class(MeshFieldCommBase), intent(inout) :: this
    type(MeshFieldContainer), intent(in) :: field_list(:)    !< Array of objects with mesh field
    integer, intent(in) :: dim                               !< Number of dimensions of the fields (1, 2, or 3)
    integer, intent(in) :: varid_s                           !< Start index with variables when field_list(1) is written to buffers for data communication
    class(LocalMeshBase), intent(in), target :: lcmesh_list(:) !< Array of local meshes

    integer :: n, f, i
    integer :: var_size
    class(LocalMeshBase), pointer :: lcmesh
    !-----------------------------------------------------------------------------

    call check_call_order( this, .false., "MeshFieldCommBase_put_facebuf" )

#ifdef _OPENACC
    ! field_list and MeshField objects themselves are not present on the device
    ! (only local(n) and their val arrays are). Thus, the val array of each field
    ! is passed from the host to a kernel as an actual argument.
    do n=1, this%mesh%LOCAL_MESH_NUM
      lcmesh => lcmesh_list(n)
      var_size = lcmesh%refElem%Np * lcmesh%NeA
      do i=1, size(field_list)
        select case( dim )
        case (1)
          call put_facebuf_core_gpu( field_list(i)%field1d%local(n)%val, var_size, lcmesh, n, varid_s+i-1 )
        case (2)
          call put_facebuf_core_gpu( field_list(i)%field2d%local(n)%val, var_size, lcmesh, n, varid_s+i-1 )
        case (3)
          call put_facebuf_core_gpu( field_list(i)%field3d%local(n)%val, var_size, lcmesh, n, varid_s+i-1 )
        end select
      end do
    end do
    !$acc wait(1)
#else
    do n=1, this%mesh%LOCAL_MESH_NUM
      lcmesh => lcmesh_list(n)
      var_size = lcmesh%refElem%Np * lcmesh%NeA

      !$omp parallel do collapse(2) private(f, i)
      !$acc parallel loop gang collapse(2) present(this, field_list, lcmesh) async(1)
      do f=1, this%nfaces_comm
      do i=1, size(field_list)
        if ( this%use_vmap_wide_flag ) then
          call gather_field( this%commdata_list(f,n)%send_buf(:,varid_s+i-1),                    & ! (out)
            field_list(i), dim, n, this%VMapB2(this%is_f(f,n):),                                 & ! (in)
            this%commdata_list(f,n)%Nnode_LCMeshFace, var_size                                   ) ! (in)
        else
          call gather_field( this%commdata_list(f,n)%send_buf(:,varid_s+i-1),                    & ! (out)
            field_list(i), dim, n, lcmesh%VMapB(this%is_f(f,n):),                                & ! (in)
            this%commdata_list(f,n)%Nnode_LCMeshFace, var_size                                   ) ! (in)
        end if
      end do
      end do
    end do
#endif

    return
  contains
#ifdef _OPENACC
    subroutine put_facebuf_core_gpu( var, var_size_, lcmesh_, n_, varid )
      implicit none
      integer, intent(in) :: var_size_
      real(RP), intent(in) :: var(var_size_)
      class(LocalMeshBase), intent(in) :: lcmesh_
      integer, intent(in) :: n_
      integer, intent(in) :: varid
      !-----------------------------
      if ( this%use_vmap_wide_flag ) then
        call gather_faces_gpu( this%commdata_list, this%nfaces_comm, this%mesh%LOCAL_MESH_NUM, n_, varid, &
          var, var_size_, this%VMapB2, size(this%VMapB2), this%is_f, this%Nnode_LCMeshAllFace(n_) )
      else
        call gather_faces_gpu( this%commdata_list, this%nfaces_comm, this%mesh%LOCAL_MESH_NUM, n_, varid, &
          var, var_size_, lcmesh_%VMapB, size(lcmesh_%VMapB), this%is_f, this%Nnode_LCMeshAllFace(n_) )
      end if
      return
    end subroutine put_facebuf_core_gpu
    !> GPU version of the loop with gather_field (the same is_f as the CPU version is used)
    !!
    !! To expose enough parallelism, the boundary nodes of all the faces (1:Nnode_all, where the nodes of
    !! the f-th face start at is_f(f,n_)) are processed in a single loop, and the face to which each node
    !! belongs is found from is_f. Note that vmapB(is_f(f,n_)+ii-1) in the CPU version is vmapB(j) here.
    subroutine gather_faces_gpu( commdata_list, nf, nl, n_, varid, var, var_size_, vmapB, vmapB_size, is_f, Nnode_all )
      implicit none
      integer, intent(in) :: nf, nl, n_, varid
      type(LocalMeshCommData), intent(inout) :: commdata_list(nf,nl)
      integer, intent(in) :: var_size_
      real(RP), intent(in) :: var(var_size_)
      integer, intent(in) :: vmapB_size
      integer, intent(in) :: vmapB(vmapB_size)
      integer, intent(in) :: is_f(nf,nl)
      integer, intent(in) :: Nnode_all

      integer :: j, f, ff
      !-----------------------------
      !$acc parallel loop gang vector present(commdata_list, var, vmapB, is_f) private(f) async(1)
      do j=1, Nnode_all
        f = 1
        !$acc loop seq
        do ff=2, nf
          if ( j >= is_f(ff,n_) ) f = ff
        end do
        commdata_list(f,n_)%send_buf(j-is_f(f,n_)+1,varid) = var(vmapB(j))
      end do
      return
    end subroutine gather_faces_gpu
#endif
!OCL SERIAL
    subroutine gather_field( buf, field, dim_, n_, vmapB, Nnode, var_size_ )
      implicit none
      integer, intent(in) :: Nnode
      real(RP), intent(out) :: buf(Nnode)
      type(MeshFieldContainer), intent(in) :: field
      integer, intent(in) :: dim_
      integer, intent(in) :: n_
      integer, intent(in) :: vmapB(Nnode)
      integer, intent(in) :: var_size_
      !-----------------------------
      !$acc routine vector

      select case( dim_ )
      case (1)
        call gather( buf, field%field1d%local(n_)%val, vmapB, Nnode, var_size_ )
      case (2)
        call gather( buf, field%field2d%local(n_)%val, vmapB, Nnode, var_size_ )
      case (3)
        call gather( buf, field%field3d%local(n_)%val, vmapB, Nnode, var_size_ )
      end select
      return
    end subroutine gather_field
!OCL SERIAL
    subroutine gather( buf, var, vmapB, Nnode, var_size_ )
      implicit none
      integer, intent(in) :: Nnode
      integer, intent(in) :: var_size_
      real(RP), intent(out) :: buf(Nnode)
      real(RP), intent(in) :: var(var_size_)
      integer, intent(in) :: vmapB(Nnode)

      integer :: ii
      !-----------------------------
      !$acc routine vector

      !$acc loop vector
      do ii=1, Nnode
        buf(ii) = var(vmapB(ii))
      end do
      return
    end subroutine gather
  end subroutine MeshFieldCommBase_put_facebuf

!> Start the data communication of the sending buffers filled by put_facebuf
!!
!! Its completion is waited in get_facebuf, which must be called after this.
!OCL SERIAL
  subroutine MeshFieldCommBase_exchange_start( this )
    implicit none
    class(MeshFieldCommBase), intent(inout) :: this
    !-----------------------------------------------------------------------------

    call check_call_order( this, .false., "MeshFieldCommBase_exchange_start" )

    ! (call_wait_flag_sub_get is set to .true. in exchange_core)
    call MeshFieldCommBase_exchange_core( this, this%commdata_list, do_wait=.false. )

    return
  end subroutine MeshFieldCommBase_exchange_start

!> Wait for the data communication started in exchange_start, and copy halo data 
!! directly from the receiving buffers of LocalMeshCommData objects into the fields
!OCL SERIAL
  subroutine MeshFieldCommBase_get_facebuf( this, field_list, dim, varid_s, lcmesh_list )
    implicit none
    class(MeshFieldCommBase), intent(inout) :: this
    type(MeshFieldContainer), intent(inout) :: field_list(:)   !< Array of objects with mesh field
    integer, intent(in) :: dim                                 !< Number of dimensions of the fields (1, 2, or 3)
    integer, intent(in) :: varid_s                             !< Start index with variables when field_list(1) is written to buffers for data communication
    class(LocalMeshBase), intent(in), target :: lcmesh_list(:) !< Array of local meshes
    !-----------------------------------------------------------------------------

    call check_call_order( this, .true., "MeshFieldCommBase_get_facebuf" )

    call MeshFieldCommBase_wait_core( this, this%commdata_list, &
      field_list, dim, varid_s, lcmesh_list )
    this%call_wait_flag_sub_get = .false.

    return
  end subroutine MeshFieldCommBase_get_facebuf

!> Check the order of calls in the data communication (put_facebuf, exchange_start, and get_facebuf)
!OCL SERIAL
  subroutine check_call_order( this, wait_pending, proc_name )
    implicit none
    class(MeshFieldCommBase), intent(in) :: this
    logical, intent(in) :: wait_pending      !< Whether the completion of a data communication should be pending
    character(*), intent(in) :: proc_name
    !-----------------------------------------------------------------------------

    if ( this%call_wait_flag_sub_get .neqv. wait_pending ) then
      if ( wait_pending ) then
        LOG_ERROR(proc_name,*) "Exchange has not been called before Get. Check!"
      else
        LOG_ERROR(proc_name,*) "Get has not been called after the previous Exchange. Check!"
      end if
      call PRC_abort
    end if
    return
  end subroutine check_call_order

  !> Extract halo data from data array with MeshField object and set it to the receiving buffer
!OCL SERIAL
  subroutine MeshFieldCommBase_extract_bounddata(var, refElem, mesh, buf)
    implicit none
  
    class(ElementBase), intent(in) :: refElem
    class(LocalMeshBase), intent(in) :: mesh
    real(RP), intent(in) :: var(refElem%Np * mesh%NeA)
    real(RP), intent(out) :: buf(size(mesh%VmapB))

    integer :: i
    !-----------------------------------------------------------------------------
    !$omp parallel do
    !$acc parallel loop present(var, mesh%VmapB, buf)
!OCL PREFETCH
    do i=1, size(buf)
      buf(i) = var(mesh%VmapB(i))
    end do
    return
  end subroutine MeshFieldCommBase_extract_bounddata

  !> Extract halo data from data array with MeshField object and set it to the receiving buffer
!OCL SERIAL
  subroutine MeshFieldCommBase_extract_bounddata2(var, VMapB, VMapB_size, NpxNeA, buf)
    implicit none
    integer, intent(in) :: VMapB_size
    integer, intent(in) :: NpxNeA
    real(RP), intent(in) :: var(NpxNeA)
    integer, intent(in) :: VMapB(VMapB_size)
    real(RP), intent(out) :: buf(VMapB_size)

    integer :: i
    !-----------------------------------------------------------------------------
    !$omp parallel do
    !$acc parallel loop present(var, VmapB, buf) async(1)
!OCL PREFETCH
    do i=1, size(buf)
      buf(i) = var(VmapB(i))
    end do
    return
  end subroutine MeshFieldCommBase_extract_bounddata2  

  !> Extract halo data from data array with MeshField object and set it to the receiving buffer
  !!
  !! Note: We assume that the size of VmapB is the same for all local meshes. 
  !! For the future, this subroutine should be modified to handle the case with different sizes of VmapB among local meshes.
  !!
!OCL SERIAL
  subroutine MeshFieldCommBase_extract_bounddata_2(field_list, dim, varid_s, lcmesh_list, vmapB_size, buf)
    implicit none
    type(MeshFieldContainer), intent(in), target :: field_list(:)
    integer, intent(in) :: varid_s                                               !< Starting variable ID to extract halo data
    integer, intent(in) :: dim                                                   !< Number of dimensions of the field (1, 2, or 3)
    class(LocalMeshBase), intent(in), target :: lcmesh_list(:)                   !< Array of local mesh objects to extract halo data
    integer, intent(in) :: vmapB_size                                            !< Size of VmapB (we assume that the size of VmapB is the same for all local meshes)
    real(RP), intent(inout) :: buf(:,:,:)                                         !< Buffers (bufsize_per_field, field_num_tot, LOCAL_MESH_NUM)

    class(LocalMeshBase), pointer :: lcmesh
    integer :: varid
    integer :: i, n

    integer :: field_num
    !-----------------------------------------------------------------------------

    field_num = size(field_list)

    do n=1, size(lcmesh_list)
      lcmesh => lcmesh_list(n)
      i = 1
      do while( i <= field_num )
        varid = varid_s + i - 1
        if ( i+1 <= field_num ) then
          if (dim==1) then
            call extract_bounddata_var2( buf(:,varid,n), buf(:,varid+1,n), field_list(i)%field1d%local(n)%val, field_list(i+1)%field1d%local(n)%val, lcmesh, lcmesh%refElem )
          else if(dim==2) then
            call extract_bounddata_var2( buf(:,varid,n), buf(:,varid+1,n), field_list(i)%field2d%local(n)%val, field_list(i+1)%field2d%local(n)%val, lcmesh, lcmesh%refElem )
          else if(dim==3) then
            call extract_bounddata_var2( buf(:,varid,n), buf(:,varid+1,n), field_list(i)%field3d%local(n)%val, field_list(i+1)%field3d%local(n)%val, lcmesh, lcmesh%refElem )
          end if
          i = i + 2
        else
          if (dim==1) then
            call MeshFieldCommBase_extract_bounddata2( field_list(i)%field1d%local(n)%val, lcmesh%VMapB, size(lcmesh%VMapB), lcmesh%refElem%Np*lcmesh%NeA,  buf(:,varid,n) )
          else if(dim==2) then
            call MeshFieldCommBase_extract_bounddata2( field_list(i)%field2d%local(n)%val, lcmesh%VMapB, size(lcmesh%VMapB), lcmesh%refElem%Np*lcmesh%NeA,  buf(:,varid,n) )
          else if(dim==3) then
            call MeshFieldCommBase_extract_bounddata2( field_list(i)%field3d%local(n)%val, lcmesh%VMapB, size(lcmesh%VMapB), lcmesh%refElem%Np*lcmesh%NeA,  buf(:,varid,n) )
          end if
          i = i + 1
        end if
      end do
      !!$acc update host( buf(:,varid_s:field_num,n) )
    end do
    !$acc wait(1)

    return
  contains
!OCL SERIAL
    subroutine extract_bounddata_var2( buf1_, buf2_, var1, var2, lmesh, elem )
      implicit none
      class(LocalMeshBase), intent(in) :: lmesh
      class(ElementBase), intent(in) :: elem
      real(RP), intent(out) :: buf1_(size(lmesh%VMapB))
      real(RP), intent(out) :: buf2_(size(lmesh%VMapB))
      real(RP), intent(inout) :: var1(elem%Np*lmesh%NeA)
      real(RP), intent(inout) :: var2(elem%Np*lmesh%NeA)

      integer :: ii, b
      !-----------------------------
      !$omp parallel do
      !$acc parallel loop present(buf1_, buf2_, var1, var2, lmesh%vmapB) async(1)
!OCL PREFETCH
      do ii=1, size(buf1_)
        b = lmesh%vmapB(ii)
        buf1_(ii) = var1(b)
        buf2_(ii) = var2(b)
      end do
      return
    end subroutine extract_bounddata_var2
  end subroutine MeshFieldCommBase_extract_bounddata_2

  !> Extract halo data from data array with MeshField object and set it to the receiving buffer
!OCL SERIAL
  subroutine MeshFieldCommBase_extract_bounddata_3(field_list, dim, varid_s, lcmesh_list, VMapB2, VMapB2_size, buf)
    implicit none
    class(MeshFieldContainer), intent(in), target :: field_list(:)
    integer, intent(in) :: varid_s
    integer, intent(in) :: dim
    class(LocalMeshBase), intent(in), target :: lcmesh_list(:)
    integer, intent(in) :: VMapB2_size
    integer, intent(in) :: VMapB2(VMapB2_size)
    real(RP), intent(inout) :: buf(:,:,:)  !< Buffers (bufsize_per_field, field_num_tot, LOCAL_MESH_NUM)

    class(LocalMeshBase), pointer :: lcmesh
    integer :: varid
    integer :: i, n

    integer :: field_num
    !-----------------------------------------------------------------------------

    field_num = size(field_list)

    do n=1, size(lcmesh_list)
      lcmesh => lcmesh_list(n)
      i = 1
      do while( i <= field_num )
        varid = varid_s + i - 1
        if ( i+1 <= field_num ) then
          if (dim==1) then
            call extract_bounddata_var2( buf(:,varid,n), buf(:,varid+1,n), &
              VMapB2, VMapB2_size, field_list(i)%field1d%local(n)%val, field_list(i+1)%field1d%local(n)%val, lcmesh%refElem%Np * lcmesh%NeA )
          else if(dim==2) then
            call extract_bounddata_var2( buf(:,varid,n), buf(:,varid+1,n), &
              VMapB2, VMapB2_size, field_list(i)%field2d%local(n)%val, field_list(i+1)%field2d%local(n)%val, lcmesh%refElem%Np * lcmesh%NeA )
          else if(dim==3) then
            call extract_bounddata_var2( buf(:,varid,n), buf(:,varid+1,n), &
              VMapB2, VMapB2_size, field_list(i)%field3d%local(n)%val, field_list(i+1)%field3d%local(n)%val, lcmesh%refElem%Np * lcmesh%NeA )
          end if
          i = i + 2
        else
          if (dim==1) then
            call MeshFieldCommBase_extract_bounddata2( field_list(i)%field1d%local(n)%val, VMapB2, VMapB2_size, lcmesh%refElem%Np*lcmesh%NeA,  &
              buf(:,varid,n) )
          else if(dim==2) then
            call MeshFieldCommBase_extract_bounddata2( field_list(i)%field2d%local(n)%val, VMapB2, VMapB2_size, lcmesh%refElem%Np*lcmesh%NeA,  &
              buf(:,varid,n) )
          else if(dim==3) then
            call MeshFieldCommBase_extract_bounddata2( field_list(i)%field3d%local(n)%val, VMapB2, VMapB2_size, lcmesh%refElem%Np*lcmesh%NeA,  &
              buf(:,varid,n) )
          end if
          i = i + 1
        end if
      end do
    end do
    return
  contains
!OCL SERIAL
    subroutine extract_bounddata_var2( buf1_, buf2_, VMapB, VMapB_size, var1, var2, varSize )
      implicit none
      integer, intent(in) :: vmapB_size
      real(RP), intent(out) :: buf1_(vmapB_size)
      real(RP), intent(out) :: buf2_(vmapB_size)
      integer, intent(in) :: vmapB(vmapB_size)
      integer, intent(in) :: varSize
      real(RP), intent(inout) :: var1(varSize)
      real(RP), intent(inout) :: var2(varSize)

      integer :: ii
      !-----------------------------
      !$omp parallel do
!OCL PREFETCH
      do ii=1, vmapB_size
        buf1_(ii) = var1(vmapB(ii))
        buf2_(ii) = var2(vmapB(ii))
      end do
      return
    end subroutine extract_bounddata_var2
  end subroutine MeshFieldCommBase_extract_bounddata_3

  !> Extract halo data from the receiving buffer and set it to data array with MeshField object
  subroutine MeshFieldCommBase_set_bounddata(buf, refElem, mesh, var)
    implicit none
    
    class(ElementBase), intent(in) :: refElem
    class(LocalMeshBase), intent(in) :: mesh
    real(RP), intent(in) :: buf(size(mesh%VmapB))
    real(RP), intent(inout) :: var(refElem%Np * mesh%NeA)

    integer :: ii, iis
    !-----------------------------------------------------------------------------

#ifdef _OPENACC
     iis = refElem%Np*mesh%NeE
     !$acc parallel loop present(buf, var) async(1)
     do ii=1, size(buf)
       var(iis+ii) = buf(ii)
     end do
#else
    var(refElem%Np*mesh%NeE+1:refElem%Np*mesh%NeE+size(buf)) = buf(:)
#endif
    return
  end subroutine MeshFieldCommBase_set_bounddata  

  !> Extract halo data from the receiving buffer and set it to data array with MeshField object
  subroutine MeshFieldCommBase_set_bounddata_3(buf, refElem, mesh, vmapB, vmapB_size, var)
    implicit none
    
    class(ElementBase), intent(in) :: refElem
    class(LocalMeshBase), intent(in) :: mesh
    integer, intent(in) :: vmapB_size
    integer, intent(in) :: vmapB(vmapB_size)
    real(RP), intent(in) :: buf(vmapB_size)
    real(RP), intent(inout) :: var(refElem%Np * mesh%NeA)
    !-----------------------------------------------------------------------------

    var(refElem%Np*mesh%NeE+1:refElem%Np*mesh%NeE+size(buf)) = buf(:)
    return
  end subroutine MeshFieldCommBase_set_bounddata_3
  
  !-------------------------------------------
  
  !> Initialize an object to manage data communication of fields for a face on a local mesh
  subroutine LocalMeshCommData_Init( this, comm, lcmesh, faceID, Nnode_LCMeshFace )
    implicit none

    class(LocalMeshCommData), intent(inout) :: this
    class(MeshFieldCommBase), intent(in) :: comm
    class(LocalMeshBase), intent(in), target :: lcmesh
    integer, intent(in) :: faceID
    integer, intent(in) :: Nnode_LCMeshFace
    !-----------------------------------------------------------------------------

    this%lcmesh => lcmesh
    this%Nnode_LCMeshFace = Nnode_LCMeshFace

    !-
    this%s_tileID  = comm%mesh%tileID_globalMap(faceID, lcmesh%tileID)
    this%s_faceID  = comm%mesh%tileFaceID_globalMap(faceID, lcmesh%tileID)
    this%s_panelID = comm%mesh%tilePanelID_globalMap(faceID, lcmesh%tileID)      
    this%s_rank    = comm%mesh%PRCrank_globalMap(this%s_tileID)
    this%s_tilelocalID = comm%mesh%tileID_global2localMap(this%s_tileID)
    this%faceID    = faceID

    allocate( this%send_buf(Nnode_LCMeshFace, comm%field_num_tot))
    allocate( this%recv_buf(Nnode_LCMeshFace, comm%field_num_tot))
    return
  end subroutine LocalMeshCommData_Init

  subroutine LocalMeshCommData_SetupForGPU( this )
    implicit none
    type(LocalMeshCommData), intent(inout) :: this
    !-----------------------------------------------------------------------------
    !$acc enter data create(this%send_buf, this%recv_buf)
    !$acc enter data attach(this%lcmesh)
    return
  end subroutine LocalMeshCommData_SetupForGPU

  !> Send and receive halo data for a face on a local mesh
  subroutine LocalMeshCommData_SendRecv( this, &
    req_counter, req_send, req_recv,           &
    lccommdat_list )
    
    use scale_prc, only: &
      PRC_LOCAL_COMM_WORLD
    use mpi, only: &
      !MPI_isend, MPI_irecv, &
      MPI_DOUBLE_PRECISION
    implicit none

    class(LocalMeshCommData), intent(inout) :: this
    integer, intent(inout) :: req_counter
    integer, intent(inout) :: req_send(:)
    integer, intent(inout) :: req_recv(:)
    type(LocalMeshCommData), intent(inout) :: lccommdat_list(:,:)
  
    integer :: tag
    integer :: bufsize
    integer :: ierr
    !-------------------------------------------

    if ( this%s_rank /= this%lcmesh%PRC_myrank ) then
#ifdef GPU_AWARE_MPI
      !$acc host_data use_device(this%send_buf, this%recv_buf)
#else
      !$acc update host(this%send_buf) async(1)
      !$acc wait(1)
#endif
      req_counter = req_counter + 1

      tag = 10 * this%lcmesh%tileID + this%faceID
      bufsize = size(this%recv_buf)
      call MPI_irecv( this%recv_buf(1,1), bufsize, MPI_DOUBLE_PRECISION, &
        this%s_rank, tag, PRC_LOCAL_COMM_WORLD,                          &
        req_recv(req_counter), ierr)

      bufsize = size(this%send_buf)
      tag = 10 * this%s_tileID + abs(this%s_faceID)
      call MPI_isend( this%send_buf(1,1), bufsize, MPI_DOUBLE_PRECISION, &
       this%s_rank, tag, PRC_LOCAL_COMM_WORLD,                           &
       req_send(req_counter), ierr )
#ifdef GPU_AWARE_MPI
      !$acc end host_data
#endif
      
    else if ( this%s_rank == this%lcmesh%PRC_myrank ) then
#ifndef _OPENACC
      ! In the GPU version, these faces are copied together by copy_local_faces_gpu
      lccommdat_list(abs(this%s_faceID), this%s_tilelocalID)%recv_buf(:,:) &
        = this%send_buf(:,:)
#endif
    end if         
    
    return
  end subroutine LocalMeshCommData_SendRecv
#ifdef _OPENACC
  !> Make the list of faces whose destination is on the same process, used by copy_local_faces_gpu (GPU only)
  subroutine setup_local_face_list( this )
    implicit none
    class(MeshFieldCommBase), intent(inout) :: this

    integer :: n, f, l
    !-----------------------------------------------------------------------------

    this%nloc_comm = 0
    do n=1, this%mesh%LOCAL_MESH_NUM
    do f=1, this%nfaces_comm
      if ( is_local_face(f,n) ) this%nloc_comm = this%nloc_comm + 1
    end do
    end do
    if ( this%nloc_comm == 0 ) return

    allocate( this%loc_list(5,this%nloc_comm), this%loc_ofs(this%nloc_comm+1) )
    l = 0
    this%loc_ofs(1) = 0
    do n=1, this%mesh%LOCAL_MESH_NUM
    do f=1, this%nfaces_comm
      if ( is_local_face(f,n) ) then
        l = l + 1
        associate( cd => this%commdata_list(f,n) )
        this%loc_list(:,l) = (/ f, n, abs(cd%s_faceID), cd%s_tilelocalID, cd%Nnode_LCMeshFace /)
        this%loc_ofs(l+1) = this%loc_ofs(l) + cd%Nnode_LCMeshFace * this%field_num_tot
        end associate
      end if
    end do
    end do
    !$acc enter data copyin(this%loc_list, this%loc_ofs)
    return
  contains
    logical function is_local_face( f_, n_ )
      integer, intent(in) :: f_, n_
      is_local_face = ( this%commdata_list(f_,n_)%s_rank == this%commdata_list(f_,n_)%lcmesh%PRC_myrank ) &
                .and. ( this%commdata_list(f_,n_)%Nnode_LCMeshFace > 0 )
    end function is_local_face
  end subroutine setup_local_face_list

  !> Copy send_buf to recv_buf of the destination face for all the faces whose destination is on the same process
  subroutine copy_local_faces_gpu( this, commdata_list )
    implicit none
    class(MeshFieldCommBase), intent(in) :: this
    type(LocalMeshCommData), intent(inout) :: commdata_list(this%nfaces_comm, this%mesh%LOCAL_MESH_NUM)
    !-----------------------------------------------------------------------------
    if ( this%nloc_comm == 0 ) return
    call copy_local_faces_gpu_core( commdata_list, this%nfaces_comm, this%mesh%LOCAL_MESH_NUM, &
      this%nloc_comm, this%loc_list, this%loc_ofs )
    return
  end subroutine copy_local_faces_gpu

  !> Kernel of copy_local_faces_gpu: the (node, field) indices of all the faces are processed in a single loop
  subroutine copy_local_faces_gpu_core( commdata_list_, nf, nl, nloc, loc_list, loc_ofs )
    implicit none
    integer, intent(in) :: nf, nl, nloc
    type(LocalMeshCommData), intent(inout) :: commdata_list_(nf,nl)
    integer, intent(in) :: loc_list(5,nloc)
    integer, intent(in) :: loc_ofs(nloc+1)

    integer :: k, kk, l, ll, i, v, nn
    integer :: ntot
    !-----------------------------
    ntot = loc_ofs(nloc+1)
    !$acc parallel loop gang vector present(commdata_list_, loc_list, loc_ofs) private(l, kk, i, v, nn) async(1)
    do k=0, ntot-1
      l = 1
      !$acc loop seq
      do ll=2, nloc
        if ( k >= loc_ofs(ll) ) l = ll
      end do
      nn = loc_list(5,l)
      kk = k - loc_ofs(l)
      i = mod(kk, nn) + 1
      v = kk / nn + 1
      commdata_list_(loc_list(3,l),loc_list(4,l))%recv_buf(i,v) = commdata_list_(loc_list(1,l),loc_list(2,l))%send_buf(i,v)
    end do
    return
  end subroutine copy_local_faces_gpu_core
#endif

  !> Initialize persistent communication for sending halo data
!OCL SERIAL
  subroutine LocalMeshCommData_pc_init_send( this, &
    req_counter, req, tag,            &
    use_mpi_pc_fujisu_ext             )
    
    use scale_prc, only: &
      PRC_LOCAL_COMM_WORLD
    use mpi, only: &
      MPI_DOUBLE_PRECISION!, &
!      MPI_send_init
#ifdef __FUJITSU
    use mpi_ext, only: &
      FJMPI_Prequest_send_init
#endif
    implicit none

    class(LocalMeshCommData), intent(inout) :: this
    integer, intent(inout) :: req_counter
    integer, intent(inout) :: req(:)
    integer, intent(in) :: tag !< Tag of the message (see get_pc_tag)
    logical, intent(in) :: use_mpi_pc_fujisu_ext

    integer :: bufsize
    integer :: ierr
    !-------------------------------------------

    if ( this%s_rank /= this%lcmesh%PRC_myrank ) then
      req_counter = req_counter + 1

      bufsize = size(this%send_buf)

      if ( use_mpi_pc_fujisu_ext ) then
#ifdef __FUJITSU
        call FJMPI_Prequest_send_init( this%send_buf(1,1), bufsize, MPI_DOUBLE_PRECISION, &
          this%s_rank, tag, PRC_LOCAL_COMM_WORLD,                                         &
          req(req_counter), ierr )
#endif
      else

#ifdef GPU_AWARE_MPI
        !$acc host_data use_device(this%send_buf)
#endif
        call MPI_send_init( this%send_buf(1,1), bufsize, MPI_DOUBLE_PRECISION, &
          this%s_rank, tag, PRC_LOCAL_COMM_WORLD,                              &
          req(req_counter), ierr )
#ifdef GPU_AWARE_MPI
        !$acc end host_data
#endif
      end if
    end if         

    return
  end subroutine LocalMeshCommData_pc_init_send
  !> Initialize persistent communication for receiving halo data
!OCL SERIAL
  subroutine LocalMeshCommData_pc_init_recv( this, &
    req_counter, req, tag,            &
    use_mpi_pc_fujisu_ext             )
    
    use scale_prc, only: &
      PRC_LOCAL_COMM_WORLD
    use mpi, only: &
      MPI_DOUBLE_PRECISION!, &
!      MPI_recv_init
#ifdef __FUJITSU
    use mpi_ext, only: &
      FJMPI_Prequest_recv_init
#endif
    implicit none

    class(LocalMeshCommData), intent(inout) :: this
    integer, intent(inout) :: req_counter
    integer, intent(inout) :: req(:)
    integer, intent(in) :: tag !< Tag of the message (see get_pc_tag)
    logical, intent(in) :: use_mpi_pc_fujisu_ext
  
    integer :: bufsize
    integer :: ierr
    !-------------------------------------------

    if ( this%s_rank /= this%lcmesh%PRC_myrank ) then
      req_counter = req_counter + 1

      bufsize = size(this%recv_buf)

      if ( use_mpi_pc_fujisu_ext ) then
#ifdef __FUJITSU
        call FJMPI_Prequest_recv_init( this%recv_buf(1,1), bufsize, MPI_DOUBLE_PRECISION, &
          this%s_rank, tag, PRC_LOCAL_COMM_WORLD,                                         &
          req(req_counter), ierr )
#endif
      else 
#ifdef GPU_AWARE_MPI
        !$acc host_data use_device(this%recv_buf)
#endif
        call MPI_recv_init( this%recv_buf(1,1), bufsize, MPI_DOUBLE_PRECISION, &
          this%s_rank, tag, PRC_LOCAL_COMM_WORLD,                              &
          req(req_counter), ierr )
#ifdef GPU_AWARE_MPI
        !$acc end host_data
#endif
      end if
    end if         

    return
  end subroutine LocalMeshCommData_pc_init_recv

  !> Finalize an object to manage data communication of fields for a face on a local mesh
!OCL SERIAL
  subroutine LocalMeshCommData_Final( this )
    implicit none
    class(LocalMeshCommData), intent(inout) :: this
    !-----------------------------------------------------------------------------

    !$acc exit data delete(this%send_buf, this%recv_buf)
    deallocate( this%send_buf )
    deallocate( this%recv_buf )
    return
  end subroutine LocalMeshCommData_Final

end module scale_meshfieldcomm_base
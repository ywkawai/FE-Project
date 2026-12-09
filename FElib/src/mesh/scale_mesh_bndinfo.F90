!-------------------------------------------------------------------------------
!> module FElib / Mesh / Boundary information
!!
!! @par Description
!!      A module to manage boundary information of computational domain 
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_mesh_bndinfo
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_io
  use scale_prc

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedures
  !

  !> Derived type to manage boundary information of computational domain
  type, public :: MeshBndInfo
    integer, allocatable :: list(:)
    real(RP), allocatable :: val(:)
    character(len=H_SHORT) :: tag

    ! List of face nodes whose boundary type is one of the selected types (optional; see Set_facenode_list).
    ! A face node is given by the node index in an element (fnode_p) and the element index (fnode_ke).
    integer :: fnode_num = 0                 !< Number of the face nodes in the list
    integer, allocatable :: fnode_p(:)       !< Node index in an element (1:NfpTot)
    integer, allocatable :: fnode_ke(:)      !< Element index
    integer, allocatable :: fnode_type(:)    !< Boundary type ID
  contains
    procedure :: Init => MeshBndInfo_Init
    procedure :: Final => MeshBndInfo_Final
    procedure, private :: Set_by_ID => MeshBndInfo_set_by_ID
    procedure, private :: Set_by_name => MeshBndInfo_set_by_name
    generic :: Set => Set_by_ID, Set_by_name
    procedure :: Set_facenode_list => MeshBndInfo_set_facenode_list
  end type MeshBndInfo
  
  public :: BndType_NameToID

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  character(len=*), public , parameter :: BND_TYPE_NOSPEC_NAME  = 'NONSPEC'
  integer, public, parameter :: BND_TYPE_NOSPEC_ID              = 0
  character(len=*), public, parameter :: BND_TYPE_PERIODIC_NAME = 'PERIODIC'
  integer, public, parameter  :: BND_TYPE_PERIODIC_ID           = 1
  character(len=*), public, parameter  :: BND_TYPE_SLIP_NAME    = 'SLIP'
  integer, public, parameter :: BND_TYPE_SLIP_ID                = 2
  character(len=*), public, parameter  :: BND_TYPE_NOSLIP_NAME  = 'NOSLIP'
  integer, public, parameter:: BND_TYPE_NOSLIP_ID               = 3
  character(len=*), public , parameter :: BND_TYPE_ADIABAT_NAME = 'ADIABATIC'
  integer, public, parameter :: BND_TYPE_ADIABAT_ID             = 4
  character(len=*), public , parameter :: BND_TYPE_FIXVAL_NAME  = 'FIXVAL'
  integer, public, parameter :: BND_TYPE_FIXVAL_ID              = 5

  !-----------------------------------------------------------------------------
  !
  !++ Private procedures
  !
  !-------------------
 
contains
  !> Initialize an object to manage boundary information
!OCL SERIAL
  subroutine MeshBndInfo_Init(this, list_size, tag)
    use scale_const, only: &
      UNDEF8 => CONST_UNDEF8
    implicit none
    class(MeshBndInfo), intent(inout) :: this
    integer, intent(in) :: list_size
    character(*), optional, intent(in) :: tag

    integer :: i
    !------------------------------------------------------

    allocate( this%list(list_size) )
    allocate( this%val(list_size) )
    !$acc enter data create( this%list, this%val )

    !$omp parallel do
    do i = 1, list_size
      this%list(i) = BND_TYPE_NOSPEC_ID
      this%val(i)  = UNDEF8
    end do

    if (present(tag)) then
      this%tag = tag
    else
      this%tag = ''
    end if

    this%fnode_num = 0
    
    return
  end subroutine MeshBndInfo_Init

  !> Finalize an object to manage boundary information
!OCL SERIAL
  subroutine MeshBndInfo_Final(this)
    implicit none
    class(MeshBndInfo), intent(inout) :: this
    !------------------------------------------------------

    if (allocated(this%list)) then
      !$acc exit data delete(this%list)
      deallocate(this%list)
    end if
    if (allocated(this%val)) then
      !$acc exit data delete(this%val)
      deallocate(this%val)
    end if
    if (allocated(this%fnode_p)) then
      !$acc exit data delete(this%fnode_p, this%fnode_ke, this%fnode_type)
      deallocate(this%fnode_p, this%fnode_ke, this%fnode_type)
    end if
    this%fnode_num = 0
    return
  end subroutine MeshBndInfo_Final  

!OCL SERIAL
  subroutine MeshBndInfo_set_by_ID(this, is, ie, bnd_type_id, val)
    implicit none
    class(MeshBndInfo), intent(inout) :: this
    integer, intent(in) :: is
    integer, intent(in) :: ie
    integer, intent(in) :: bnd_type_id
    real(RP), intent(in), optional :: val
    !------------------------------------------------------

    this%list(is:ie) = bnd_type_id
    !$acc update device( this%list(is:ie) )
    if ( present(val) ) then
      this%val(is:ie) = val
      !$acc update device( this%val(is:ie) )
    end if

    return
  end subroutine MeshBndInfo_set_by_ID

!OCL SERIAL
  subroutine MeshBndInfo_set_by_name(this, is, ie, bnd_type_name, val)
    implicit none
    class(MeshBndInfo), intent(inout) :: this
    integer, intent(in) :: is
    integer, intent(in) :: ie
    character(*), intent(in) :: bnd_type_name
    real(RP), intent(in), optional :: val

    integer :: bnd_type_id
    !------------------------------------------------------
    bnd_type_id = BndType_NameToID(bnd_type_name)
    call MeshBndInfo_set_by_ID(this, is, ie, bnd_type_id, val)

    return
  end subroutine MeshBndInfo_set_by_name

!> Make the list of face nodes whose boundary type is one of bnd_type_ids
!!
!! A face node i = p + (ke-1)*NfpTot is on the boundary when vmapP(i) points to a boundary (halo) node,
!! i.e., vmapP(i) > Np_interior; its boundary type is list(vmapP(i) - Np_interior).
!OCL SERIAL
  subroutine MeshBndInfo_set_facenode_list(this, bnd_type_ids, vmapP, NfpTot, Ne, Np_interior)
    implicit none
    class(MeshBndInfo), intent(inout) :: this
    integer, intent(in) :: bnd_type_ids(:)  !< Boundary type IDs to be selected
    integer, intent(in) :: NfpTot           !< Number of face nodes in an element
    integer, intent(in) :: Ne               !< Number of elements
    integer, intent(in) :: vmapP(NfpTot,Ne) !< Map from face nodes to exterior nodes
    integer, intent(in) :: Np_interior      !< Number of nodes in the interior elements (Np * NeE)

    integer :: p, ke, ib, pass, btype
    !------------------------------------------------------

    if (allocated(this%fnode_p)) then
      !$acc exit data delete(this%fnode_p, this%fnode_ke, this%fnode_type)
      deallocate(this%fnode_p, this%fnode_ke, this%fnode_type)
    end if

    ! 1st pass: count the face nodes; 2nd pass: store them
    do pass=1, 2
      this%fnode_num = 0
      do ke=1, Ne
      do p=1, NfpTot
        ib = vmapP(p,ke) - Np_interior
        if ( ib > 0 ) then
          btype = this%list(ib)
          if ( any( bnd_type_ids(:) == btype ) ) then
            this%fnode_num = this%fnode_num + 1
            if ( pass == 2 ) then
              this%fnode_p   (this%fnode_num) = p
              this%fnode_ke  (this%fnode_num) = ke
              this%fnode_type(this%fnode_num) = btype
            end if
          end if
        end if
      end do
      end do
      if ( pass == 1 ) &
        allocate( this%fnode_p(this%fnode_num), this%fnode_ke(this%fnode_num), this%fnode_type(this%fnode_num) )
    end do
    !$acc enter data copyin(this%fnode_p, this%fnode_ke, this%fnode_type)
    !$acc update device(this%fnode_num)

    return
  end subroutine MeshBndInfo_set_facenode_list

!OCL SERIAL
  function BndType_NameToID(bnd_type_name) result(bnd_type_id)
    implicit none
    character(*), intent(in) :: bnd_type_name

    integer :: bnd_type_id
    !------------------------------------------------------

    select case(trim(bnd_type_name))
    case (BND_TYPE_NOSPEC_NAME)
      bnd_type_id = BND_TYPE_NOSPEC_ID
    case (BND_TYPE_PERIODIC_NAME)
      bnd_type_id = BND_TYPE_PERIODIC_ID
    case (BND_TYPE_SLIP_NAME)
      bnd_type_id = BND_TYPE_SLIP_ID
    case (BND_TYPE_NOSLIP_NAME)
      bnd_type_id = BND_TYPE_NOSLIP_ID
    case (BND_TYPE_ADIABAT_NAME)
      bnd_type_id = BND_TYPE_ADIABAT_ID
    case (BND_TYPE_FIXVAL_NAME)
      bnd_type_id = BND_TYPE_FIXVAL_ID      
    case default
      LOG_ERROR('BndType_NameToID ',*) trim(bnd_type_name) // ' is not supported. Check!'
      call PRC_abort
    end select

    return
  end function BndType_NameToID 

end module scale_mesh_bndinfo
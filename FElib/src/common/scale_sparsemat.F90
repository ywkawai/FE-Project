!-------------------------------------------------------------------------------
!> Module common / sparsemat
!!
!! @par Description
!!          A module to treat sparse matrix and the associated operations
!!
!! @author Yuta Kawai, Xuanzhengbo Ren, and Team SCALE
!!
!<
#include "scaleFElib.h"
module scale_sparsemat
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prc
  use scale_const, only:    &
    UNDEF8 => CONST_UNDEF8, &
    CONST_EPS
  
  !-----------------------------------------------------------------------------
  implicit none
  private

  !-----------------------------------------------------------------------------
  !
  !++ Public type & procedure
  !  

  !> Derived type to manage a sparse matrix
  type, public :: sparsemat
    integer :: M                      !< Number of row of original matrix
    integer :: N                      !< Number of column of original matrix
    integer :: nnz                    !< Number of nonzero of the matrix
    real(RP), allocatable :: val(:)   !< Array storing the values of the nonzeros
    integer, allocatable :: colIdx(:) !< Array saving the column indices of the nonzeros

    ! for CSR format
    integer, allocatable :: rowPtr(:) !< Array saving the start and end pointers of the nonzeros of the rows.
    integer :: rowPtrSize             !< Size of rowPtr

    ! for ELL format
    integer :: col_size               !< Size of column of compressed matrix for ELL format (maximum number of nonzeros in a row)

    integer, private :: storage_format_id      !< Number of row of original matrix
  contains
    procedure, public :: Init => sparsemat_Init
    procedure, public :: Final => sparsemat_Final
    procedure, public :: Print => sparsemat_Print
    procedure, public :: ReplaceVal => sparsemat_ReplceVal
    procedure, public :: GetVal => sparsemat_GetVal
    procedure, public :: GetStorageFormatId => sparsemat_get_storage_format_id
  end type sparsemat

  interface sparsemat_matmul
    module procedure sparsemat_matmul1
    module procedure sparsemat_matmul1_2
    module procedure sparsemat_matmul2
  end interface
  public :: sparsemat_matmul

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public, parameter :: SPARSEMAT_STORAGE_TYPEID_CSR = 1  !< Storage format ID for CSR format
  integer, public, parameter :: SPARSEMAT_STORAGE_TYPEID_ELL = 2  !< Storage format ID for ELL format

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: sparsemat_matmul_CSR_1
  private :: sparsemat_matmul_CSR_2
  private :: sparsemat_matmul_ELL_1
  private :: sparsemat_matmul_ELL_2

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  
  !-----------------------------------------------------------------------------

contains
  !> Initialize an object to manage a sparse matrix
!OCL SERIAL
  subroutine sparsemat_Init( this, mat, &
      EPS, storage_format )
    implicit none

    class(SparseMat), intent(inout) :: this
    real(RP), intent(in) :: mat(:,:)
    real(RP), optional, intent(in) :: EPS
    character(len=*), optional, intent(in) :: storage_format

    integer :: i
    integer :: j
    integer :: l

    integer :: val_counter
    integer :: rowptr_counter
    
    real(DP) :: tmp_val(size(mat)+1)
    integer :: tmp_colInd(size(mat)+1)
    integer :: tmp_rowptr(0:size(mat,1)+1)

    real(RP) :: EPS_
    character(len=H_MID) :: storage_format_

    integer :: row_nonzero_counter(size(mat,1))
    integer :: col_size_l
    !--------------------------------------------------------------------------- 
 
    !$acc enter data create(this)

    this%M = size(mat,1)
    this%N = size(mat,2)

    val_counter     = 1
    rowptr_counter  = 1
    tmp_rowptr(1)   = 1
    tmp_val(:)      = 0.0_RP

    if (present(EPS)) then
      EPS_ = EPS
    else
      EPS_ = CONST_EPS * 500.0_RP ! ~ 1x10^-13
    end if

    if (present(storage_format)) then
      storage_format_ = storage_format
    else
      storage_format_ = 'CSR'
    end if

    select case (storage_format_)
    case ('CSR')
      this%storage_format_id = SPARSEMAT_STORAGE_TYPEID_CSR

      do i=1, this%M
        do j=1, this%N
          if ( abs(mat(i,j)) > EPS_ ) then
            tmp_val(val_counter) = mat(i,j)
            tmp_colInd(val_counter) = j
            val_counter = val_counter + 1
          end if
        end do
        rowptr_counter = rowptr_counter + 1
        tmp_rowptr(rowptr_counter) = val_counter
      end do
    case ('ELL')
      this%storage_format_id = SPARSEMAT_STORAGE_TYPEID_ELL

      do i=1, this%M
        row_nonzero_counter(i) = 0
        do j=1, this%N
          if ( abs(mat(i,j)) >= EPS_ ) &
            row_nonzero_counter(i) = row_nonzero_counter(i) + 1
        end do
      end do
      this%col_size = maxval(row_nonzero_counter(:))
      val_counter   = this%M * this%col_size

      tmp_val(:)    = 0.0_RP
      tmp_colInd(:) = -1
      do i=1, this%M
        col_size_l = 0
        do j=1,this%N
          if ( abs(mat(i,j)) >= EPS_ ) then
              col_size_l = col_size_l + 1
              l = i+(col_size_l-1)*this%M
              tmp_val   (l) = mat(i,j)   
              tmp_colInd(l) = j
          end if
        end do
      end do
    case default
      LOG_ERROR("SparseMat_Init",*) 'Not appropriate names of storage format. Check!', trim(storage_format_)
      call PRC_abort
    end select

    this%nnz = val_counter
    allocate( this%val(val_counter) )
    allocate( this%colIdx(val_counter) )
    this%val(:)    = tmp_val   (1:val_counter)
    this%colIdx(:) = tmp_colInd(1:val_counter)

    select case (storage_format_)
    case ('CSR')
      allocate( this%rowPtr(rowptr_counter) )
      this%rowPtr(:) = tmp_rowptr(1:rowptr_counter)
      !$acc enter data copyin( this%rowPtr )
      !$acc enter data attach( this%rowPtr )
      this%rowPtrSize = rowptr_counter
    case('ELL')
      ! Padding (the value is 0): use the last column stored in the same row, or 1 for an empty row
      do j=1, this%col_size
      do i=1, this%M
        l = i + (j-1)*this%M
        if (this%colIdx(l) == -1) then
          if (j == 1) then
            this%colIdx(l) = 1
          else
            this%colIdx(l) = this%colIdx(l-this%M)
          end if
        end if
      end do
      end do
    end select
    !$acc enter data copyin( this%val, this%colIdx )
    !$acc enter data attach( this%val, this%colIdx )

    !$acc update device( this%M, this%N, this%nnz, this%rowPtrSize, this%storage_format_id, this%col_size )

    !write(*,*) "--- Mat ------"
    !write(*,*) "shape:", shape(mat)
    !write(*,*) "size:", size(mat)
    ! do j=1, size(mat,2)
    !    write(*,*) mat(:,j)
    ! end do
    !write(*,*) "--- Compressed Mat ------"
    !write(*,*) "shape (Mat, colInd, rowPtr):", &
    !  & shape(this%val), shape(this%colInd), shape(this%rowPtr)
    ! write(*,*) "val:", this%val(:)
    ! write(*,*) "colInd:", this%colInd(:)
    ! write(*,*) "rowPtr:", this%rowPtr(:)

    return
  end subroutine sparsemat_Init

  !> Finalize an object to manage a sparse matrix
!OCL SERIAL
  subroutine sparsemat_Final(this)
    implicit none
    class(SparseMat), intent(inout) :: this
    !--------------------------------------------------------------------------- 

    !$acc exit data detach( this%val, this%colIdx )
    !$acc exit data delete( this%val, this%colIdx )
    deallocate( this%val )
    deallocate( this%colIdx )
    
    select case( this%storage_format_id )
    case( SPARSEMAT_STORAGE_TYPEID_CSR )
      !$acc exit data detach( this%rowPtr )
      !$acc exit data delete( this%rowPtr )
      deallocate( this%rowPtr )
    end select

    !$acc exit data delete( this )

    !write(*,*) "--- Finalize sparsemat ---"
    return
  end subroutine sparsemat_Final

  function sparsemat_GetVal(A, i, j) result(v)
    class(sparsemat), intent(in) :: A
    integer, intent(in) :: i, j

    real(DP) ::v
    integer :: n
    integer :: jj
    !--------------------------------------------------------------------------- 

    v = UNDEF8
    select case( A%storage_format_id )
    case( SPARSEMAT_STORAGE_TYPEID_CSR )
      do n=A%rowPtr(i),A%rowPtr(i+1)-1
        if (A%colIdx(n) == j) then
          v = A%val(n); exit
        end if
      end do
    case ( SPARSEMAT_STORAGE_TYPEID_ELL )
      do jj=1, A%col_size
        n = i + (jj-1)*A%M
        if (A%colIdx(n) == j) then
          v = A%val(n); exit
        end if
      end do
    end select

    return
  end function sparsemat_GetVal

  subroutine sparsemat_ReplceVal(A, i, j, v)
    
    class(sparsemat), intent(inout) :: A
    integer, intent(in) :: i, j
    real(RP), intent(in) ::v

    integer :: n
    integer :: jj
    !--------------------------------------------------------------------------- 

    select case ( A%storage_format_id )
    case ( SPARSEMAT_STORAGE_TYPEID_CSR )
      do n=A%rowPtr(i),A%rowPtr(i+1)-1
        if (A%colIdx(n) == j) then
          A%val(n) = v; exit
        end if
      end do
    case ( SPARSEMAT_STORAGE_TYPEID_ELL )
      do jj=1, A%col_size
        n = i + (jj-1)*A%M
        if (A%colIdx(n) == j) then
          A%val(n) = v; exit
        end if
      end do
    end select

    return
  end subroutine sparsemat_ReplceVal

  subroutine sparsemat_print(A)
    implicit none
    class(sparsemat), intent(in) :: A

    real(RP) :: row_val(A%N)
    integer :: p
    integer :: j1, j2
    !--------------------------------------------------------------------------- 

    write(*,*) "-- print matrix:"
    write(*,'(a,i5,a,i5)') "orginal matrix shape:", A%M, 'x', A%N
    write(*,'(a,i5)') "size of compressed matrix:", A%nnz
    select case ( A%storage_format_id )
    case ( SPARSEMAT_STORAGE_TYPEID_CSR )
      write(*,*) "rowPtr:", A%rowPtr(:)
    end select
    write(*,*) "colInd:", A%colIdx(:)
    write(*,*) "val:"

    select case ( A%storage_format_id )
    case ( SPARSEMAT_STORAGE_TYPEID_CSR )
      j1 = A%rowPtr(1)
      do p=1, A%rowPtrSize-1
        j2 = A%rowPtr(p+1)
        row_val(:) = 0.0_RP
        row_val(A%colIdx(j1:j2-1)) = A%val(j1:j2-1)
        write(*,*) row_val(:)
        j1 = j2
      end do
    case ( SPARSEMAT_STORAGE_TYPEID_ELL )
      do p=1, A%M
        row_val(:) = 0.0_RP
        do j1=1, A%col_size
          j2 = p + (j1-1)*A%M
          row_val(A%colIdx(j2)) = row_val(A%colIdx(j2)) + A%val(j2) ! The column of the padding is that of a stored value
        end do
        write(*,*) row_val(:)
      end do
    end select

    return
  end subroutine sparsemat_print

  function sparsemat_get_storage_format_id( A ) result(id)
    implicit none
    class(sparsemat), intent(in) :: A
    real(RP) :: id
    !------------------------------------------------------

    id = A%storage_format_id
    return 
  end function sparsemat_get_storage_format_id

  !> Matrix-vector multiplication for a sparse matrix
!OCL SERIAL  
  subroutine sparsemat_matmul1(A, b, c)
    implicit none

    type(sparsemat), intent(in) :: A
    real(RP), intent(in ) :: b(:)
    real(RP), intent(out) :: c(A%M)

    !--------------------------------------------------------------------------- 

    !$acc routine vector

    select case( A%storage_format_id )
    case( SPARSEMAT_STORAGE_TYPEID_CSR )
      call sparsemat_matmul_CSR_1( A%val, A%colIdx, A%rowPtr, b, c, &
        A%M, A%N, A%nnz, A%rowPtrSize                          )
    case( SPARSEMAT_STORAGE_TYPEID_ELL )
      call sparsemat_matmul_ELL_1( A%val, A%colIdx, b, c,           &
        A%M, A%N, A%nnz, A%col_size                            )
    end select

    return
  end subroutine sparsemat_matmul1

  !> Matrix-vector multiplication for a sparse matrix with two vectors
  !! This routine computes c = A * (b1 .* b2), where .* is the element-wise multiplication.
!OCL SERIAL  
  subroutine sparsemat_matmul1_2(A, b1, b2, c)
    implicit none

    type(sparsemat), intent(in) :: A
    real(RP), intent(in ) :: b1(:)
    real(RP), intent(in ) :: b2(:)
    real(RP), intent(out) :: c(A%M)

    !--------------------------------------------------------------------------- 

    !$acc routine vector

    select case( A%storage_format_id )
    case( SPARSEMAT_STORAGE_TYPEID_CSR )
      call sparsemat_matmul_CSR_1_2( A%val, A%colIdx, A%rowPtr, b1, b2, c, &
        A%M, A%N, A%nnz, A%rowPtrSize                          )
    case( SPARSEMAT_STORAGE_TYPEID_ELL )
      call sparsemat_matmul_ELL_1_2( A%val, A%colIdx, b1, b2, c, &
        A%M, A%N, A%nnz, A%col_size                              )
    end select

    return
  end subroutine sparsemat_matmul1_2

  !> Matrix-matrix multiplication for a sparse matrix
!OCL SERIAL  
  subroutine sparsemat_matmul2(A, b, c)
    implicit none

    type(sparsemat), intent(in) :: A
    real(RP), intent(in ) :: b(:,:)
    real(RP), intent(out) :: c(size(b,1),A%M)

    !--------------------------------------------------------------------------- 

    select case( A%storage_format_id )
    case( SPARSEMAT_STORAGE_TYPEID_CSR )
      call sparsemat_matmul_CSR_2( A%val, A%colIdx, A%rowPtr, b, c, &
        A%M, A%N, A%nnz, A%rowPtrSize, size(b,1)               )
    case( SPARSEMAT_STORAGE_TYPEID_ELL )
      call sparsemat_matmul_ELL_2( A%val, A%colIdx, b, c,           &
        A%M, A%N, A%nnz, A%col_size, size(b,1)                 )
    end select

    return
  end subroutine sparsemat_matmul2

!--- private ----------------------------------------------

  !> Matrix-vector multiplication for a sparse matrix in CSR format
!OCL SERIAL
  subroutine sparsemat_matmul_CSR_1(A, col_Ind, rowPtr, b, c, M, N, buf_size, rowPtr_size)
    implicit none

    integer, intent(in) :: M
    integer, intent(in) :: N
    integer, intent(in) :: buf_size
    integer, intent(in) :: rowPtr_size
    real(RP), intent(in) :: A(buf_size)
    integer, intent(in) :: col_Ind(buf_size)
    integer, intent(in) :: rowPtr(rowPtr_size)
    real(RP), intent(in ) :: b(N)
    real(RP), intent(out) :: c(M)

    integer :: p, j
    integer :: j1, j2
    real(RP) :: s

    !--------------------------------------------------------------------------- 

    !$acc routine vector
  
    !call mkl_dcsrgemv( 'N', rowPtr_size-1, A, rowPtr, col_Ind, b, c)

    !$acc loop vector
    do p=1, rowPtr_size-1
       j1 = rowPtr(p)
       j2 = rowPtr(p+1) 
       s = 0.0_RP
       do j=j1, j2-1
          s = s + A(j) * b(col_Ind(j))
       end do
       c(p) = s
    end do

    return
  end subroutine sparsemat_matmul_CSR_1

  !> Matrix-vector multiplication for a sparse matrix in CSR format with two vectors
  !! This routine computes c = A * (b1 .* b2), where .* is the element-wise multiplication.
!OCL SERIAL
  subroutine sparsemat_matmul_CSR_1_2(A, col_Ind, rowPtr, b1, b2, c, M, N, buf_size, rowPtr_size)
    implicit none

    integer, intent(in) :: M
    integer, intent(in) :: N
    integer, intent(in) :: buf_size
    integer, intent(in) :: rowPtr_size
    real(RP), intent(in) :: A(buf_size)
    integer, intent(in) :: col_Ind(buf_size)
    integer, intent(in) :: rowPtr(rowPtr_size)
    real(RP), intent(in ) :: b1(N)
    real(RP), intent(in ) :: b2(N)
    real(RP), intent(out) :: c(M)

    integer :: p, j
    integer :: j1, j2
    real(RP) :: s

    !--------------------------------------------------------------------------- 

    !$acc routine vector
  
    !call mkl_dcsrgemv( 'N', rowPtr_size-1, A, rowPtr, col_Ind, b, c)

    !$acc loop vector
    do p=1, rowPtr_size-1
       j1 = rowPtr(p)
       j2 = rowPtr(p+1) 
       s = 0.0_RP
       do j=j1, j2-1
          s = s + A(j) * b1(col_Ind(j)) * b2(col_Ind(j))
       end do
       c(p) = s
    end do

    return
  end subroutine sparsemat_matmul_CSR_1_2

  !> Matrix-matrix multiplication for a sparse matrix in CSR format
!OCL SERIAL
  subroutine sparsemat_matmul_CSR_2(A, col_Ind, rowPtr, b, c, M, N, buf_size, rowPtr_size, NQ)
    implicit none

    integer, intent(in) :: M
    integer, intent(in) :: N
    integer, intent(in) :: NQ
    integer, intent(in) :: buf_size
    integer, intent(in) :: rowPtr_size
    real(RP), intent(in) :: A(buf_size)
    integer, intent(in) :: col_Ind(buf_size)
    integer, intent(in) :: rowPtr(rowPtr_size)
    real(RP), intent(in ) :: b(NQ,N)
    real(RP), intent(out) :: c(NQ,M)

    integer :: p, j
    integer :: j1, j2

    !--------------------------------------------------------------------------- 

    !call mkl_dcsrgemv( 'N', rowPtr_size-1, A, rowPtr, col_Ind, b, c)
    j1 = rowPtr(1)
    c(:,:) = 0.0_RP
    do p=1, rowPtr_size-1
      j2 = rowPtr(p+1) 
      do j=j1, j2-1
        c(:,p) = c(:,p) + A(j) * b(:,col_Ind(j))
      end do
      j1 = j2
    end do

    return
  end subroutine sparsemat_matmul_CSR_2

  !> Matrix-vector multiplication for a sparse matrix in ELL format
!OCL SERIAL
  subroutine sparsemat_matmul_ELL_1(A, col_Ind, b, c, M, N, buf_size, col_size)
    implicit none

    integer, intent(in) :: M
    integer, intent(in) :: N
    integer, intent(in) :: buf_size
    integer, intent(in) :: col_size
    real(RP), intent(in) :: A(buf_size)
    integer, intent(in) :: col_Ind(buf_size)
    real(RP), intent(in ) :: b(N)
    real(RP), intent(out) :: c(M)

    integer :: k, kk, i
    integer :: j_ptr
    !--------------------------------------------------------------------------- 

    !$acc routine vector

#ifdef _OPENACC
    !$acc loop vector
    do i=1, M
      c(i) = 0.0_RP
    end do
#else
    c(:) = 0.0_RP
#endif

    do k=1, col_size
      kk = M * (k-1)
      !$acc loop vector
      do i=1, M
        j_ptr = kk + i        
        c(i) = c(i) + A(j_ptr) * b(col_Ind(j_ptr))
      end do
    end do

    return
  end subroutine sparsemat_matmul_ELL_1

  !> Matrix-vector multiplication for a sparse matrix in ELL format with two vectors
  !! This routine computes c = A * (b1 .* b2), where .* is the element-wise multiplication.
!OCL SERIAL
  subroutine sparsemat_matmul_ELL_1_2(A, col_Ind, b1, b2, c, M, N, buf_size, col_size)
    implicit none

    integer, intent(in) :: M
    integer, intent(in) :: N
    integer, intent(in) :: buf_size
    integer, intent(in) :: col_size
    real(RP), intent(in) :: A(buf_size)
    integer, intent(in) :: col_Ind(buf_size)
    real(RP), intent(in ) :: b1(N)
    real(RP), intent(in ) :: b2(N)
    real(RP), intent(out) :: c(M)

    integer :: k, kk, i
    integer :: j_ptr
    !--------------------------------------------------------------------------- 

    !$acc routine vector

#ifdef _OPENACC
    !$acc loop vector
    do i=1, M
      c(i) = 0.0_RP
    end do
#else
    c(:) = 0.0_RP
#endif

    do k=1, col_size
      kk = M * (k-1)
      !$acc loop vector
      do i=1, M
        j_ptr = kk + i        
        c(i) = c(i) + A(j_ptr) * b1(col_Ind(j_ptr)) * b2(col_Ind(j_ptr))
      end do
    end do

    return
  end subroutine sparsemat_matmul_ELL_1_2

  !> Matrix-matrix multiplication for a sparse matrix in ELL format
!OCL SERIAL
  subroutine sparsemat_matmul_ELL_2(A, col_Ind, b, c, M, N, buf_size, col_size, NQ)
    implicit none

    integer, intent(in) :: M
    integer, intent(in) :: N
    integer, intent(in) :: buf_size
    integer, intent(in) :: col_size
    integer, intent(in) :: NQ
    real(RP), intent(in) :: A(buf_size)
    integer, intent(in) :: col_Ind(buf_size)
    real(RP), intent(in ) :: b(NQ,N)
    real(RP), intent(out) :: c(NQ,M)

    integer :: k, kk, i
    integer :: j_ptr
    !--------------------------------------------------------------------------- 

    c(:,:) = 0.0_RP
    do k=1, col_size
      kk = M * (k-1)
      do i=1, M
        j_ptr = kk + i        
        c(:,i) = c(:,i) + A(j_ptr) * b(:,col_Ind(j_ptr))
      end do
    end do

    return
  end subroutine sparsemat_matmul_ELL_2

end module scale_sparsemat


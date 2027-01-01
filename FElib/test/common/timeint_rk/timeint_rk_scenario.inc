!-------------------------------------------------------------------------------
!> Scenario runner for the unit test of the RK module (included in mod_timeint_rk_scenario*.f90)
!!
!! A scenario advances NV variables for several steps in the same way as the dynamical core drivers
!! (StoreVar0, StoreImplicit, and Advance / Advance_varlist / Advance_trcvar at each stage), and records:
!!  - info: nstage, tend_buf_size, tend_buf_indmap(:) and Get_implicit_diagfac(:)
!!  - q after StoreImplicit, var0, and q after the advance at each stage (only q after the advance for explicit schemes)
!! The records are stored in the order of varID, so that they do not depend on the order of varIDs.
!! The tendencies are pointwise functions of q, so that the results at the interior points do not depend on
!! the number of dimensions and the index ranges.
!!
!! Requires: the types timeint_rk and timeint_rk_var, and the kind RP
!<
  implicit none
  private

  public :: scen_run
  public :: scen_expected_partial

  integer, parameter :: N1 = 6, N2 = 5, N3 = 4
  integer, parameter :: N23 = N2 * N3
  integer, parameter :: NT = N1 * N23
  real(RP), parameter :: DT = 0.05_RP

contains

  !> Run a scenario and return the records
  !!
  !! @param tname Name of the RK scheme
  !! @param path 'advance' (Advance for each variable), 'varlist' (Advance_varlist) or 'trcvar' (Advance_trcvar for each variable)
  !! @param ndim Number of dimensions of the arrays (1, 2 or 3)
  !! @param partial If true, the loops are done for the interior points (one or two halo points at each side)
  !! @param store_var0 If true, StoreVar0 is called at the beginning of each step (IMEX schemes)
  !! @param varIDs Order of the variables passed to the RK module (permutation of 1..NV)
  !! @param nstep Number of steps
  !! @param hist Records
!OCL SERIAL
  subroutine scen_run( tname, path, ndim, partial, store_var0, varIDs, nstep, hist )
    implicit none
    character(*), intent(in) :: tname
    character(*), intent(in) :: path
    integer, intent(in) :: ndim
    logical, intent(in) :: partial
    logical, intent(in) :: store_var0
    integer, intent(in) :: varIDs(:)
    integer, intent(in) :: nstep
    real(RP), allocatable, intent(out) :: hist(:)

    type(timeint_rk) :: tint
    type(timeint_rk_var) :: vl(size(varIDs))
    real(RP), allocatable, target :: q1(:,:), q2(:,:,:), q3(:,:,:,:)
    real(RP), allocatable, target :: d1(:,:), d2(:,:,:), d3(:,:,:,:) ! density (1: DDENS, 2: DDENS0, 3: DENS_hyd)
    real(RP) :: qf(NT,size(varIDs)), tf(NT,size(varIDs)), v0f(NT,size(varIDs))
    real(RP) :: df(NT,3)
    logical :: mask(NT)
    integer :: NV
    integer :: is, ie, js, je, ks, ke
    integer :: n, s, iv, ind, ninfo, nrec, pos
    real(RP) :: fac, tn
    !------------------------------------------

    NV = size(varIDs)
    call scen_ranges( ndim, partial, is, ie, js, je, ks, ke )
    call scen_mask( ndim, partial, mask )

    allocate( q1(NT,NV), q2(N1,N23,NV), q3(N1,N2,N3,NV) )
    allocate( d1(NT,3), d2(N1,N23,3), d3(N1,N2,N3,3) )
    call scen_init_q( qf )
    q1(:,:) = qf(:,:)
    q2(:,:,:) = reshape( qf, (/ N1, N23, NV /) )
    q3(:,:,:,:) = reshape( qf, (/ N1, N2, N3, NV /) )
    d1(:,:) = 0.0_RP; d2(:,:,:) = 0.0_RP; d3(:,:,:,:) = 0.0_RP

    select case( ndim )
    case( 1 )
      call tint%Init( tname, DT, NV, 1, (/ NT /) )
    case( 2 )
      call tint%Init( tname, DT, NV, 2, (/ N1, N23 /) )
    case( 3 )
      call tint%Init( tname, DT, NV, 3, (/ N1, N2, N3 /) )
    end select
    do iv=1, NV
      vl(iv)%var1D => q1(:,varIDs(iv))
      vl(iv)%var2D => q2(:,:,varIDs(iv))
      vl(iv)%var3D => q3(:,:,:,varIDs(iv))
    end do

    ninfo = 2 + 2 * tint%nstage
    if ( tint%imex_flag ) then
      nrec = 3 * nstep * tint%nstage
    else
      nrec = nstep * tint%nstage
    end if
    allocate( hist(ninfo + nrec * NT * NV) )
    hist(1) = real( tint%nstage, RP )
    hist(2) = real( tint%tend_buf_size, RP )
    do s=1, tint%nstage
      hist(2+s) = real( tint%tend_buf_indmap(s), RP )
      if ( tint%imex_flag ) then
        hist(2+tint%nstage+s) = tint%Get_implicit_diagfac(s)
      else
        hist(2+tint%nstage+s) = 0.0_RP
      end if
    end do
    pos = ninfo

    !$acc data copy( q1, q2, q3, d1, d2, d3 )
    do n=1, nstep
      tn = DT * real( n - 1, RP )

      if ( store_var0 ) then
        do iv=1, NV
          call scen_store_var0( varIDs(iv) )
        end do
      end if

      do s=1, tint%nstage
        ind = tint%tend_buf_indmap(s)

        !-- implicit part
        if ( tint%imex_flag ) then
          fac = tint%Get_implicit_diagfac(s)
          call scen_get_q( qf )
          call scen_tend_im( tf, qf, fac )
          call scen_set_tend( tf, .true. )
          do iv=1, NV
            call scen_store_impl( s, varIDs(iv) )
          end do
          call scen_get_q( qf )
          call scen_record( qf )
          call scen_get_var0( v0f )
          call scen_record( v0f )
        end if

        !-- explicit part
        call scen_get_q( qf )
        call scen_tend_ex( tf, qf )
        call scen_set_tend( tf, .false. )
        select case( path )
        case( 'advance' )
          do iv=1, NV
            call scen_advance( s, varIDs(iv) )
          end do
        case( 'varlist' )
          call scen_advance_varlist( s )
        case( 'trcvar' )
          call scen_dens( df(:,2), tn )
          call scen_dens( df(:,1), tn + DT * real( s, RP ) / real( tint%nstage, RP ) )
          call scen_dens_hyd( df(:,3) )
          call scen_set_dens( df )
          do iv=1, NV
            call scen_advance_trcvar( s, varIDs(iv) )
          end do
        end select
        call scen_get_q( qf )
        call scen_record( qf )
      end do
    end do
    !$acc end data

    call tint%Final()
    return

  contains

    subroutine scen_record( a )
      real(RP), intent(in) :: a(NT,NV)
      hist(pos+1:pos+NT*NV) = reshape( a, (/ NT*NV /) )
      pos = pos + NT * NV
    end subroutine scen_record

    subroutine scen_get_q( a )
      real(RP), intent(out) :: a(NT,NV)
      select case( ndim )
      case( 1 )
        !$acc update host( q1 )
        a(:,:) = q1(:,:)
      case( 2 )
        !$acc update host( q2 )
        a(:,:) = reshape( q2, (/ NT, NV /) )
      case( 3 )
        !$acc update host( q3 )
        a(:,:) = reshape( q3, (/ NT, NV /) )
      end select
    end subroutine scen_get_q

    !> var0 at the interior points (the values at the other points are not defined)
    subroutine scen_get_var0( a )
      real(RP), intent(out) :: a(NT,NV)
      integer :: v
      select case( ndim )
      case( 1 )
        !$acc update host( tint%var0_1D )
        a(:,:) = tint%var0_1D(:,:)
      case( 2 )
        !$acc update host( tint%var0_2D )
        a(:,:) = reshape( tint%var0_2D, (/ NT, NV /) )
      case( 3 )
        !$acc update host( tint%var0_3D )
        a(:,:) = reshape( tint%var0_3D, (/ NT, NV /) )
      end select
      do v=1, NV
        where ( .not. mask(:) ) a(:,v) = 0.0_RP
      end do
    end subroutine scen_get_var0

    subroutine scen_set_tend( a, is_im )
      real(RP), intent(in) :: a(NT,NV)
      logical, intent(in) :: is_im
      select case( ndim )
      case( 1 )
        if ( is_im ) then
          tint%tend_buf1D_im(:,:,ind) = a(:,:)
          !$acc update device( tint%tend_buf1D_im )
        else
          tint%tend_buf1D_ex(:,:,ind) = a(:,:)
          !$acc update device( tint%tend_buf1D_ex )
        end if
      case( 2 )
        if ( is_im ) then
          tint%tend_buf2D_im(:,:,:,ind) = reshape( a, (/ N1, N23, NV /) )
          !$acc update device( tint%tend_buf2D_im )
        else
          tint%tend_buf2D_ex(:,:,:,ind) = reshape( a, (/ N1, N23, NV /) )
          !$acc update device( tint%tend_buf2D_ex )
        end if
      case( 3 )
        if ( is_im ) then
          tint%tend_buf3D_im(:,:,:,:,ind) = reshape( a, (/ N1, N2, N3, NV /) )
          !$acc update device( tint%tend_buf3D_im )
        else
          tint%tend_buf3D_ex(:,:,:,:,ind) = reshape( a, (/ N1, N2, N3, NV /) )
          !$acc update device( tint%tend_buf3D_ex )
        end if
      end select
    end subroutine scen_set_tend

    subroutine scen_set_dens( a )
      real(RP), intent(in) :: a(NT,3)
      d1(:,:) = a(:,:)
      d2(:,:,:) = reshape( a, (/ N1, N23, 3 /) )
      d3(:,:,:,:) = reshape( a, (/ N1, N2, N3, 3 /) )
      !$acc update device( d1, d2, d3 )
    end subroutine scen_set_dens

    subroutine scen_store_var0( vid )
      integer, intent(in) :: vid
      select case( ndim )
      case( 1 )
        call tint%StoreVar0( q1(:,vid), vid, is, ie )
      case( 2 )
        call tint%StoreVar0( q2(:,:,vid), vid, is, ie, js, je )
      case( 3 )
        call tint%StoreVar0( q3(:,:,:,vid), vid, is, ie, js, je, ks, ke )
      end select
    end subroutine scen_store_var0

    subroutine scen_store_impl( stage, vid )
      integer, intent(in) :: stage, vid
      select case( ndim )
      case( 1 )
        call tint%StoreImplicit( stage, q1(:,vid), vid, is, ie )
      case( 2 )
        call tint%StoreImplicit( stage, q2(:,:,vid), vid, is, ie, js, je )
      case( 3 )
        call tint%StoreImplicit( stage, q3(:,:,:,vid), vid, is, ie, js, je, ks, ke )
      end select
    end subroutine scen_store_impl

    subroutine scen_advance( stage, vid )
      integer, intent(in) :: stage, vid
      select case( ndim )
      case( 1 )
        call tint%Advance( stage, q1(:,vid), vid, is, ie )
      case( 2 )
        call tint%Advance( stage, q2(:,:,vid), vid, is, ie, js, je )
      case( 3 )
        call tint%Advance( stage, q3(:,:,:,vid), vid, is, ie, js, je, ks, ke )
      end select
    end subroutine scen_advance

    subroutine scen_advance_varlist( stage )
      integer, intent(in) :: stage
      select case( ndim )
      case( 1 )
        call tint%Advance_varlist( stage, vl, varIDs, is, ie )
      case( 2 )
        call tint%Advance_varlist( stage, vl, varIDs, is, ie, js, je )
      case( 3 )
        call tint%Advance_varlist( stage, vl, varIDs, is, ie, js, je, ks, ke )
      end select
    end subroutine scen_advance_varlist

    subroutine scen_advance_trcvar( stage, vid )
      integer, intent(in) :: stage, vid
      select case( ndim )
      case( 1 )
        call tint%Advance_trcvar( stage, q1(:,vid), vid, is, ie, &
          d1(:,1), d1(:,2), d1(:,3) )
      case( 2 )
        call tint%Advance_trcvar( stage, q2(:,:,vid), vid, is, ie, js, je, &
          d2(:,:,1), d2(:,:,2), d2(:,:,3) )
      case( 3 )
        call tint%Advance_trcvar( stage, q3(:,:,:,vid), vid, is, ie, js, je, ks, ke, &
          d3(:,:,:,1), d3(:,:,:,2), d3(:,:,:,3) )
      end select
    end subroutine scen_advance_trcvar

  end subroutine scen_run

  !> Expected records of a scenario with partial = .true. made from those with partial = .false.
  !! (q at the points outside the index ranges keeps the initial value, and var0 is 0 there)
  subroutine scen_expected_partial( hist_full, ndim, imex, nv, hist_exp )
    implicit none
    real(RP), intent(in) :: hist_full(:)
    integer, intent(in) :: ndim
    logical, intent(in) :: imex
    integer, intent(in) :: nv
    real(RP), intent(out) :: hist_exp(size(hist_full))

    logical :: mask(NT)
    real(RP) :: q0(NT,nv)
    integer :: ninfo, nrec, r, v, pos, nstage
    logical :: is_var0
    !------------------------------------------

    call scen_mask( ndim, .true., mask )
    call scen_init_q( q0 )
    nstage = nint( hist_full(1) )
    ninfo = 2 + 2 * nstage
    nrec = ( size(hist_full) - ninfo ) / ( NT * nv )

    hist_exp(:) = hist_full(:)
    do r=1, nrec
      is_var0 = imex .and. ( mod(r-1, 3) == 1 )
      do v=1, nv
        pos = ninfo + (r-1) * NT * nv + (v-1) * NT
        if ( is_var0 ) then
          where( .not. mask(:) ) hist_exp(pos+1:pos+NT) = 0.0_RP
        else
          where( .not. mask(:) ) hist_exp(pos+1:pos+NT) = q0(:,v)
        end if
      end do
    end do

    return
  end subroutine scen_expected_partial

  !-- private ------------------------------------------------

  subroutine scen_ranges( ndim, partial, is, ie, js, je, ks, ke )
    integer, intent(in) :: ndim
    logical, intent(in) :: partial
    integer, intent(out) :: is, ie, js, je, ks, ke
    integer :: h
    h = merge( 1, 0, partial )
    select case( ndim )
    case( 1 )
      is = 1 + 2*h; ie = NT - 2*h
      js = 1; je = 1; ks = 1; ke = 1
    case( 2 )
      is = 1 + h; ie = N1 - h
      js = 1 + h; je = N23 - h
      ks = 1; ke = 1
    case( 3 )
      is = 1 + h; ie = N1 - h
      js = 1 + h; je = N2 - h
      ks = 1 + h; ke = N3 - h
    end select
  end subroutine scen_ranges

  !> Mask of the points updated in the index ranges (flat index)
  subroutine scen_mask( ndim, partial, mask )
    integer, intent(in) :: ndim
    logical, intent(in) :: partial
    logical, intent(out) :: mask(NT)
    integer :: is, ie, js, je, ks, ke
    integer :: p, i, j, k
    call scen_ranges( ndim, partial, is, ie, js, je, ks, ke )
    do p=1, NT
      select case( ndim )
      case( 1 )
        mask(p) = ( p >= is .and. p <= ie )
      case( 2 )
        i = mod( p-1, N1 ) + 1; j = (p-1) / N1 + 1
        mask(p) = ( i >= is .and. i <= ie .and. j >= js .and. j <= je )
      case( 3 )
        i = mod( p-1, N1 ) + 1; j = mod( (p-1) / N1, N2 ) + 1; k = (p-1) / N1 / N2 + 1
        mask(p) = ( i >= is .and. i <= ie .and. j >= js .and. j <= je .and. k >= ks .and. k <= ke )
      end select
    end do
  end subroutine scen_mask

  subroutine scen_init_q( q )
    real(RP), intent(out) :: q(:,:)
    integer :: p, v
    do v=1, size(q,2)
    do p=1, NT
      q(p,v) = 1.0_RP + 0.1_RP * real(v, RP) + 0.01_RP * real(p, RP) + 0.05_RP * sin( real(p, RP) )
    end do
    end do
  end subroutine scen_init_q

  !> Explicit tendency (coupled and nonlinear)
  subroutine scen_tend_ex( tf, qf )
    real(RP), intent(out) :: tf(:,:)
    real(RP), intent(in) :: qf(:,:)
    integer :: p, v, w, nv
    real(RP) :: omg
    nv = size(qf,2)
    do v=1, nv
      w = mod( v, nv ) + 1
      do p=1, NT
        omg = 1.0_RP + 0.1_RP * real( mod(p, 7), RP )
        tf(p,v) = omg * ( qf(p,w) - 0.3_RP * qf(p,v) ) - 0.2_RP * real(v, RP) * qf(p,v)**2
      end do
    end do
  end subroutine scen_tend_ex

  !> Implicit tendency (linear decay solved with the factor of the implicit part)
  subroutine scen_tend_im( tf, qf, fac )
    real(RP), intent(out) :: tf(:,:)
    real(RP), intent(in) :: qf(:,:)
    real(RP), intent(in) :: fac
    integer :: v
    real(RP) :: lam
    do v=1, size(qf,2)
      lam = 0.5_RP * real(v, RP)
      if ( abs(fac) > 0.0_RP ) then
        tf(:,v) = ( qf(:,v) / ( 1.0_RP + fac * lam ) - qf(:,v) ) / fac
      else
        tf(:,v) = - lam * qf(:,v)
      end if
    end do
  end subroutine scen_tend_im

  subroutine scen_dens( dd, t )
    real(RP), intent(out) :: dd(NT)
    real(RP), intent(in) :: t
    integer :: p
    do p=1, NT
      dd(p) = 0.05_RP * cos( 0.2_RP * real(p, RP) + t )
    end do
  end subroutine scen_dens

  subroutine scen_dens_hyd( dh )
    real(RP), intent(out) :: dh(NT)
    integer :: p
    do p=1, NT
      dh(p) = 1.0_RP + 0.1_RP * sin( 0.3_RP * real(p, RP) )
    end do
  end subroutine scen_dens_hyd

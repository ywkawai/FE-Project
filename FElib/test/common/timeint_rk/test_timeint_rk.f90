#include "scalelib.h"
program test_timeint_rk
  use scale_precision
  use scale_prc
  use scale_io
  use scale_const, only: &
    PI => CONST_PI

  use scale_timeint_rk, only: &
    timeint_rk, timeint_rk_var
  use mod_timeint_rk_scenario, only: &
    scen_run, scen_expected_partial
  use scale_unittest_util, only: UNITTEST_init, UNITTEST_final
  use scale_unittest_assert, only: UNITTEST_assert_true
  
  implicit none

  real(RP), parameter :: end_time = 2.0_RP
  real(RP), parameter :: dt1 = 0.02_RP
  integer, parameter :: save_error_dstep1 = 1
  real(RP), parameter :: dt2 = 0.0025_RP
  integer, parameter :: save_error_dstep2 = 8

  integer, parameter :: error_array_size = 100
  real(RP), save :: answer(error_array_size)
  real(RP), save :: error1_mem(error_array_size)
  real(RP), save :: error2_mem(error_array_size)

  !-------------------------------

  call init()

  !****

  ! explicit schemes
  call check_tscheme_ex( 'ERK_1s1o', 0.98_RP )
  call check_tscheme_ex( 'ERK_4s4o', 3.98_RP )
  call check_tscheme_ex( 'ERK_SSP_2s2o', 1.98_RP )
  call check_tscheme_ex( 'ERK_SSP_3s3o', 2.98_RP )
  call check_tscheme_ex( 'ERK_SSP_4s3o', 2.98_RP )
  call check_tscheme_ex( 'ERK_SSP_5s3o_2N2*', 2.98_RP )
  call check_tscheme_ex( 'ERK_SSP_10s4o_2N', 3.98_RP )

  ! Advance_varlist (1D, 2D, 3D) gives the same result as Advance
  call check_varlist( 'ERK_1s1o' )
  call check_varlist( 'ERK_4s4o' )
  call check_varlist( 'ERK_SSP_2s2o' )
  call check_varlist( 'ERK_SSP_3s3o' )
  call check_varlist( 'ERK_SSP_4s3o' )
  call check_varlist( 'ERK_SSP_5s3o_2N2*' )
  call check_varlist( 'ERK_SSP_10s4o_2N' )

  ! IMEX schemes
  call check_tscheme_imex( 'IMEX_ARK232', 1.98_RP )
  call check_tscheme_imex( 'IMEX_ARK324', 2.98_RP )

  ! Advance_varlist and StoreImplicit (with StoreVar0) give the same result as Advance and StoreImplicit for IMEX schemes
  call check_varlist_imex( 'IMEX_ARK232' )
  call check_varlist_imex( 'IMEX_ARK324' )

  ! Check conversion betweem Shu-Osher and Butcher forms
  call check_ShuOsher2Butcher()

  ! All the paths (Advance, Advance_varlist, Advance_trcvar, StoreVar0 and StoreImplicit) for 1D/2D/3D arrays,
  ! full/partial index ranges, and several numbers and orders of variables
  call check_scenarios( 'ERK_1s1o' )
  call check_scenarios( 'ERK_4s4o' )
  call check_scenarios( 'ERK_SSP_2s2o' )
  call check_scenarios( 'ERK_SSP_3s3o' )
  call check_scenarios( 'ERK_SSP_4s3o' )
  call check_scenarios( 'ERK_SSP_5s3o_2N2*' )
  call check_scenarios( 'ERK_SSP_10s4o_2N' )
  call check_scenarios( 'IMEX_ARK232' )
  call check_scenarios( 'IMEX_ARK324' )

  call final()

contains
  !> Check that the results of Advance_varlist for 1D, 2D, and 3D arrays are the same as those of Advance
  !! (three variables are used so that the case where the number of variables is odd is also tested)
  subroutine check_varlist( tint_type_name )
    implicit none
    character(*), intent(in) :: tint_type_name

    integer, parameter :: IA = 4, JA = 3, KA = 2
    integer, parameter :: NV = 3
    integer, parameter :: NSTEP = 5
    real(RP), parameter :: dt = 0.05_RP

    type(timeint_rk) :: tint_ref, tint1, tint2, tint3
    type(timeint_rk_var) :: vl1(NV), vl2(NV), vl3(NV)
    integer :: varIDs(NV)

    real(RP), target :: q_ref(IA,JA*KA,NV)
    real(RP), target :: q1(IA*JA*KA,NV)
    real(RP), target :: q2(IA,JA*KA,NV)
    real(RP), target :: q3(IA,JA,KA,NV)
    real(RP) :: omg(IA,JA*KA)
    real(RP) :: tend(IA,JA*KA,NV)

    integer :: i, j, iv, n, rkstage, ind
    real(RP) :: err
    !------------------------------------------

    do j=1, JA*KA
    do i=1, IA
      omg(i,j) = 2.0_RP * PI * ( 1.0_RP + 0.1_RP * real(i + IA*(j-1), RP) )
      q_ref(i,j,1) = 1.0_RP
      q_ref(i,j,2) = 0.0_RP
      q_ref(i,j,3) = 0.5_RP + 0.01_RP * real(i*j, RP)
    end do
    end do
    q1(:,:)     = reshape( q_ref, (/ IA*JA*KA, NV /) )
    q2(:,:,:)   = q_ref(:,:,:)
    q3(:,:,:,:) = reshape( q_ref, (/ IA, JA, KA, NV /) )
    varIDs(:) = (/ 3, 1, 2 /)

    call tint_ref%Init( tint_type_name, dt, NV, 2, (/ IA, JA*KA /) )
    call tint1%Init( tint_type_name, dt, NV, 1, (/ IA*JA*KA /) )
    call tint2%Init( tint_type_name, dt, NV, 2, (/ IA, JA*KA /) )
    call tint3%Init( tint_type_name, dt, NV, 3, (/ IA, JA, KA /) )
    do iv=1, NV
      vl1(iv)%var1D => q1(:,varIDs(iv))
      vl2(iv)%var2D => q2(:,:,varIDs(iv))
      vl3(iv)%var3D => q3(:,:,:,varIDs(iv))
    end do

    !$acc data copy( q_ref, q1, q2, q3 )
    do n=1, NSTEP
      do rkstage=1, tint_ref%nstage
        ind = tint_ref%tend_buf_indmap(rkstage)

        !$acc update host( q_ref )
        call check_varlist_cal_tend( tend, q_ref, omg, IA, JA*KA )
        tint_ref%tend_buf2D_ex(:,:,:,ind) = tend(:,:,:)
        !$acc update device( tint_ref%tend_buf2D_ex )
        do iv=1, NV
          call tint_ref%Advance( rkstage, q_ref(:,:,iv), iv, 1, IA, 1, JA*KA )
        end do

        !$acc update host( q1, q2, q3 )
        call check_varlist_cal_tend( tend, reshape( q1, (/ IA, JA*KA, NV /) ), omg, IA, JA*KA )
        tint1%tend_buf1D_ex(:,:,ind) = reshape( tend, (/ IA*JA*KA, NV /) )
        call check_varlist_cal_tend( tend, q2, omg, IA, JA*KA )
        tint2%tend_buf2D_ex(:,:,:,ind) = tend(:,:,:)
        call check_varlist_cal_tend( tend, reshape( q3, (/ IA, JA*KA, NV /) ), omg, IA, JA*KA )
        tint3%tend_buf3D_ex(:,:,:,:,ind) = reshape( tend, (/ IA, JA, KA, NV /) )
        !$acc update device( tint1%tend_buf1D_ex, tint2%tend_buf2D_ex, tint3%tend_buf3D_ex )

        call tint1%Advance_varlist( rkstage, vl1, varIDs, 1, IA*JA*KA )
        call tint2%Advance_varlist( rkstage, vl2, varIDs, 1, IA, 1, JA*KA )
        call tint3%Advance_varlist( rkstage, vl3, varIDs, 1, IA, 1, JA, 1, KA )
      end do
    end do
    !$acc end data

    err = maxval( abs( reshape( q1, (/ IA, JA*KA, NV /) ) - q_ref ) )
    err = max( err, maxval( abs( q2 - q_ref ) ) )
    err = max( err, maxval( abs( reshape( q3, (/ IA, JA*KA, NV /) ) - q_ref ) ) )
    LOG_INFO("check_varlist",*) trim(tint_type_name), ": max difference from Advance = ", err
    call UNITTEST_assert_true( err <= 1.0E-14_RP * maxval( abs( q_ref ) ), &
      trim(tint_type_name)//': Advance_varlist', 'The results of Advance_varlist differ from those of Advance.' )

    call tint_ref%Final(); call tint1%Final(); call tint2%Final(); call tint3%Final()
    return
  end subroutine check_varlist

  !> Check that the results of Advance_varlist and StoreImplicit for 1D, 2D, and 3D arrays with IMEX schemes are the same
  !! as those of Advance and StoreImplicit for each variable. For the former, StoreVar0 is called at the beginning of each step
  !! (then StoreImplicit at the first stage does not save var0), and for the latter, it is not called.
  !! The implicit tendency is given explicitly (-0.5 q) because only the equivalence of the updates is checked.
  subroutine check_varlist_imex( tint_type_name )
    implicit none
    character(*), intent(in) :: tint_type_name

    integer, parameter :: IA = 4, JA = 3, KA = 2
    integer, parameter :: NV = 3
    integer, parameter :: NSTEP = 5
    real(RP), parameter :: dt = 0.05_RP

    type(timeint_rk) :: tint_ref, tint1, tint2, tint3
    type(timeint_rk_var) :: vl1(NV), vl2(NV), vl3(NV)
    integer :: varIDs(NV)

    real(RP), target :: q_ref(IA,JA*KA,NV)
    real(RP), target :: q1(IA*JA*KA,NV)
    real(RP), target :: q2(IA,JA*KA,NV)
    real(RP), target :: q3(IA,JA,KA,NV)
    real(RP) :: omg(IA,JA*KA)
    real(RP) :: tend(IA,JA*KA,NV)

    integer :: i, j, iv, n, rkstage, ind
    real(RP) :: err
    !------------------------------------------

    do j=1, JA*KA
    do i=1, IA
      omg(i,j) = 2.0_RP * PI * ( 1.0_RP + 0.1_RP * real(i + IA*(j-1), RP) )
      q_ref(i,j,1) = 1.0_RP
      q_ref(i,j,2) = 0.0_RP
      q_ref(i,j,3) = 0.5_RP + 0.01_RP * real(i*j, RP)
    end do
    end do
    q1(:,:)     = reshape( q_ref, (/ IA*JA*KA, NV /) )
    q2(:,:,:)   = q_ref(:,:,:)
    q3(:,:,:,:) = reshape( q_ref, (/ IA, JA, KA, NV /) )
    varIDs(:) = (/ 3, 1, 2 /)

    call tint_ref%Init( tint_type_name, dt, NV, 2, (/ IA, JA*KA /) )
    call tint1%Init( tint_type_name, dt, NV, 1, (/ IA*JA*KA /) )
    call tint2%Init( tint_type_name, dt, NV, 2, (/ IA, JA*KA /) )
    call tint3%Init( tint_type_name, dt, NV, 3, (/ IA, JA, KA /) )
    do iv=1, NV
      vl1(iv)%var1D => q1(:,varIDs(iv))
      vl2(iv)%var2D => q2(:,:,varIDs(iv))
      vl3(iv)%var3D => q3(:,:,:,varIDs(iv))
    end do

    !$acc data copy( q_ref, q1, q2, q3 )
    do n=1, NSTEP
      do iv=1, NV
        call tint1%StoreVar0( q1(:,iv), iv, 1, IA*JA*KA )
        call tint2%StoreVar0( q2(:,:,iv), iv, 1, IA, 1, JA*KA )
        call tint3%StoreVar0( q3(:,:,:,iv), iv, 1, IA, 1, JA, 1, KA )
      end do

      do rkstage=1, tint_ref%nstage
        ind = tint_ref%tend_buf_indmap(rkstage)

        !-- implicit part
        !$acc update host( q_ref, q1, q2, q3 )
        tint_ref%tend_buf2D_im(:,:,:,ind) = - 0.5_RP * q_ref(:,:,:)
        tint1%tend_buf1D_im(:,:,ind) = - 0.5_RP * q1(:,:)
        tint2%tend_buf2D_im(:,:,:,ind) = - 0.5_RP * q2(:,:,:)
        tint3%tend_buf3D_im(:,:,:,:,ind) = - 0.5_RP * q3(:,:,:,:)
        !$acc update device( tint_ref%tend_buf2D_im, tint1%tend_buf1D_im, tint2%tend_buf2D_im, tint3%tend_buf3D_im )
        do iv=1, NV
          call tint_ref%StoreImplicit( rkstage, q_ref(:,:,iv), iv, 1, IA, 1, JA*KA )
          call tint1%StoreImplicit( rkstage, q1(:,iv), iv, 1, IA*JA*KA )
          call tint2%StoreImplicit( rkstage, q2(:,:,iv), iv, 1, IA, 1, JA*KA )
          call tint3%StoreImplicit( rkstage, q3(:,:,:,iv), iv, 1, IA, 1, JA, 1, KA )
        end do

        !-- explicit part
        !$acc update host( q_ref )
        call check_varlist_cal_tend( tend, q_ref, omg, IA, JA*KA )
        tint_ref%tend_buf2D_ex(:,:,:,ind) = tend(:,:,:)
        !$acc update device( tint_ref%tend_buf2D_ex )
        do iv=1, NV
          call tint_ref%Advance( rkstage, q_ref(:,:,iv), iv, 1, IA, 1, JA*KA )
        end do

        !$acc update host( q1, q2, q3 )
        call check_varlist_cal_tend( tend, reshape( q1, (/ IA, JA*KA, NV /) ), omg, IA, JA*KA )
        tint1%tend_buf1D_ex(:,:,ind) = reshape( tend, (/ IA*JA*KA, NV /) )
        call check_varlist_cal_tend( tend, q2, omg, IA, JA*KA )
        tint2%tend_buf2D_ex(:,:,:,ind) = tend(:,:,:)
        call check_varlist_cal_tend( tend, reshape( q3, (/ IA, JA*KA, NV /) ), omg, IA, JA*KA )
        tint3%tend_buf3D_ex(:,:,:,:,ind) = reshape( tend, (/ IA, JA, KA, NV /) )
        !$acc update device( tint1%tend_buf1D_ex, tint2%tend_buf2D_ex, tint3%tend_buf3D_ex )

        call tint1%Advance_varlist( rkstage, vl1, varIDs, 1, IA*JA*KA )
        call tint2%Advance_varlist( rkstage, vl2, varIDs, 1, IA, 1, JA*KA )
        call tint3%Advance_varlist( rkstage, vl3, varIDs, 1, IA, 1, JA, 1, KA )
      end do
    end do
    !$acc end data

    err = maxval( abs( reshape( q1, (/ IA, JA*KA, NV /) ) - q_ref ) )
    err = max( err, maxval( abs( q2 - q_ref ) ) )
    err = max( err, maxval( abs( reshape( q3, (/ IA, JA*KA, NV /) ) - q_ref ) ) )
    LOG_INFO("check_varlist_imex",*) trim(tint_type_name), ": max difference from Advance = ", err
    call UNITTEST_assert_true( err <= 1.0E-14_RP * maxval( abs( q_ref ) ), &
      trim(tint_type_name)//': Advance_varlist (IMEX)', 'The results of Advance_varlist differ from those of Advance.' )

    call tint_ref%Final(); call tint1%Final(); call tint2%Final(); call tint3%Final()
    return
  end subroutine check_varlist_imex

  !> Check the scenarios (see timeint_rk_scenario.inc) of an RK scheme.
  !! The results of each scenario are compared with those of the reference scenario
  !! (Advance for each variable, 2D arrays, full index ranges, and no StoreVar0) with the same number of variables.
  !! (Advance_trcvar is compared with Advance_trcvar for 2D arrays with full index ranges.)
  subroutine check_scenarios( tname )
    implicit none
    character(*), intent(in) :: tname

    integer, parameter :: NSTEP = 3
    integer, parameter :: NV_LIST(4) = (/ 1, 2, 3, 5 /)
    character(len=8) :: paths(3)
    integer :: npath
    logical :: imex
    integer :: ip, ip_, inv, nv, ndim, ipart, isv
    logical :: partial, store_var0
    integer, allocatable :: varIDs(:), varIDs_id(:)
    real(RP), allocatable :: hist(:), hist_ref(:), hist_exp(:)
    real(RP) :: err, err_max, scale
    integer :: nscen
    character(len=H_MID) :: label
    !------------------------------------------

    imex = ( tname(1:4) == 'IMEX' )
    if ( imex ) then
      npath = 2; paths(1:2) = (/ 'advance ', 'varlist ' /)
    else
      npath = 3; paths(1:3) = (/ 'advance ', 'varlist ', 'trcvar  ' /)
    end if

    nscen = 0
    do ip=1, npath
      err_max = 0.0_RP
      do inv=1, size(NV_LIST)
        nv = NV_LIST(inv)
        if ( trim(paths(ip)) == 'trcvar' .and. nv > 2 ) cycle
        if ( allocated(varIDs) ) deallocate( varIDs, varIDs_id )
        allocate( varIDs(nv), varIDs_id(nv) )
        varIDs_id(:) = (/ ( ip_, ip_=1, nv ) /)
        select case( nv )
        case( 1 ); varIDs(:) = (/ 1 /)
        case( 2 ); varIDs(:) = (/ 2, 1 /)
        case( 3 ); varIDs(:) = (/ 3, 1, 2 /)
        case( 5 ); varIDs(:) = (/ 3, 1, 5, 2, 4 /)
        end select

        if ( trim(paths(ip)) == 'trcvar' ) then
          call scen_run( tname, 'trcvar', 2, .false., .false., varIDs_id, NSTEP, hist_ref )
        else
          call scen_run( tname, 'advance', 2, .false., .false., varIDs_id, NSTEP, hist_ref )
        end if
        scale = maxval( abs( hist_ref(:) ) )
        allocate( hist_exp(size(hist_ref)) )

        do ndim=1, 3
        do ipart=0, 1
        do isv=0, merge( 1, 0, imex )
          partial = ( ipart == 1 )
          store_var0 = ( isv == 1 )
          call scen_run( tname, trim(paths(ip)), ndim, partial, store_var0, varIDs, NSTEP, hist )
          nscen = nscen + 1

          if ( partial ) then
            call scen_expected_partial( hist_ref, ndim, imex, nv, hist_exp )
          else
            hist_exp(:) = hist_ref(:)
          end if
          if ( size(hist) /= size(hist_exp) ) then
            err = huge(1.0_RP)
          else
            err = maxval( abs( hist(:) - hist_exp(:) ) ) / scale
          end if
          err_max = max( err_max, err )
        end do
        end do
        end do
        deallocate( hist_exp )
      end do

      LOG_INFO("check_scenarios",*) trim(tname), ": ", trim(paths(ip)), ": max relative difference from the reference scenario = ", err_max
      label = trim(tname)//': scenarios ('//trim(paths(ip))//')'
      call UNITTEST_assert_true( err_max <= 1.0E-13_RP, trim(label), &
        'The results differ from those of the reference scenario.' )
    end do

    LOG_INFO("check_scenarios",'(a,a,i0)') trim(tname), ": number of scenarios = ", nscen

    return
  end subroutine check_scenarios

  !> Tendencies used in check_varlist (rotation of variables 1 and 2, and decay of variable 3)
  subroutine check_varlist_cal_tend( tend_, q_, omg, IA, JA )
    implicit none
    integer, intent(in) :: IA, JA
    real(RP), intent(out) :: tend_(IA,JA,3)
    real(RP), intent(in) :: q_(IA,JA,3)
    real(RP), intent(in) :: omg(IA,JA)
    tend_(:,:,1) = + omg(:,:) * q_(:,:,2)
    tend_(:,:,2) = - omg(:,:) * q_(:,:,1)
    tend_(:,:,3) = - q_(:,:,3)**2
  end subroutine check_varlist_cal_tend

  subroutine check_tscheme_ex( temporal_scheme_name, check_ord )
    character(len=*), intent(in) :: temporal_scheme_name
    real(RP), intent(in) :: check_ord
    !------------------------------------------------

    call calc_sol_ex( temporal_scheme_name, dt1, answer, error1_mem, save_error_dstep1 )
    call calc_sol_ex( temporal_scheme_name, dt2, answer, error2_mem, save_error_dstep2 )
    call check_terror( temporal_scheme_name, error1_mem, error2_mem, dt1 / dt2, check_ord  )
  
    return
  end subroutine check_tscheme_ex

  subroutine check_tscheme_imex( temporal_scheme_name, check_ord )
    character(len=*), intent(in) :: temporal_scheme_name
    real(RP), intent(in) :: check_ord
    !------------------------------------------------

    call calc_sol_imex( temporal_scheme_name, dt1, answer, error1_mem, save_error_dstep1 )
    call calc_sol_imex( temporal_scheme_name, dt2, answer, error2_mem, save_error_dstep2 )
    call check_terror( temporal_scheme_name, error1_mem, error2_mem, dt1 / dt2, check_ord  )
  
    return
  end subroutine check_tscheme_imex

  subroutine check_terror( tname, error_dt1, error_dt2, dt_ratio, check_ord )
    implicit none
    character(*), intent(in) :: tname
    real(RP), intent(in) :: error_dt1(error_array_size)
    real(RP), intent(in) :: error_dt2(error_array_size)
    real(RP), intent(in) :: dt_ratio
    real(RP), intent(in) :: check_ord

    real(RP) :: error1, error2
    real(RP) :: conv_rate
    !------------------------------------------------

    error1 = sqrt(sum(error_dt1(:)**2))
    error2 = sqrt(sum(error_dt2(:)**2))

    conv_rate = log(error1 / error2) / log(dt_ratio)
    write(*,'(a,a,f5.2,a,e12.5,a,e12.5)') trim(tname), ": conv rate=", conv_rate, &
      ', error1=', error1, ", error2=", error2

    call UNITTEST_assert_true( conv_rate >= check_ord, trim(tname)//': convergence rate', &
      'Convergence rate is too low.' )

    return
  end subroutine check_terror

  subroutine calc_sol_ex( tint_type_name, dt, &
      ans_mem, error_mem, save_error_dstep )
    implicit none

    character(*), intent(in) :: tint_type_name
    real(RP), intent(in) :: dt
    real(RP), intent(out) :: ans_mem(error_array_size)
    real(RP), intent(out) :: error_mem(error_array_size)
    integer, intent(in) :: save_error_dstep

    type(timeint_rk) :: tint

    integer :: n
    integer :: nstep
    integer :: rkstage
    integer :: tintbuf_ind

    real(RP) :: u(1,1)
    integer, parameter :: ID_U = 1
    real(RP) :: v(1,1)
    integer, parameter :: ID_V = 2
    real(RP) :: omg

    integer :: err_count
    !-----------------------------------

    !-
    omg = 2.0_RP * PI
    nstep = end_time / dt
    u = 1.0_RP
    v = 0.0_RP
    err_count = 0

    call tint%Init( tint_type_name, &
      dt, 2, 2, (/ 1, 1 /) )
    
    !$acc data copyin( u, v )
    do n = 1, nstep
      do rkstage = 1, tint%nstage
        tintbuf_ind = tint%tend_buf_indmap(rkstage)

        !$acc serial present( tint%tend_buf2D_ex, u, v )
        tint%tend_buf2D_ex(1,1,ID_U,tintbuf_ind) &
          = + omg * v(1,1)
        tint%tend_buf2D_ex(1,1,ID_V,tintbuf_ind) &
          = - omg * u(1,1)
        !$acc end serial

        call tint%Advance( rkstage, u, ID_U, &
          1, 1, 1, 1 )
        call tint%Advance( rkstage, v, ID_V, &
          1, 1, 1, 1 )
      end do
      
      if ( mod(n,save_error_dstep) == 0 ) then
        !$acc update host( u )
        err_count = err_count + 1
        ans_mem(err_count) = cos(omg * dble(n)*dt)
        error_mem(err_count) = u(1,1) - ans_mem(err_count)
        ! write(*,'(4f12.5)') n*dt, u, ans_mem(err_count), error_mem(err_count) 
      end if
    end do
    !$acc end data

    !-
    call tint%Final()

    return
  end subroutine calc_sol_ex

  subroutine calc_sol_imex( tint_type_name, dt, &
    ans_mem, error_mem, save_error_dstep )

    implicit none

    character(*), intent(in) :: tint_type_name
    real(RP), intent(in) :: dt
    real(RP), intent(out) :: ans_mem(error_array_size)
    real(RP), intent(out) :: error_mem(error_array_size)
    integer, intent(in) :: save_error_dstep

    type(timeint_rk) :: tint

    integer :: n
    integer :: nstep
    integer :: rkstage
    integer :: tintbuf_ind
    real(RP) :: implicit_fac

    real(RP) :: u(1,1)
    integer, parameter :: ID_U = 1
    real(RP) :: v(1,1)
    integer, parameter :: ID_V = 2
    real(RP) :: omg
    real(RP) :: omgg
    real(RP) :: r

    real(RP) :: ui
    real(RP) :: vi
    real(RP) :: coef
    
    integer :: err_count
    !-----------------------------------

    !-
    omg  = 2.0_RP * PI
    r    = 0.1_RP
    omgg = sqrt( omg**2 - r**2 / 4.0_RP )

    nstep = end_time / dt
    u = 1.0_RP
    v = 0.0_RP
    err_count = 0

    call tint%Init( tint_type_name, &
      dt, 2, 2, (/ 1, 1 /) )
    
    !$acc data copyin( u, v )
    do n = 1, nstep
      do rkstage = 1, tint%nstage
        tintbuf_ind = tint%tend_buf_indmap(rkstage)
        implicit_fac = tint%Get_implicit_diagfac(rkstage)

        !--
        coef = implicit_fac * omg

        if ( abs(implicit_fac) > 0.0_RP ) then
          !$acc serial present( tint%tend_buf2D_im, u, v )
          ui = ( u(1,1) + coef * v(1,1) ) / ( 1.0_RP + coef**2 )
          vi = ( v(1,1) - coef * u(1,1) ) / ( 1.0_RP + coef**2 ) 
          tint%tend_buf2D_im(1,1,ID_U,tintbuf_ind) = ( ui - u(1,1) ) / implicit_fac
          tint%tend_buf2D_im(1,1,ID_V,tintbuf_ind) = ( vi - v(1,1) ) / implicit_fac
          !$acc end serial
        else
          !$acc serial present( tint%tend_buf2D_im, u, v )
          tint%tend_buf2D_im(1,1,ID_U,tintbuf_ind) &
            = + omg * v(1,1)
          tint%tend_buf2D_im(1,1,ID_V,tintbuf_ind) &
            = - omg * u(1,1)
          !$acc end serial
        end if

        call tint%StoreImplicit( rkstage, u, ID_U, &
          1, 1, 1, 1 )
        call tint%StoreImplicit( rkstage, v, ID_V, &
          1, 1, 1, 1 )

        !--
        
        !$acc serial present( tint%tend_buf2D_ex, u, v )
        tint%tend_buf2D_ex(1,1,ID_U,tintbuf_ind) &
          = - r * u(1,1)
        tint%tend_buf2D_ex(1,1,ID_V,tintbuf_ind) &
          = 0.0_RP
        !$acc end serial

        call tint%Advance( rkstage, u, ID_U, &
          1, 1, 1, 1 )
        call tint%Advance( rkstage, v, ID_V, &
          1, 1, 1, 1 )
      end do

      if ( mod(n,save_error_dstep) == 0 ) then
        !$acc update host( u )

        err_count = err_count + 1
        ans_mem(err_count) = &
            ( cos(omgg * dble(n)*dt) - r/(2.0_RP * omgg) * sin(omgg * dble(n)*dt) ) &
          * exp(- 0.5_RP * r * dble(n)*dt)
        error_mem(err_count) = u(1,1) - ans_mem(err_count)
!        write(*,'(4f12.5)') n*dt, u, ans_mem(err_count), error_mem(err_count) 
      end if
    end do
    !$acc end data
    
    !-
    call tint%Final()

    return
  end subroutine calc_sol_imex

  subroutine check_ShuOsher2Butcher()
    implicit none

    type(timeint_rk) :: tint
    real(RP) :: A_3s3o(3,3), b_3s3o(3)
    real(RP) :: A_4s3o(4,4), b_4s3o(4)
    !------------------------------

    !* ERK_SSP_3s3o

    call tint%Init( 'ERK_SSP_3s3o', &
      1.0_RP, 1, 1, (/ 1, 1 /) )

    A_3s3o(:,:) = 0.0_RP
    A_3s3o(2,1) = 1.0_RP
    A_3s3o(3,1:2) = 1.0_RP / 4.0_RP
    b_3s3o(:) = (/ 1.0_RP, 1.0_RP, 4.0_RP /) / 6.0_RP
    call check_ButcherMat( 'ERK_SSP_3s3o', tint, A_3s3o, b_3s3o )

    call tint%Final()

    !* ERK_SSP_4s3o

    call tint%Init( 'ERK_SSP_4s3o', &
      1.0_RP, 1, 1, (/ 1, 1 /) )

    A_4s3o(:,:) = 0.0_RP
    A_4s3o(2,1) = 1.0_RP / 2.0_RP
    A_4s3o(3,1:2) = 1.0_RP / 2.0_RP
    A_4s3o(4,1:3) = 1.0_RP / 6.0_RP
    b_4s3o(:) = (/ 1.0_RP, 1.0_RP, 1.0_RP, 3.0_RP /) / 6.0_RP
    call check_ButcherMat( 'ERK_SSP_4s3o', tint, A_4s3o, b_4s3o )

    call tint%Final()

    return
  end subroutine check_ShuOsher2Butcher

  subroutine check_ButcherMat( tint_label, &
    tint, a_ans, b_ans )
    implicit none

    character(len=*), intent(in) :: tint_label
    type(timeint_rk), intent(in) :: tint
    real(RP), intent(in) :: a_ans(tint%nstage,tint%nstage)
    real(RP), intent(in) :: b_ans(tint%nstage)
    !---------------------------------

    ! Conversion from Shu-Osher form into Butcher form
    call UNITTEST_assert_true( &
      sqrt( sum( ( a_ans(:,:) - tint%coef_a_ex(:,:) )**2 ) ) <= 1.0E-14_RP * dble(tint%nstage**2), &
      'check_ShuOsher2Butcher: '//trim(tint_label)//': a', 'Fail to convert Shu-Osher form into Butcher form.' )
    call UNITTEST_assert_true( &
      sqrt( sum( ( b_ans(:) - tint%coef_b_ex(:) )**2 ) ) <= 1.0E-14_RP * dble(tint%nstage), &
      'check_ShuOsher2Butcher: '//trim(tint_label)//': b', 'Fail to convert Shu-Osher form into Butcher form.' )

    return
  end subroutine check_ButcherMat
  

  !---------------------------------------------------------------------------------

  subroutine init()
    implicit none

    !------------------------------

    call UNITTEST_init( "test_timeint_rk", conf_fname="test.conf" )

    return
  end subroutine init

  subroutine final()
    implicit none
    !------------------------------

    call UNITTEST_final()

    return
  end subroutine final
  
end program test_timeint_rk

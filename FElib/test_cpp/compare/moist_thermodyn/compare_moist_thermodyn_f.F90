!-------------------------------------------------------------------------------
!> module compare_moist_thermodyn_f
!!
!! @par Description
!!      bind(C) entry points to the SCALE library for compare_moist_thermodyn.cpp (C++ main program)
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_moist_thermodyn_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  implicit none
  private

contains

  !> Change CONST_THERMODYN_TYPE, and forget the setup of scale_atmos_hydrometeor.
  subroutine set_type( exact ) bind(C, name="felib_cmp_moist_f_set_type")
    use scale_const, only: CONST_THERMODYN_TYPE
    use scale_atmos_hydrometeor, only: ATMOS_HYDROMETEOR_finalize
    integer(c_int), value :: exact
    !--------------------------------------------------
    CONST_THERMODYN_TYPE = 'SIMPLE'
    if ( exact /= 0 ) CONST_THERMODYN_TYPE = 'EXACT'
    call ATMOS_HYDROMETEOR_finalize
  end subroutine set_type

  !> The state of scale_atmos_hydrometeor.
  subroutine get_state( dry, iqv, tbl ) bind(C, name="felib_cmp_moist_f_get_state")
    use scale_atmos_hydrometeor, only: &
      ATMOS_HYDROMETEOR_dry, I_QV, CV_VAPOR, CP_VAPOR, CV_WATER, CP_WATER, LHV
    integer(c_int), intent(out) :: dry, iqv
    real(c_double), intent(out) :: tbl(5)
    !--------------------------------------------------
    dry = merge( 1_c_int, 0_c_int, ATMOS_HYDROMETEOR_dry )
    iqv = int( I_QV, c_int )
    tbl(:) = (/ CV_VAPOR, CP_VAPOR, CV_WATER, CP_WATER, LHV /)
  end subroutine get_state

  !> out: LHV, alpha, psat_liq, psat_ice, psat_all, qsat_all, qsat_all with qdry
  subroutine node( temp, pres, qdry, out ) bind(C, name="felib_cmp_moist_f_node")
    use scale_atmos_hydrometeor, only: ATMOS_HYDROMETEOR_LHV
    use scale_atmos_saturation, only: &
      ATMOS_SATURATION_alpha, ATMOS_SATURATION_psat_liq, ATMOS_SATURATION_psat_ice, &
      ATMOS_SATURATION_psat_all, ATMOS_SATURATION_pres2qsat_all
    real(c_double), value :: temp, pres, qdry
    real(c_double), intent(out) :: out(7)

    real(RP) :: t, p, qd, v(7)
    !--------------------------------------------------
    t = temp; p = pres; qd = qdry
    call ATMOS_HYDROMETEOR_LHV( t, v(1) )
    call ATMOS_SATURATION_alpha( t, v(2) )
    call ATMOS_SATURATION_psat_liq( t, v(3) )
    call ATMOS_SATURATION_psat_ice( t, v(4) )
    call ATMOS_SATURATION_psat_all( t, v(5) )
    call ATMOS_SATURATION_pres2qsat_all( t, p, v(6) )
    call ATMOS_SATURATION_pres2qsat_all( t, p, qd, v(7) )
    out(:) = v(:)
  end subroutine node

  !> ATMOS_THERMODYN_specific_heat for the registered tracers.
  !! out: Qdry, Rtot, CVtot, CPtot
  subroutine specific_heat( n, nq, q, out ) bind(C, name="felib_cmp_moist_f_specific_heat")
    use scale_tracer, only: TRACER_MASS, TRACER_R, TRACER_CV, TRACER_CP
    use scale_atmos_thermodyn, only: ATMOS_THERMODYN_specific_heat
    integer(c_int), value :: n, nq
    real(c_double), intent(in) :: q(n,nq)
    real(c_double), intent(out) :: out(n,4)

    real(RP) :: q_(n,nq), out_(n,4)
    integer :: n_, nq_
    !--------------------------------------------------
    n_ = n; nq_ = nq
    q_(:,:) = q(:,:)
    call ATMOS_THERMODYN_specific_heat( n_, 1, n_, nq_, q_,                   &
      TRACER_MASS(1:nq_), TRACER_R(1:nq_), TRACER_CV(1:nq_), TRACER_CP(1:nq_), &
      out_(:,1), out_(:,2), out_(:,3), out_(:,4) )
    out(:,:) = out_(:,:)
  end subroutine specific_heat

end module compare_moist_thermodyn_f

!-------------------------------------------------------------------------------
!> module compare_microphysics_f
!!
!! @par Description
!!      bind(C) entry points to the cloud microphysics of the SCALE library for
!!      compare_microphysics.cpp (C++ main program)
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_microphysics_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  implicit none
  private

contains

  !> The tendencies due to KESSLER, as calc_tendency_Kessler and AtmosPhyMp_calc_tendency_core of
  !! mod_atmos_phy_mp (without the precipitation), with arrays only on the host.
  subroutine kessler( np, ne, dt, DENS, PRES, Rtot, CVtot, CPtot, QTRC, RHOQ_t, RHOH, EVAPORATE ) &
      bind(C, name="felib_cmp_mp_f_kessler")
    use scale_const, only: PRE00 => CONST_PRE00
    use scale_atmos_hydrometeor, only: LHV
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_kessler_adjustment
    integer(c_int), value :: np, ne
    real(c_double), value :: dt
    real(c_double), intent(in), dimension(np,ne) :: DENS, PRES, Rtot, CVtot, CPtot
    real(c_double), intent(in) :: QTRC(np,ne,3)
    real(c_double), intent(out) :: RHOQ_t(np,ne,3), RHOH(np,ne), EVAPORATE(np,ne)

    real(RP), dimension(np,ne) :: TEMP1, CPtot1, CVtot1, RHOE_t, CP_t, CV_t, t, t_cor
    real(RP) :: QTRC1(np,ne,3)
    real(DP) :: dt_
    integer :: np_, ne_, iq
    !--------------------------------------------------
    np_ = np; ne_ = ne; dt_ = dt
    TEMP1(:,:) = PRES(:,:) / ( DENS(:,:) * Rtot(:,:) )
    CPtot1(:,:) = CPtot(:,:)
    CVtot1(:,:) = CVtot(:,:)
    QTRC1(:,:,:) = QTRC(:,:,:)
    call ATMOS_PHY_MP_kessler_adjustment( np_, 1, np_, ne_, 1, ne_, 1, 1, 1, DENS, PRES, dt_, &
      TEMP1, QTRC1, CPtot1, CVtot1, RHOE_t, EVAPORATE )

    RHOQ_t(:,:,1) = 0.0_RP
    do iq = 2, 3
      t(:,:) = ( QTRC1(:,:,iq) - QTRC(:,:,iq) ) * DENS(:,:) / dt
      t_cor(:,:) = max( t(:,:), - DENS(:,:) * QTRC(:,:,iq) / dt )
      RHOQ_t(:,:,1) = RHOQ_t(:,:,1) - t_cor(:,:)
      RHOE_t(:,:) = RHOE_t(:,:) + LHV * ( t_cor(:,:) - t(:,:) )
      RHOQ_t(:,:,iq) = t_cor(:,:)
    end do
    CP_t(:,:) = ( CPtot1(:,:) - CPtot(:,:) ) / dt
    CV_t(:,:) = ( CVtot1(:,:) - CVtot(:,:) ) / dt
    RHOH(:,:) = RHOE_t(:,:) &
      - ( CP_t(:,:) + log( PRES(:,:) / PRE00 ) * ( CVtot(:,:) / CPtot(:,:) * CP_t(:,:) - CV_t(:,:) ) ) &
      * PRES(:,:) / Rtot(:,:)
  end subroutine kessler

end module compare_microphysics_f

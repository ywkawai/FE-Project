!-------------------------------------------------------------------------------
!> module bench_heve_tend_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran reference of the volume (interior)
!!      terms of the HEVE tendency of the nonhydrostatic 3D dynamical core
!!      (scale_atm_dyn_dgm_nonhydro3d_rhot_heve[_gpu]) for bench_heve_tend.cpp
!!      (C++ main program), on the hexahedral element with p_h = p_v:
!!
!!        CPU: the element loop of atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend
!!             (Div_var5 and VFilterPM1 element by element, OpenMP)
!!        GPU: atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_interior_gpu
!!             (flux kernel, ElementOperationGPU_DivVar5, ElementOperationGPU_VFilterPM1
!!             and the tendency kernel; OpenACC builds only)
!!
!!      The loops are copied from the solvers, with the mesh replaced by arrays:
!!        lmesh%Gsqrt, lmesh%GI3(:,:,1:2), lmesh%Escale(:,:,d,d) -> Gsqrt, G13, G23, E11, E22, E33 (Np,Ne)
!!        lmesh%GsqrtH, CORIOLIS                                   -> GsqrtH, Coriolis (Nnode_h1D**2,Ne2D)
!!        lmesh%EMap3Dto2D(ke)                                     -> mod(ke-1, Ne2D) + 1
!!      and NeA = Ne (no halo). The boundary flux del_flux(NfpTot,5,Ne) is an input.
!!
!!      The arrays come from C++ (utility::DualArray). With OpenACC they have
!!      been copied to the device by acc_copyin, so the `present` clauses find them.
!!      The GPU kernels are launched asynchronously on queue 1; call
!!      felib_heve_f_wait before reading the results.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module bench_heve_tend_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
#ifdef _OPENACC
  use scale_element_operation_gpu_driver
#endif
  implicit none
  private

  integer, parameter :: DENS_VID = 1, RHOT_VID = 2, MOMZ_VID = 3, MOMX_VID = 4, MOMY_VID = 5
  integer, parameter :: PRGVAR_NUM = 5

  type(HexahedralElement), target, save :: elem
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr
#ifdef _OPENACC
  type(ElementOperationGPUDriver), save :: driver
#endif
  logical, save :: initialized = .false.

contains

  !> Set up the element (p_h = p_v = porder, not lumped), its tensor-product
  !! operator and the GPU driver. ok = 0 if the Fortran side is not built with RP = double.
  subroutine felib_heve_f_init( porder, ok ) bind(C, name="felib_heve_f_init")
    integer(c_int), value :: porder
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_heve_f_final()

    call elem%Init( porder, porder, .false. )
    call ElementOperationTensorprod3D_create( elem, optr )
    call optr%Setup_ModalFilter( 0.5_RP, 36.0_RP, 16, 0.5_RP, 36.0_RP, 16 )
#ifdef _OPENACC
    call driver%Init( optr )
#endif
    initialized = .true.
    ok = 1
    return
  end subroutine felib_heve_f_init

  subroutine felib_heve_f_final() bind(C, name="felib_heve_f_final")
    if ( .not. initialized ) return
#ifdef _OPENACC
    call driver%Final()
#endif
    call optr%Final()
    deallocate( optr )
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_heve_f_final

  subroutine felib_heve_f_wait() bind(C, name="felib_heve_f_wait")
    !$acc wait
    return
  end subroutine felib_heve_f_wait

  !-- CPU ------------------------------------------------------------------

  subroutine felib_heve_f_tend_cpu( ne, ne2d, grav,             &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  &
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,        &
    DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DPhydDy,              &
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,          &
    PRES_hyd, Rtot, CPtot, Gsqrt, GsqrtH, G13, G23, E11, E22, E33 ) &
      bind(C, name="felib_heve_f_tend_cpu")
    integer(c_int), value :: ne, ne2d
    real(c_double), value :: grav
    real(RP), intent(inout) :: DENS_dt(*), MOMX_dt(*), MOMY_dt(*), MOMZ_dt(*), RHOT_dt(*)
    real(RP), intent(in) :: DDENS_(*), MOMX_(*), MOMY_(*), MOMZ_(*), DRHOT_(*), DPRES_(*), del_flux(*)
    real(RP), intent(in) :: DENS_hyd(*), THERM_hyd(*), Coriolis(*), DPhydDx(*), DPhydDy(*)
    real(RP), intent(in) :: DENS_tp(*), MOMX_tp(*), MOMY_tp(*), MOMZ_tp(*), RHOT_tp(*), RHOH_p(*)
    real(RP), intent(in) :: PRES_hyd(*), Rtot(*), CPtot(*), Gsqrt(*), GsqrtH(*), G13(*), G23(*)
    real(RP), intent(in) :: E11(*), E22(*), E33(*)
    !-------------------------------------------------------
    call cal_tend_cpu( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,     &
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,              &
      DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DPhydDy,                    &
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,                &
      PRES_hyd, Rtot, CPtot, Gsqrt, GsqrtH, G13, G23, E11, E22, E33,      &
      grav, elem%Np, elem%Nnode_h1D**2, elem%NfpTot, ne, ne2d )
    return
  end subroutine felib_heve_f_tend_cpu

  !> The element loop of atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend
  subroutine cal_tend_cpu( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,               &
    DENS_hyd, THERM_hyd, CORIOLIS, DPhydDx, DPhydDy,                     &
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,                 &
    PRES_hyd, Rtot, CPtot, Gsqrt, GsqrtH, G13, G23, E11_, E22_, E33_,    &
    Grav, Np, Np2D, NfpTot, Ne, Ne2D )
    implicit none
    integer, intent(in) :: Np, Np2D, NfpTot, Ne, Ne2D
    real(RP), intent(in) :: Grav
    real(RP), intent(out) :: DENS_dt(Np,Ne), MOMX_dt(Np,Ne), MOMY_dt(Np,Ne), MOMZ_dt(Np,Ne), RHOT_dt(Np,Ne)
    real(RP), intent(in)  :: DDENS_(Np,Ne), MOMX_(Np,Ne), MOMY_(Np,Ne), MOMZ_(Np,Ne), DRHOT_(Np,Ne), DPRES_(Np,Ne)
    real(RP), intent(in)  :: del_flux(NfpTot,PRGVAR_NUM,Ne)
    real(RP), intent(in)  :: DENS_hyd(Np,Ne), THERM_hyd(Np,Ne), CORIOLIS(Np2D,Ne2D)
    real(RP), intent(in)  :: DPhydDx(Np,Ne), DPhydDy(Np,Ne)
    real(RP), intent(in)  :: DENS_tp(Np,Ne), MOMX_tp(Np,Ne), MOMY_tp(Np,Ne), MOMZ_tp(Np,Ne), RHOT_tp(Np,Ne)
    real(RP), intent(in)  :: RHOH_p(Np,Ne), PRES_hyd(Np,Ne), Rtot(Np,Ne), CPtot(Np,Ne)
    real(RP), intent(in)  :: Gsqrt(Np,Ne), GsqrtH(Np2D,Ne2D), G13(Np,Ne), G23(Np,Ne)
    real(RP), intent(in)  :: E11_(Np,Ne), E22_(Np,Ne), E33_(Np,Ne)

    real(RP) :: Flux(Np,3,5), DFlux(Np,4,5)
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: cor
    real(RP) :: drho(Np)
    real(RP) :: RDENS_(Np), GsqrtV(Np), RGsqrtV(Np), RGsqrt(Np)
    real(RP) :: RHOT_tp_(Np)
    real(RP) :: Gsqrt_, GsqrtDPRES_, E11, E22, E33
    integer :: ke, ke2d, p
    !-------------------------------------------------------

    !$omp parallel do private( ke, ke2d, p, cor,                 &
    !$omp u_, v_, w_, pt_,                                       &
    !$omp drho,                                                  &
    !$omp RDENS_, RGsqrt, GsqrtV, RGsqrtV, Gsqrt_, GsqrtDPRES_,  &
    !$omp RHOT_tp_,                                              &
    !$omp E11, E22, E33, DFlux, Flux    )
    do ke = 1, Ne
      !--
      ke2d = mod(ke - 1, Ne2D) + 1

      do p=1, Np
        GsqrtV(p)  = Gsqrt(p,ke) / GsqrtH(elem%IndexH2Dto3D(p),ke2d)
        RGsqrtV(p) = 1.0_RP / GsqrtV(p)
        RGsqrt(p) = 1.0_RP / Gsqrt(p,ke)
        RDENS_(p) = 1.0_RP / (DDENS_(p,ke) + DENS_hyd(p,ke))
      end do

      do p=1, Np
        RHOT_tp_(p) = RHOT_tp(p,ke) &
          + RHOH_p(p,ke) * Rtot(p,ke) * ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) &
            / ( CPtot(p,ke) * ( PRES_hyd(p,ke) + DPRES_(p,ke) ) )
      end do

      !--

      do p=1, Np
        Gsqrt_ = Gsqrt(p,ke)
        Flux(p,1,DENS_VID) = Gsqrt_ * MOMX_(p,ke)
        Flux(p,2,DENS_VID) = Gsqrt_ * MOMY_(p,ke)
        Flux(p,3,DENS_VID) = Gsqrt_ * ( &
            MOMZ_(p,ke) * RGsqrtV(p)        &
          + G13(p,ke) * MOMX_(p,ke) &
          + G23(p,ke) * MOMY_(p,ke) )
      end do
      do p=1, Np
        pt_ = ( THERM_hyd(p,ke) + DRHOT_(p,ke) ) * RDENS_(p)

        Flux(p,1,RHOT_VID) = Flux(p,1,DENS_VID) * pt_
        Flux(p,2,RHOT_VID) = Flux(p,2,DENS_VID) * pt_
        Flux(p,3,RHOT_VID) = Flux(p,3,DENS_VID) * pt_

        w_ = MOMZ_(p,ke) * RDENS_(p)
        Flux(p,1,MOMZ_VID) = Flux(p,1,DENS_VID) * w_
        Flux(p,2,MOMZ_VID) = Flux(p,2,DENS_VID) * w_
        Flux(p,3,MOMZ_VID) = Flux(p,3,DENS_VID) * w_ + Gsqrt(p,ke) * DPRES_(p,ke) * RGsqrtV(p)
      end do
      do p=1, Np
        GsqrtDPRES_ = Gsqrt(p,ke) * DPRES_(p,ke)

        u_ = MOMX_(p,ke) * RDENS_(p)
        Flux(p,1,MOMX_VID) = Flux(p,1,DENS_VID) * u_ + GsqrtDPRES_
        Flux(p,2,MOMX_VID) = Flux(p,2,DENS_VID) * u_
        Flux(p,3,MOMX_VID) = Flux(p,3,DENS_VID) * u_ + GsqrtDPRES_ * G13(p,ke)

        v_ = MOMY_(p,ke) * RDENS_(p)
        Flux(p,1,MOMY_VID) = Flux(p,1,DENS_VID) * v_
        Flux(p,2,MOMY_VID) = Flux(p,2,DENS_VID) * v_ + GsqrtDPRES_
        Flux(p,3,MOMY_VID) = Flux(p,3,DENS_VID) * v_ + GsqrtDPRES_ * G23(p,ke)
      end do

      call optr%Div_var5( &
        Flux, del_flux(:,:,ke), & ! (in)
        DFlux                   ) ! (out)

      do p=1, Np
        E11 = E11_(p,ke)
        E22 = E22_(p,ke)
        E33 = E33_(p,ke)

        DENS_dt(p,ke) = - ( &
              E11 * DFlux(p,1,DENS_VID)    &
            + E22 * DFlux(p,2,DENS_VID)    &
            + E33 * DFlux(p,3,DENS_VID)    &
            + DFlux(p,4,DENS_VID) ) * RGsqrt(p) &
            + DENS_tp(p,ke)

        RHOT_dt(p,ke) = - ( &
              E11 * DFlux(p,1,RHOT_VID)    &
            + E22 * DFlux(p,2,RHOT_VID)    &
            + E33 * DFlux(p,3,RHOT_VID)    &
            + DFlux(p,4,RHOT_VID) ) * RGsqrt(p) &
            + RHOT_tp_(p)
      end do

      call optr%VFilterPM1( DDENS_(:,ke), & ! (in)
        drho ) ! (out)

      do p=1, Np
        E11 = E11_(p,ke)
        E22 = E22_(p,ke)
        E33 = E33_(p,ke)

        MOMZ_dt(p,ke) = - ( &
              E11 * DFlux(p,1,MOMZ_VID)     &
            + E22 * DFlux(p,2,MOMZ_VID)     &
            + E33 * DFlux(p,3,MOMZ_VID)     &
            + DFlux(p,4,MOMZ_VID) ) * RGsqrt(p) &
            - Grav * drho(p)            &
            + MOMZ_tp(p,ke)
      end do

      !--
      do p=1, Np
        cor = CORIOLIS(elem%IndexH2Dto3D(p),ke2d)
        MOMX_dt(p,ke) = - DPhydDx(p,ke) &
                        + cor * MOMY_(p,ke)
        MOMY_dt(p,ke) = - DPhydDy(p,ke) &
                        - cor * MOMX_(p,ke)
      end do

      do p=1, Np
        E11 = E11_(p,ke)
        E22 = E22_(p,ke)
        E33 = E33_(p,ke)

        MOMX_dt(p,ke) = MOMX_dt(p,ke) - ( &
              E11 * DFlux(p,1,MOMX_VID)    &
            + E22 * DFlux(p,2,MOMX_VID)    &
            + E33 * DFlux(p,3,MOMX_VID)    &
            + DFlux(p,4,MOMX_VID) ) * RGsqrt(p) &
            + MOMX_tp(p,ke)

        MOMY_dt(p,ke) = MOMY_dt(p,ke) - ( &
              E11 * DFlux(p,1,MOMY_VID)    &
            + E22 * DFlux(p,2,MOMY_VID)    &
            + E33 * DFlux(p,3,MOMY_VID)    &
            + DFlux(p,4,MOMY_VID) ) * RGsqrt(p) &
            + MOMY_tp(p,ke)
      end do
    end do

    return
  end subroutine cal_tend_cpu

  !-- GPU (OpenACC builds only) -------------------------------------------
#ifdef _OPENACC

  !> work: Flux2D(nh*nh,5,nv,Ne,2), FluxZ_store(nh*nh,5,nv,Ne), tend_tmp(nh*nh,5,nv,Ne), drho(Np,Ne)
  subroutine felib_heve_f_tend_gpu( ne, ne2d, grav,             &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  &
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,        &
    DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DPhydDy,              &
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,          &
    PRES_hyd, Rtot, CPtot, Gsqrt, GsqrtH, G13, G23, E11, E22, E33, &
    Flux2D, FluxZ_store, tend_tmp, drho ) &
      bind(C, name="felib_heve_f_tend_gpu")
    integer(c_int), value :: ne, ne2d
    real(c_double), value :: grav
    real(RP), intent(inout) :: DENS_dt(*), MOMX_dt(*), MOMY_dt(*), MOMZ_dt(*), RHOT_dt(*)
    real(RP), intent(in) :: DDENS_(*), MOMX_(*), MOMY_(*), MOMZ_(*), DRHOT_(*), DPRES_(*), del_flux(*)
    real(RP), intent(in) :: DENS_hyd(*), THERM_hyd(*), Coriolis(*), DPhydDx(*), DPhydDy(*)
    real(RP), intent(in) :: DENS_tp(*), MOMX_tp(*), MOMY_tp(*), MOMZ_tp(*), RHOT_tp(*), RHOH_p(*)
    real(RP), intent(in) :: PRES_hyd(*), Rtot(*), CPtot(*), Gsqrt(*), GsqrtH(*), G13(*), G23(*)
    real(RP), intent(in) :: E11(*), E22(*), E33(*)
    real(RP), intent(inout) :: Flux2D(*), FluxZ_store(*), tend_tmp(*), drho(*)
    !-------------------------------------------------------
    call cal_tend_interior_gpu( DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt, &
      DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,                    &
      DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DPhydDy,                         &
      DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,                     &
      PRES_hyd, Rtot, CPtot, Gsqrt, GsqrtH, G13, G23, E11, E22, E33,           &
      Flux2D, FluxZ_store, tend_tmp, drho,                                     &
      grav, elem%Nnode_h1D, elem%Nnode_v, elem%NfpTot, ne, ne2d )
    return
  end subroutine felib_heve_f_tend_gpu

  !> atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend_interior_gpu
  subroutine cal_tend_interior_gpu( &
    DENS_dt, MOMX_dt, MOMY_dt, MOMZ_dt, RHOT_dt,                  & ! (out)
    DDENS_, MOMX_, MOMY_, MOMZ_, DRHOT_, DPRES_, del_flux,        & ! (in)
    DENS_hyd, THERM_hyd, Coriolis, DPhydDx, DphydDy,              & ! (in)
    DENS_tp, MOMX_tp, MOMY_tp, MOMZ_tp, RHOT_tp, RHOH_p,          & ! (in)
    PRES_hyd, Rtot, CPtot,                                        & ! (in)
    Gsqrt,GsqrtH,G13,G23, E11,E22,E33,                            & ! (in)
    Flux2D, FluxZ_store, tend_tmp, drho,                          & ! (work)
    Grav, Nnode_h1D, Nnode_v, NfpTot, Ne, Ne2D )                    ! (in)
    implicit none
    integer, intent(in) :: Nnode_h1D, Nnode_v, NfpTot, Ne, Ne2D
    real(RP), intent(in) :: Grav
    real(RP), intent(out) :: DENS_dt(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(out) :: MOMX_dt(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(out) :: MOMY_dt(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(out) :: MOMZ_dt(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(out) :: RHOT_dt(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: DDENS_(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: MOMX_(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: MOMY_(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: MOMZ_(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: DRHOT_(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: DPRES_(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: del_flux(NfpTot,PRGVAR_NUM,Ne)
    real(RP), intent(in)  :: DENS_hyd(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: THERM_hyd(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: Coriolis(Nnode_h1D**2,Ne2D)
    real(RP), intent(in)  :: DPhydDx(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: DPhydDy(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: DENS_tp(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: MOMX_tp(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: MOMY_tp(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: MOMZ_tp(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: RHOT_tp(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: RHOH_p (Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: PRES_hyd(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: Rtot(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: CPtot(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: Gsqrt(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: GsqrtH(Nnode_h1D**2,Ne2D)
    real(RP), intent(in) :: G13(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in) :: G23(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: E11(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: E22(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(in)  :: E33(Nnode_h1D**2,Nnode_v,Ne)
    real(RP), intent(out) :: Flux2D(Nnode_h1D**2,5,Nnode_v,Ne,2)
    real(RP), intent(out) :: FluxZ_store(Nnode_h1D**2,5,Nnode_v,Ne)
    real(RP), intent(out) :: tend_tmp(Nnode_h1D**2,5,Nnode_v,Ne)
    real(RP), intent(out) :: drho(Nnode_h1D**2,Nnode_v,Ne)

    integer :: ke, ke2D, ph,pz

    real(RP) :: mflxX, mflxY, mflxZ
    real(RP) :: u_, v_, w_, pt_
    real(RP) :: cor
    real(RP) :: RDENS_, GsqrtV, RGsqrtV, RGsqrt
    real(RP) :: Gsqrt_, GsqrtDPRES_
    !----------------------------

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DDENS_,MOMX_,MOMY_,MOMZ_,DRHOT_,DPRES_,DENS_hyd,THERM_hyd,Flux2D,FluxZ_store, &
    !$acc           Gsqrt,GsqrtH,G13,G23) async(1)
    do ke = 1, Ne
    do pz=1, Nnode_v
      ke2d = mod(ke - 1, Ne2D) + 1
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        Gsqrt_ = Gsqrt(ph,pz,ke)
        GsqrtV  = Gsqrt_ / GsqrtH(ph,ke2d)
        RGsqrtV = 1.0_RP / GsqrtV
        RGsqrt  = 1.0_RP / Gsqrt_
        RDENS_  = 1.0_RP / (DDENS_(ph,pz,ke) + DENS_hyd(ph,pz,ke))

        !-
        mflxX = Gsqrt_ * MOMX_(ph,pz,ke)
        mflxY = Gsqrt_ * MOMY_(ph,pz,ke)
        mflxZ = Gsqrt_ * ( &
            MOMZ_(ph,pz,ke) * RGsqrtV        &
          + G13(ph,pz,ke) * MOMX_(ph,pz,ke) &
          + G23(ph,pz,ke) * MOMY_(ph,pz,ke) )

        Flux2D(ph,DENS_VID,pz,ke,1) = mflxX
        Flux2D(ph,DENS_VID,pz,ke,2) = mflxY
        FluxZ_store(ph,DENS_VID,pz,ke) = mflxZ

        !-
        pt_ = ( THERM_hyd(ph,pz,ke) + DRHOT_(ph,pz,ke) ) * RDENS_

        Flux2D(ph,RHOT_VID,pz,ke,1) = mflxX * pt_
        Flux2D(ph,RHOT_VID,pz,ke,2) = mflxY * pt_
        FluxZ_store(ph,RHOT_VID,pz,ke) = mflxZ * pt_

        !-
        GsqrtDPRES_ = Gsqrt_ * DPRES_(ph,pz,ke)
        w_ = MOMZ_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMZ_VID,pz,ke,1) = mflxX * w_
        Flux2D(ph,MOMZ_VID,pz,ke,2) = mflxY * w_
        FluxZ_store(ph,MOMZ_VID,pz,ke) = mflxZ * w_ + GsqrtDPRES_ * RGsqrtV

        !-
        u_ = MOMX_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMX_VID,pz,ke,1) = mflxX * u_ + GsqrtDPRES_
        Flux2D(ph,MOMX_VID,pz,ke,2) = mflxY * u_
        FluxZ_store(ph,MOMX_VID,pz,ke) = mflxZ * u_ + GsqrtDPRES_ * G13(ph,pz,ke)

        v_ = MOMY_(ph,pz,ke) * RDENS_
        Flux2D(ph,MOMY_VID,pz,ke,1) = mflxX * v_
        Flux2D(ph,MOMY_VID,pz,ke,2) = mflxY * v_ + GsqrtDPRES_
        FluxZ_store(ph,MOMY_VID,pz,ke) = mflxZ * v_ + GsqrtDPRES_ * G23(ph,pz,ke)
      end do
    end do
    end do

    call ElementOperationGPU_DivVar5( driver, Flux2D(:,:,:,:,1), Flux2D(:,:,:,:,2), FluxZ_store, del_flux, &
      E11, E22, E33, Gsqrt, Ne, tend_tmp )

    call ElementOperationGPU_VFilterPM1( driver, DDENS_, Ne, Ne, &
      drho )

    !$acc parallel loop gang collapse(2) &
    !$acc   present(DENS_dt,MOMX_dt,MOMY_dt,MOMZ_dt,RHOT_dt, DPhydDx,DPhydDy,Coriolis, tend_tmp, drho, &
    !$acc           DENS_tp,MOMX_tp,MOMY_tp,MOMZ_tp,RHOT_tp,RHOH_p,PRES_hyd,THERM_hyd,DRHOT_,DPRES_,Rtot,CPtot, &
    !$acc           MOMX_,MOMY_) async(1)
    do ke = 1, Ne
    do pz=1, Nnode_v
      ke2d = mod(ke - 1, Ne2D) + 1
      !$acc loop vector
      do ph=1, Nnode_h1D**2
        DENS_dt(ph,pz,ke) = - tend_tmp(ph,DENS_VID,pz,ke) &
                            + DENS_tp(ph,pz,ke)
        RHOT_dt(ph,pz,ke) = - tend_tmp(ph,RHOT_VID,pz,ke) &
                            + RHOT_tp(ph,pz,ke)                                                      &
                            + RHOH_p(ph,pz,ke) * Rtot(ph,pz,ke) * ( THERM_hyd(ph,pz,ke) + DRHOT_(ph,pz,ke) ) &
                              / ( CPtot(ph,pz,ke) * ( PRES_hyd(ph,pz,ke) + DPRES_(ph,pz,ke) ) )

        MOMZ_dt(ph,pz,ke) = - tend_tmp(ph,MOMZ_VID,pz,ke) &
                        - Grav * drho(ph,pz,ke) &
                        + MOMZ_tp(ph,pz,ke)

        cor = CORIOLIS(ph,ke2d)
        MOMX_dt(ph,pz,ke) = - tend_tmp(ph,MOMX_VID,pz,ke) &
                        - DPhydDx(ph,pz,ke) &
                        + cor * MOMY_(ph,pz,ke) &
                        + MOMX_tp(ph,pz,ke)
        MOMY_dt(ph,pz,ke) = - tend_tmp(ph,MOMY_VID,pz,ke) &
                        - DPhydDy(ph,pz,ke) &
                        - cor * MOMX_(ph,pz,ke) &
                        + MOMY_tp(ph,pz,ke)
      end do
    end do
    end do
    return
  end subroutine cal_tend_interior_gpu

#endif

end module bench_heve_tend_f

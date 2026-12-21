!-------------------------------------------------------------------------------
!> module bench_element_operation_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran element operations of the
!!      hexahedral element for bench_element_operation.cpp (C++ main program):
!!      the GPU driver (ElementOperationGPU_*, batched over the elements;
!!      OpenACC builds only, as the driver module itself) and
!!      the CPU path of the solvers (type-bound procedures of
!!      ElementOperationTensorProd3D_P*, applied element by element in an
!!      OpenMP loop as in the CPU solvers).
!!
!!      The arrays come from C++ (utility::DualArray). With OpenACC they have
!!      been copied to the device by acc_copyin, so the `present` clauses of the
!!      GPU kernels find them. The GPU kernels are launched asynchronously on
!!      queue 1; call felib_bench_f_wait before reading the results.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module bench_element_operation_f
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

  type(HexahedralElement), target, save :: elem
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr
#ifdef _OPENACC
  type(ElementOperationGPUDriver), save :: driver
#endif
  logical, save :: initialized = .false.

contains

  !> Set up the element (p_h = p_v = porder, not lumped), its tensor-product
  !! operator with the modal filter, and the GPU driver.
  !! ok = 0 if the Fortran side is not built with RP = double.
  subroutine felib_bench_f_init( porder, etac_h, alpha_h, ord_h, etac_v, alpha_v, ord_v, ok ) &
      bind(C, name="felib_bench_f_init")
    integer(c_int), value :: porder
    real(c_double), value :: etac_h, alpha_h, etac_v, alpha_v
    integer(c_int), value :: ord_h, ord_v
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_bench_f_final()

    call elem%Init( porder, porder, .false. )
    call ElementOperationTensorprod3D_create( elem, optr )
    call optr%Setup_ModalFilter( etac_h, alpha_h, ord_h, etac_v, alpha_v, ord_v )
#ifdef _OPENACC
    call driver%Init( optr )
#endif
    initialized = .true.
    ok = 1
    return
  end subroutine felib_bench_f_init

  subroutine felib_bench_f_final() bind(C, name="felib_bench_f_final")
    if ( .not. initialized ) return
#ifdef _OPENACC
    call driver%Final()
#endif
    call optr%Final()
    deallocate( optr )
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_bench_f_final

  !> Wait for the asynchronous GPU kernels (no-op without OpenACC).
  subroutine felib_bench_f_wait() bind(C, name="felib_bench_f_wait")
    !$acc wait
    return
  end subroutine felib_bench_f_wait

  !-- GPU driver (layouts as in the GPU solvers; built only with OpenACC) ---
#ifdef _OPENACC

  !> div(nh,nh,5,nv,Ne) = ( E11 Dx Fx + E22 Dy Fy + E33 Dz Fz + Lift ebnd ) / Gsqrt
  subroutine felib_bench_f_divvar5_gpu( ne, fx, fy, fz, ebnd, e11, e22, e33, gsqrt, div ) &
      bind(C, name="felib_bench_f_divvar5_gpu")
    integer(c_int), value :: ne
    real(RP), intent(in) :: fx(*), fy(*), fz(*), ebnd(*)
    real(RP), intent(in) :: e11(*), e22(*), e33(*), gsqrt(*)
    real(RP), intent(inout) :: div(*)
    !-------------------------------------------------------
    call ElementOperationGPU_DivVar5( driver, fx, fy, fz, ebnd, e11, e22, e33, gsqrt, ne, div )
    return
  end subroutine felib_bench_f_divvar5_gpu

  !> vec_out(Np,Ne) = VFilterPM1 vec_in(Np,Ne)
  subroutine felib_bench_f_vfilterpm1_gpu( ne, vec_in, vec_out ) &
      bind(C, name="felib_bench_f_vfilterpm1_gpu")
    integer(c_int), value :: ne
    real(RP), intent(in) :: vec_in(*)
    real(RP), intent(inout) :: vec_out(*)
    !-------------------------------------------------------
    call ElementOperationGPU_VFilterPM1( driver, vec_in, ne, ne, vec_out )
    return
  end subroutine felib_bench_f_vfilterpm1_gpu

  !> vec_out(Np,Ne,5) = FilterMat vec_in(Np,Ne,5); work(Np,Ne) is scratch
  subroutine felib_bench_f_modalfilter_var5_gpu( ne, vec_in, work, vec_out ) &
      bind(C, name="felib_bench_f_modalfilter_var5_gpu")
    integer(c_int), value :: ne
    real(RP), intent(in) :: vec_in(*)
    real(RP), intent(inout) :: work(*), vec_out(*)
    !-------------------------------------------------------
    call ElementOperationGPU_ModalFilter_var5( driver, vec_in, work, ne, vec_out )
    return
  end subroutine felib_bench_f_modalfilter_var5_gpu

#endif

  !-- CPU path (element by element, as in the CPU solvers) ----------------

  !> div(Np,Ne,5) = ( E11 DFlux(:,1) + E22 DFlux(:,2) + E33 DFlux(:,3) + DFlux(:,4) ) / Gsqrt,
  !! DFlux = Div_var5( flux(Np,3,5,ke), ebnd(NfpTot,5,ke) )
  !! (scale_atm_dyn_dgm_nonhydro3d_rhot_heve: atm_dyn_dgm_nonhydro3d_rhot_heve_cal_tend)
  subroutine felib_bench_f_divvar5_cpu( ne, flux, ebnd, e11, e22, e33, gsqrt, div ) &
      bind(C, name="felib_bench_f_divvar5_cpu")
    integer(c_int), value :: ne
    real(RP), intent(in) :: flux(elem%Np,3,5,ne), ebnd(elem%NfpTot,5,ne)
    real(RP), intent(in) :: e11(elem%Np,ne), e22(elem%Np,ne), e33(elem%Np,ne), gsqrt(elem%Np,ne)
    real(RP), intent(inout) :: div(elem%Np,ne,5)

    real(RP) :: dflux(elem%Np,4,5)
    real(RP) :: rgsqrt(elem%Np)
    integer :: ke, iv, p
    !-------------------------------------------------------

    !$omp parallel do private(ke, iv, p, dflux, rgsqrt)
    do ke=1, ne
      call optr%Div_var5( flux(:,:,:,ke), ebnd(:,:,ke), dflux )
      rgsqrt(:) = 1.0_RP / gsqrt(:,ke)
      do iv=1, 5
      do p=1, elem%Np
        div(p,ke,iv) = ( e11(p,ke) * dflux(p,1,iv) + e22(p,ke) * dflux(p,2,iv) &
                       + e33(p,ke) * dflux(p,3,iv) + dflux(p,4,iv) ) * rgsqrt(p)
      end do
      end do
    end do
    return
  end subroutine felib_bench_f_divvar5_cpu

  !> vec_out(:,ke) = VFilterPM1 vec_in(:,ke)
  subroutine felib_bench_f_vfilterpm1_cpu( ne, vec_in, vec_out ) &
      bind(C, name="felib_bench_f_vfilterpm1_cpu")
    integer(c_int), value :: ne
    real(RP), intent(in) :: vec_in(elem%Np,ne)
    real(RP), intent(inout) :: vec_out(elem%Np,ne)
    integer :: ke
    !-------------------------------------------------------

    !$omp parallel do
    do ke=1, ne
      call optr%VFilterPM1( vec_in(:,ke), vec_out(:,ke) )
    end do
    return
  end subroutine felib_bench_f_vfilterpm1_cpu

  !> vec_out(:,ke,:) = FilterMat vec_in(:,ke,:), gathering the five variables
  !! of an element as the CPU solver does (scale_atm_dyn_dgm_modalfilter)
  subroutine felib_bench_f_modalfilter_var5_cpu( ne, vec_in, vec_out ) &
      bind(C, name="felib_bench_f_modalfilter_var5_cpu")
    integer(c_int), value :: ne
    real(RP), intent(in) :: vec_in(elem%Np,ne,5)
    real(RP), intent(inout) :: vec_out(elem%Np,ne,5)

    real(RP) :: tmp(elem%Np,5), tmp_out(elem%Np,5), work(elem%Np)
    integer :: ke, iv
    !-------------------------------------------------------

    !$omp parallel do private(ke, iv, tmp, tmp_out, work)
    do ke=1, ne
      do iv=1, 5
        tmp(:,iv) = vec_in(:,ke,iv)
      end do
      call optr%ModalFilter_var5( tmp, work, tmp_out )
      do iv=1, 5
        vec_out(:,ke,iv) = tmp_out(:,iv)
      end do
    end do
    return
  end subroutine felib_bench_f_modalfilter_var5_cpu

end module bench_element_operation_f

!-------------------------------------------------------------------------------
!> module compare_trcadvect_tend_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_trcadvect_tend.cpp
!!      (C++ main program), which compares the tracer advection coupled with the
!!      nonhydrostatic 3D dynamical cores (scale_atm_dyn_dgm_trcadvect3d_heve) and
!!      the modal filter of tracers on the same inputs. The arrays come from C++
!!      (host arrays) with the shapes of the Fortran dummy arguments. Host builds only.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_trcadvect_tend_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_atm_dyn_dgm_modalfilter, only: atm_dyn_dgm_tracer_modalfilter_apply
  use scale_atm_dyn_dgm_trcadvect3d_heve
  implicit none
  private

  type(HexahedralElement), target, save :: elem
  type(MeshCubeDom3D), target, save :: mesh
  type(SparseMat), target, save :: Dx, Dy, Dz, Lift
  type(SparseMat), save :: FaceIntMat
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr_tp
  type(ElementOperationGeneral), target, save :: optr_g
  class(ElementOperationBase3D), pointer, save :: optr => null()
  logical, save :: initialized = .false.

contains

  !> Set up the element, the periodic mesh, the operator (tensorprod /= 0: ElementOperationTensorProd3D,
  !! otherwise ElementOperationGeneral) with the modal filter of tracers, and the tracer advection.
  !! ok = 0 if the Fortran side is not built with RP = double.
  subroutine felib_cmp_trc_f_init( porder_h, porder_v, tensorprod, NeGX, NeGY, NeGZ, &
      xmax, ymax, zmax, etac, alpha, ord, Np, Ne, NeA, NfpTot, ok ) bind(C, name="felib_cmp_trc_f_init")
    integer(c_int), value :: porder_h, porder_v, tensorprod, NeGX, NeGY, NeGZ, ord
    real(c_double), value :: xmax, ymax, zmax, etac, alpha
    integer(c_int), intent(out) :: Np, Ne, NeA, NfpTot, ok
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_trc_f_final()

    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1 )
    call Dy%Init( elem%Dx2 )
    call Dz%Init( elem%Dx3 )
    call Lift%Init( elem%Lift )
    if ( tensorprod /= 0 ) then
      call ElementOperationTensorprod3D_create( elem, optr_tp )
      optr => optr_tp
    else
      call optr_g%Init( elem, Dx, Dy, Dz, Lift )
      optr => optr_g
    end if
    call optr%Setup_ModalFilter_tracer( etac, alpha, ord, etac, alpha, ord )

    call mesh%Init( NeGX, NeGY, NeGZ, 0.0_RP, xmax, 0.0_RP, ymax, 0.0_RP, zmax, &
      .true., .true., .true., elem, 1, 1, 1, nproc=1, myrank=0 )
    call mesh%Generate()
    call atm_dyn_dgm_trcadvect3d_heve_Init( mesh, FaceIntMat )

    Np = elem%Np
    Ne = mesh%lcmesh_list(1)%Ne
    NeA = mesh%lcmesh_list(1)%NeA
    NfpTot = elem%NfpTot
    initialized = .true.
    ok = 1
    return
  end subroutine felib_cmp_trc_f_init

  subroutine felib_cmp_trc_f_final() bind(C, name="felib_cmp_trc_f_final")
    if ( .not. initialized ) return
    call atm_dyn_dgm_trcadvect3d_heve_Final()
    call FaceIntMat%Final()
    call optr%Final()
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    nullify( optr )
    call mesh%Final()
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_cmp_trc_f_final

  subroutine felib_cmp_trc_f_set_vcoord( Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_trc_f_set_vcoord")
    integer(c_int), value :: Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    call mesh%Set_geometric_with_vcoord( 1, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_trc_f_set_vcoord

  !> rkstage: 1-based
  subroutine felib_cmp_trc_f_save_massflux( Np, NeA, NfpTot, Ne, MFLX_x, MFLX_y, MFLX_z, alph_M, alph_P, &
      DDENS, MOMX, MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd, rkstage, wh, wv, is_hevi, &
      alph_vi )                                                                                          &
      bind(C, name="felib_cmp_trc_f_save_massflux")
    integer(c_int), value :: Np, NeA, NfpTot, Ne, rkstage, is_hevi
    real(c_double), intent(inout), dimension(Np,NeA) :: MFLX_x, MFLX_y, MFLX_z
    real(c_double), intent(inout), dimension(NfpTot,Ne) :: alph_M, alph_P, alph_vi
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd
    real(c_double), value :: wh, wv
    ! Rtot, CVtot and CPtot are not used
    call atm_dyn_dgm_trcadvect3d_save_massflux( MFLX_x, MFLX_y, MFLX_z, alph_M, alph_P, alph_vi, &
      DDENS, MOMX, MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd, PRES_hyd, PRES_hyd, PRES_hyd, &
      mesh%lcmesh_list(1), elem, rkstage, wh, wv, is_hevi /= 0 )
    return
  end subroutine felib_cmp_trc_f_save_massflux

  subroutine felib_cmp_trc_f_alphdens_advtest( Np, NeA, NfpTot, Ne, alph_M, alph_P, &
      DDENS, MOMX, MOMY, MOMZ, DENS_hyd ) bind(C, name="felib_cmp_trc_f_alphdens_advtest")
    integer(c_int), value :: Np, NeA, NfpTot, Ne
    real(c_double), intent(inout), dimension(NfpTot,Ne) :: alph_M, alph_P
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, MOMZ, DENS_hyd
    associate( lc => mesh%lcmesh_list(1) )
    call atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest( alph_M, alph_P, &
      DDENS, MOMX, MOMY, MOMZ, DENS_hyd, lc%Gsqrt,                          &
      lc%normal_fn(:,:,1), lc%normal_fn(:,:,2), lc%normal_fn(:,:,3), lc%VMapM, lc%VMapP, lc, elem )
    end associate
    return
  end subroutine felib_cmp_trc_f_alphdens_advtest

  subroutine felib_cmp_trc_f_prep_massflux( Np, NeA, NfpTot, Ne, momflx_M, momflx_P, JFscale, &
      CFLX_x, CFLX_y, CFLX_z, MOMX, MOMY, MOMZ ) bind(C, name="felib_cmp_trc_f_prep_massflux")
    integer(c_int), value :: Np, NeA, NfpTot, Ne
    real(c_double), intent(inout), dimension(NfpTot,Ne) :: momflx_M, momflx_P, JFscale
    real(c_double), intent(inout), dimension(Np,NeA) :: CFLX_x, CFLX_y, CFLX_z
    real(c_double), intent(in), dimension(Np,NeA) :: MOMX, MOMY, MOMZ
    call atm_dyn_dgm_trcadvect3d_heve_prep_massflux( momflx_M, momflx_P, JFscale, CFLX_x, CFLX_y, CFLX_z, &
      MOMX, MOMY, MOMZ, mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    return
  end subroutine felib_cmp_trc_f_prep_massflux

  subroutine felib_cmp_trc_f_calc_fct_coef( Np, NeA, NfpTot, Ne, fct_coef, numflux, upw_sign, QTRC, &
      momflx_M, momflx_P, JFscale, RHOQ_tp, alph_M, alph_P, DENS_hyd, DDENS, DDENS0, rk_c, dt,      &
      disable_limiter ) bind(C, name="felib_cmp_trc_f_calc_fct_coef")
    integer(c_int), value :: Np, NeA, NfpTot, Ne, disable_limiter
    real(c_double), intent(inout) :: fct_coef(Np,NeA)
    real(c_double), intent(inout), dimension(NfpTot,Ne) :: numflux, upw_sign
    real(c_double), intent(in), dimension(Np,NeA) :: QTRC, RHOQ_tp, DENS_hyd, DDENS, DDENS0
    real(c_double), intent(in), dimension(NfpTot,Ne) :: momflx_M, momflx_P, JFscale, alph_M, alph_P
    real(c_double), value :: rk_c, dt
    call atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef( fct_coef, numflux, upw_sign, QTRC, &
      momflx_M, momflx_P, JFscale, RHOQ_tp, alph_M, alph_P, DENS_hyd, DDENS, DDENS0, rk_c, dt, FaceIntMat, &
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D, disable_limiter /= 0 )
    return
  end subroutine felib_cmp_trc_f_calc_fct_coef

  subroutine felib_cmp_trc_f_cal_tend( Np, NeA, NfpTot, Ne, QTRC_dt, QTRC, CFLX_x, CFLX_y, CFLX_z, &
      numflux, momflx_M, upw_sign, fct_coef, RHOQ_tp ) bind(C, name="felib_cmp_trc_f_cal_tend")
    integer(c_int), value :: Np, NeA, NfpTot, Ne
    real(c_double), intent(inout) :: QTRC_dt(Np,NeA)
    real(c_double), intent(in), dimension(Np,NeA) :: QTRC, CFLX_x, CFLX_y, CFLX_z, fct_coef, RHOQ_tp
    real(c_double), intent(in), dimension(NfpTot,Ne) :: numflux, momflx_M, upw_sign
    call atm_dyn_dgm_trcadvect3d_heve_cal_tend( QTRC_dt, QTRC, CFLX_x, CFLX_y, CFLX_z, &
      numflux, momflx_M, upw_sign, fct_coef, RHOQ_tp, optr,                            &
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    return
  end subroutine felib_cmp_trc_f_cal_tend

  subroutine felib_cmp_trc_f_tmar( Np, NeA, QTRC, DENS_hyd, DDENS ) bind(C, name="felib_cmp_trc_f_tmar")
    integer(c_int), value :: Np, NeA
    real(c_double), intent(inout) :: QTRC(Np,NeA)
    real(c_double), intent(in), dimension(Np,NeA) :: DENS_hyd, DDENS
    call atm_dyn_dgm_trcadvect3d_TMAR( QTRC, DENS_hyd, DDENS, &
      mesh%lcmesh_list(1), elem, mesh%mesh2D%lcmesh_list(1), mesh%refElem2D )
    return
  end subroutine felib_cmp_trc_f_tmar

  subroutine felib_cmp_trc_f_modalfilter( Np, NeA, QTRC, DENS_hyd, DDENS0, DDENS, apply_filter ) &
      bind(C, name="felib_cmp_trc_f_modalfilter")
    integer(c_int), value :: Np, NeA, apply_filter
    real(c_double), intent(inout) :: QTRC(Np,NeA)
    real(c_double), intent(in), dimension(Np,NeA) :: DENS_hyd, DDENS0, DDENS
    call atm_dyn_dgm_tracer_modalfilter_apply( QTRC, DENS_hyd, DDENS0, DDENS, mesh%lcmesh_list(1), elem, optr, &
      apply_filter /= 0 )
    return
  end subroutine felib_cmp_trc_f_modalfilter

  !> The negative fixer for the tracers registered to the SCALE library.
  subroutine felib_cmp_trc_f_negative_fixer( Np, NeA, nq, Q, DDENS, PRES, CVtot, CPtot, Rtot, DRHOT, &
      DENS_hyd, PRES_hyd ) bind(C, name="felib_cmp_trc_f_negative_fixer")
    use scale_localmeshfield_base, only: LocalMeshField3D, LocalMeshFieldBaseList
    use scale_atm_phy_cloud_dgm_common, only: atm_phy_cloud_dgm_common_negative_fixer
    integer(c_int), value :: Np, NeA, nq
    real(c_double), intent(inout) :: Q(Np,NeA,nq)
    real(c_double), intent(inout), dimension(Np,NeA) :: DDENS, PRES, CVtot, CPtot, Rtot, DRHOT
    real(c_double), intent(in), dimension(Np,NeA) :: DENS_hyd, PRES_hyd

    type(LocalMeshField3D), target :: lq(nq)
    type(LocalMeshFieldBaseList) :: list(nq)
    integer :: iq, nq_
    !-------------------------------------------------------
    nq_ = nq
    do iq=1, nq_
      call lq(iq)%Init( mesh%lcmesh_list(1) )
      lq(iq)%val(:,:) = Q(:,:,iq)
      list(iq)%ptr => lq(iq)
    end do
    call atm_phy_cloud_dgm_common_negative_fixer( list, DDENS, PRES, CVtot, CPtot, Rtot, &
      DENS_hyd, PRES_hyd, 1.0_RP, mesh%lcmesh_list(1), elem, nq_, DRHOT )
    do iq=1, nq_
      Q(:,:,iq) = lq(iq)%val(:,:)
      call lq(iq)%Final()
    end do
    return
  end subroutine felib_cmp_trc_f_negative_fixer

end module compare_trcadvect_tend_f

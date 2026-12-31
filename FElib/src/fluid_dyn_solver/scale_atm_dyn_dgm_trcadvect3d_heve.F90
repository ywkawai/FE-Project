!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Tracer advection
!!
!! @par Description
!!      HEVE DGM scheme for tracer advection. 
!!
!!      To preserve nonnegativity, a limiter proposed by Light and Durran (2016, MWR) is used: 
!!      we apply FCT for the lowest mode and the truncation and mass aware rescaling (TMAR).
!!
!! @par Reference
!!  - Light and Durran 2016: 
!!    Preserving Nonnegativity in Discontinuous Galerkin Approximations to Scalar Transport via Truncation and Mass Aware Rescaling (TMAR).
!!    Monthly Weather Review, 144(12), 4771–4786.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_trcadvect3d_heve
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_io
  use scale_prc
  use scale_prof

  use scale_sparsemat, only: &
    SparseMat, sparsemat_matmul
  use scale_element_base, only: &
    ElementBase2D, ElementBase3D
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_localmesh_2d, only: LocalMesh2D  
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base2d, only: MeshBase2D
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmeshfield_base, only: LocalMeshField3D
  use scale_meshfield_base, only: MeshField3D

  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  public :: atm_dyn_dgm_trcadvect3d_heve_Init
  public :: atm_dyn_dgm_trcadvect3d_heve_Final
  public :: atm_dyn_dgm_trcadvect3d_heve_prep_massflux
  public :: atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef  
  public :: atm_dyn_dgm_trcadvect3d_heve_cal_tend
  public :: atm_dyn_dgm_trcadvect3d_TMAR
  public :: atm_dyn_dgm_trcadvect3d_save_massflux
  public :: atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  
  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  private :: atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_dyn
  private :: atm_dyn_dgm_trcadvect3d_heve_get_momflx_generalhvc
  private :: atm_dyn_dgm_trcadvect3d_heve_get_numflux_generalhvc
  private :: atm_dyn_dgm_trcadvect3d_heve_get_delflux_generalhvc

contains

  !> Initialize the tracer advection module
!OCL SERIAL
  subroutine atm_dyn_dgm_trcadvect3d_heve_Init( mesh, FaceIntMat )
    use scale_polynomial, only: Polynomial_GenGaussLobattoPtIntWeight
    implicit none
    class(MeshBase3D), intent(in), target :: mesh
    type(SparseMat), intent(inout) :: FaceIntMat

    class(LocalMesh3D), pointer :: lcmesh
    class(ElementBase3D), pointer :: elem
    real(RP), allocatable :: FaceIntWeight(:,:)
    !-------------------------------------------------------------

    lcmesh => mesh%lcmesh_list(1)
    elem => lcmesh%refElem3D
    
    allocate( FaceIntWeight(elem%Nfaces,elem%NfpTot) )
    call elem%Generate_FaceIntweight( FaceIntWeight ) ! (out)

    call FaceIntMat%Init( FaceIntWeight, storage_format='ELL' )
    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_Init
  
!OCL SERIAL  
  subroutine atm_dyn_dgm_trcadvect3d_heve_Final()
    implicit none
    !--------------------------------------------
    return    
  end subroutine atm_dyn_dgm_trcadvect3d_heve_Final


!OCL SERIAL
!> Calculate the tendency of a tracer
!!
!! The numerical flux at the element boundaries (numflux, MomFlxM, and the direction of the net flux
!! through each face) has been calculated by atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef for the same QTRC_,
!! and the contravariant mass flux (CFLX_x, CFLX_y, CFLX_z) by atm_dyn_dgm_trcadvect3d_heve_prep_massflux.
  subroutine atm_dyn_dgm_trcadvect3d_heve_cal_tend( &
    QTRC_dt,                                        & ! (out)
    QTRC_, CFLX_x, CFLX_y, CFLX_z,                  & ! (in)
    numflux, momflx_M, upw_sign, fct_coef,          & ! (in)
    RHOQ_tp,                                        & ! (in)
    element3D_operation,                            & ! (in) 
    lmesh, elem, lmesh2D, elem2D                    ) ! (in)

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    
    real(RP), intent(out) :: QTRC_dt(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: QTRC_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: CFLX_x(elem%Np,lmesh%NeA) !< Contravariant mass flux multiplied by Gsqrt (x)
    real(RP), intent(in) :: CFLX_y(elem%Np,lmesh%NeA) !< Contravariant mass flux multiplied by Gsqrt (y)
    real(RP), intent(in) :: CFLX_z(elem%Np,lmesh%NeA) !< Contravariant mass flux multiplied by Gsqrt (z)
    real(RP), intent(in) :: numflux(elem%NfpTot,lmesh%Ne)  !< Numerical flux (without the FCT coefficients)
    real(RP), intent(in) :: momflx_M(elem%NfpTot,lmesh%Ne) !< Normal mass flux at the face points (interior side): MomFlxM
    real(RP), intent(in) :: upw_sign(elem%NfpTot,lmesh%Ne) !< Sign of the net flux through the face of each face point
    real(RP), intent(in) :: fct_coef(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: RHOQ_tp(elem%Np,lmesh%NeA)
    class(ElementOperationBase3D), intent(in) :: element3D_operation

    real(RP) :: Flux(elem%Np,3), DFlux(elem%Np,4)
    real(RP) :: del_flux(elem%NfpTot,lmesh%Ne)

    integer :: ke
    integer :: p
    !---------------------------------------------------------------------------
    
    call PROF_rapstart('cal_trcadv_tend_bndflux', 3)
    call atm_dyn_dgm_trcadvect3d_heve_get_delflux_generalhvc( &
      del_flux,                                                & ! (out)
      QTRC_, numflux, momflx_M, upw_sign, fct_coef,            & ! (in)
      lmesh%Fscale(:,:), lmesh%vmapM, lmesh%vmapP,             & ! (in)
      lmesh, elem                                              ) ! (in)
    call PROF_rapend('cal_trcadv_tend_bndflux', 3)

    call PROF_rapstart('cal_trcadv_tend_interior', 3)
    !$omp parallel do private( ke, p, Flux, DFlux )
    do ke=lmesh%NeS, lmesh%NeE
      do p=1, elem%Np
        Flux(p,1) = CFLX_x(p,ke) * QTRC_(p,ke)
        Flux(p,2) = CFLX_y(p,ke) * QTRC_(p,ke)
        Flux(p,3) = CFLX_z(p,ke) * QTRC_(p,ke)
      end do
      call element3D_operation%Div( &
        Flux, del_flux(:,ke), & ! (in)
        DFlux                 ) ! (out)

      QTRC_dt(:,ke) = - ( &
            lmesh%Escale(:,ke,1,1) * DFlux(:,1) &
          + lmesh%Escale(:,ke,2,2) * DFlux(:,2) &
          + lmesh%Escale(:,ke,3,3) * DFlux(:,3) &
          + DFlux(:,4) ) / lmesh%Gsqrt(:,ke)    &
          + RHOQ_tp(:,ke)
    end do
    call PROF_rapend('cal_trcadv_tend_interior', 3)

    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_cal_tend

!OCL SERIAL
!> Calculate the quantities determined only by the (time-averaged) mass flux, which are common to all the tracers
!! and all the RK stages of the tracer advection
!!
!! - momflx_M, momflx_P: normal mass flux at the face points (interior and exterior sides)
!! - JFscale: J(iM) * Fscale, used for the integration over the faces
!! - CFLX_x, CFLX_y, CFLX_z: contravariant mass flux multiplied by Gsqrt at the nodes
!! The halo data and the boundary values of the mass flux must have been set.
  subroutine atm_dyn_dgm_trcadvect3d_heve_prep_massflux( &
    momflx_M, momflx_P, JFscale, CFLX_x, CFLX_y, CFLX_z, & ! (out)
    MOMX_, MOMY_, MOMZ_,                                 & ! (in)
    lmesh, elem, lmesh2D, elem2D                         ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    real(RP), intent(out) :: momflx_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) :: momflx_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) :: JFscale(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) :: CFLX_x(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: CFLX_y(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: CFLX_z(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMX_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: MOMY_(elem%Np,lmesh%NeA)    
    real(RP), intent(in) :: MOMZ_(elem%Np,lmesh%NeA)

    integer :: ke, ke2d, p
    real(RP) :: Gsqrt_
    real(RP) :: RGsqrt(elem%Np), RGsqrtV(elem%Np)
    !---------------------------------------------------------------------------

    call atm_dyn_dgm_trcadvect3d_heve_get_momflx_generalhvc( &
      momflx_M, momflx_P, JFscale,                                             & ! (out)
      MOMX_, MOMY_, MOMZ_,                                                     & ! (in)
      lmesh%Gsqrt, lmesh%GsqrtH, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),           & ! (in)    
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),  & ! (in)
      lmesh%J(:,:), lmesh%Fscale(:,:), lmesh%vmapM, lmesh%vmapP,               & ! (in)
      elem%IndexH2Dto3D_bnd,                                                   & ! (in)
      lmesh, elem, lmesh2D, elem2D                                             ) ! (in)

    !$omp parallel do private( ke, ke2D, p, Gsqrt_, RGsqrt, RGsqrtV )
    do ke=lmesh%NeS, lmesh%NeE
      ke2d = lmesh%EMap3Dto2D(ke)
      
      do p=1, elem%Np
        RGsqrt(p) = 1.0_RP / lmesh%Gsqrt(p,ke)
        RGsqrtV(p) = lmesh%GsqrtH(elem%IndexH2Dto3D(p),ke2d) * RGsqrt(p)
      end do

      do p=1, elem%Np
        Gsqrt_ = lmesh%Gsqrt(p,ke)
        CFLX_x(p,ke) = Gsqrt_ * MOMX_(p,ke)
        CFLX_y(p,ke) = Gsqrt_ * MOMY_(p,ke)
        CFLX_z(p,ke) = Gsqrt_ * ( &
            MOMZ_(p,ke) * RGsqrtV(p)        &
          + lmesh%GI3(p,ke,1) * MOMX_(p,ke) &
          + lmesh%GI3(p,ke,2) * MOMY_(p,ke) )
      end do
    end do

    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_prep_massflux

!OCL SERIAL
!> Calculate the coefficients of the FCT limiter
!!
!! The numerical flux at the element boundaries is also calculated and stored for atm_dyn_dgm_trcadvect3d_heve_cal_tend.
!! momflx_M, momflx_P and JFscale have been calculated by atm_dyn_dgm_trcadvect3d_heve_prep_massflux.
  subroutine atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef( &
    fct_coef, numflux, upw_sign,                                  & ! (out)
    QTRC_, momflx_M, momflx_P, JFscale,                           & ! (in)
    RHOQ_tp_, AlphDens_M, AlphDens_P,                             & ! (in)
    DENS_hyd, DDENS_, DDENS0_, rk_c_ssm1, dt,                     & ! (in)
    FaceIntMat, lmesh, elem, lmesh2D, elem2D,                     & ! (in)
    disable_limiter                                               ) ! (in)

    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D    
    real(RP), intent(out) :: fct_coef(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: numflux(elem%NfpTot,lmesh%Ne)  !< Numerical flux (without the FCT coefficients)
    real(RP), intent(out) :: upw_sign(elem%NfpTot,lmesh%Ne) !< Sign of the net flux through the face of each face point
    real(RP), intent(in) :: QTRC_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: momflx_M(elem%NfpTot,lmesh%Ne) !< Normal mass flux at the face points (interior side)
    real(RP), intent(in) :: momflx_P(elem%NfpTot,lmesh%Ne) !< Normal mass flux at the face points (exterior side)
    real(RP), intent(in) :: JFscale(elem%NfpTot,lmesh%Ne)  !< J(iM) * Fscale
    real(RP), intent(in) :: RHOQ_tp_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: alphDENS_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: alphDENS_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: DENS_hyd(elem%Np,lmesh%NeA)     
    real(RP), intent(in) :: DDENS_ (elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DDENS0_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: rk_c_ssm1
    real(RP), intent(in) :: dt
    type(SparseMat), intent(in) :: FaceIntMat
    logical, intent(in), optional :: disable_limiter

    real(RP) :: netOutwardFlux(lmesh%Ne)
    
    integer :: ke
    real(RP) :: Q
    real(RP) :: dens_ssm1(elem%Np)
    !---------------------------------------------------------------------------

    call PROF_rapstart('cal_trcadv_fct_coef_bndflux', 3)
    call atm_dyn_dgm_trcadvect3d_heve_get_numflux_generalhvc( &
      netOutwardFlux, numflux, upw_sign,                           & ! (out)
      QTRC_, momflx_M, momflx_P, AlphDens_M, AlphDens_P, JFscale,  & ! (in)
      lmesh%vmapM, lmesh%vmapP, FaceIntMat,                        & ! (in)
      lmesh, elem                                                  ) ! (in)
    call PROF_rapend('cal_trcadv_fct_coef_bndflux', 3)

    if ( present(disable_limiter) ) then
      if ( disable_limiter ) then
        !$omp parallel do
        do ke=lmesh%NeS, lmesh%NeE
          fct_coef(:,ke) = 1.0_RP
        end do
        return
      end if 
    end if

    call PROF_rapstart('cal_trcadv_fct_coef', 3)

    !$omp parallel do private( ke, Q, dens_ssm1 )  
    do ke=lmesh%NeS, lmesh%NeE

      dens_ssm1(:) = DENS_hyd(:,ke) &
                    + ( 1.0_RP - rk_c_ssm1 ) * DDENS0_(:,ke) + rk_c_ssm1 * DDENS_(:,ke)
      Q = sum( lmesh%Gsqrt(:,ke) * lmesh%J(:,ke) * elem%IntWeight_lgl(:) * ( dens_ssm1(:) *  QTRC_(:,ke) / dt + RHOQ_tp_(:,ke) ) )      
      
      fct_coef(:,ke) = max( 0.0_RP, min( 1.0_RP, Q / ( netOutwardFlux(ke) + 1.0E-10_RP ) ) )
    end do

    call PROF_rapend('cal_trcadv_fct_coef', 3)

    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_calc_fct_coef


!OCL SERIAL
!> Second Step of limiter in which nonlinear truncation and mass aware rescaling (TMAR)
  subroutine atm_dyn_dgm_trcadvect3d_TMAR( QTRC_,  & ! (inout)
    DENS_hyd, DDENS_, lmesh, elem, lmesh2D, elem2D ) ! (in)
    
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    real(RP), intent(inout) :: QTRC_(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: DENS_hyd(elem%Np,lmesh%NeA)     
    real(RP), intent(in) :: DDENS_  (elem%Np,lmesh%NeA)

    integer :: ke
    real(RP) :: Q0, Q1
    real(RP) :: Q(elem%Np)
    real(RP) :: dens(elem%Np)
    !--------------------------------------------------------

    !$omp parallel do private( dens, Q, Q0, Q1 )
    do ke=lmesh%NeS, lmesh%NeE
      dens(:) = DENS_hyd(:,ke) + DDENS_(:,ke)
      Q(:) = max( 0.0_RP, QTRC_(:,ke) )

      Q0 = sum( lmesh%Gsqrt(:,ke) * lmesh%J(:,ke) * elem%IntWeight_lgl(:) * dens(:) * QTRC_(:,ke) )
      Q1 = sum( lmesh%Gsqrt(:,ke) * lmesh%J(:,ke) * elem%IntWeight_lgl(:) * dens(:) * Q(:)        )
      QTRC_(:,ke) = Q0 / ( Q1 + 1.0E-32_RP ) * Q(:)
    end do

    return
  end subroutine atm_dyn_dgm_trcadvect3d_TMAR

!> Add the contribution of an RK stage of the dynamical core to the averaged mass flux and the coefficients of the stabilization terms
!!
!! The coefficients are determined so that the numerical flux of a uniform tracer equals that of the density
!! (see atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_dyn).
!! alph_vi keeps the wave speed at the beginning of the time step between the RK stages, and is used only with HEVI.
!OCL SERIAL
  subroutine atm_dyn_dgm_trcadvect3d_save_massflux( &
    MFLX_x_tavg, MFLX_y_tavg, MFLX_z_tavg, alph_dens_M, alph_dens_P, &
    alph_vi,                                                         &
    DDENS, MOMX, MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd,              &
    Rtot, CVtot, CPtot,                                              &
    lmesh, elem, rkstage, tavg_weight_h, tavg_weight_v, is_hevi      ) 
   
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(inout) ::  MFLX_x_tavg(elem%Np,lmesh%NeA)
    real(RP), intent(inout) ::  MFLX_y_tavg(elem%Np,lmesh%NeA)
    real(RP), intent(inout) ::  MFLX_z_tavg(elem%Np,lmesh%NeA)
    real(RP), intent(inout) ::  alph_dens_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(inout) ::  alph_dens_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(inout) ::  alph_vi(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  DDENS(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  MOMX(elem%Np,lmesh%NeA)  
    real(RP), intent(in) ::  MOMY(elem%Np,lmesh%NeA)  
    real(RP), intent(in) ::  MOMZ(elem%Np,lmesh%NeA)  
    real(RP), intent(in) ::  DPRES(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  DENS_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  PRES_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  Rtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  CVtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) ::  CPtot(elem%Np,lmesh%NeA)
    integer, intent(in) :: rkstage
    real(RP), intent(in) :: tavg_weight_h
    real(RP), intent(in) :: tavg_weight_v
    logical, intent(in) :: is_hevi

    integer :: ke
    !--------------------------------------------------------------

    !$omp parallel do private(ke)
    do ke=lmesh%NeS, lmesh%NeE
      if (rkstage == 1) then
        MFLX_x_tavg(:,ke) = tavg_weight_h * MOMX(:,ke)
        MFLX_y_tavg(:,ke) = tavg_weight_h * MOMY(:,ke)
        MFLX_z_tavg(:,ke) = tavg_weight_v * MOMZ(:,ke)
        alph_dens_M(:,ke) = 0.0_RP
        alph_dens_P(:,ke) = 0.0_RP
      else
        MFLX_x_tavg(:,ke) = MFLX_x_tavg(:,ke) + tavg_weight_h * MOMX(:,ke)
        MFLX_y_tavg(:,ke) = MFLX_y_tavg(:,ke) + tavg_weight_h * MOMY(:,ke)
        MFLX_z_tavg(:,ke) = MFLX_z_tavg(:,ke) + tavg_weight_v * MOMZ(:,ke)
      end if  
    end do

    call atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_dyn( &
      alph_dens_M, alph_dens_P, alph_vi,                                       & ! (inout)
      DDENS, MOMX, MOMY, MOMZ, DPRES, DENS_hyd, PRES_hyd,                      & ! (in)
      Rtot, CVtot, CPtot,                                                      & ! (in)
      lmesh%Gsqrt, lmesh%GIJ(:,:,1,1), lmesh%GIJ(:,:,1,2), lmesh%GIJ(:,:,2,2), & ! (in)
      lmesh%GsqrtH, lmesh%gam, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),             & ! (in)
      lmesh%normal_fn(:,:,1), lmesh%normal_fn(:,:,2), lmesh%normal_fn(:,:,3),  & ! (in)
      lmesh%vmapM, lmesh%vmapP, elem%IndexH2Dto3D_bnd,                         & ! (in)
      lmesh, lmesh%lcmesh2D, lmesh%refElem3D, lmesh%lcmesh2D%refElem2D,        & ! (in)
      rkstage, tavg_weight_h, tavg_weight_v, is_hevi                           ) ! (in)
    
    return
  end subroutine atm_dyn_dgm_trcadvect3d_save_massflux

!OCL SERIAL
  subroutine atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest( alph_dens_M, alph_dens_P, &
    DDENS_, MOMX_, MOMY_, MOMZ_, DENS_hyd,                                                &
    Gsqrt, nx, ny, nz, vmapM, vmapP, lmesh, elem                                          )
 
    use scale_const, only: &
     GRAV => CONST_GRAV,  &
     Rdry => CONST_Rdry,  &
     CPdry => CONST_CPdry, &
     CVdry => CONST_CVdry, &
     PRES00 => CONST_PRE00
   
    implicit none
 
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    real(RP), intent(inout) ::  alph_dens_M(elem%NfpTot*lmesh%Ne)
    real(RP), intent(inout) ::  alph_dens_P(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) ::  DDENS_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  MOMX_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  MOMY_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  MOMZ_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: Gsqrt(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nx(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: ny(elem%NfpTot*lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot*lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot*lmesh%Ne)
    
    integer :: i, iP, iM
    real(RP) :: VelP, VelM, alpha, densM, densP
    !------------------------------------------------------------------------
 
 
    !$omp parallel do private( &
    !$omp iM, iP, VelP, VelM, alpha, densM, densP )
    do i=1, elem%NfpTot*lmesh%Ne
      iM = vmapM(i); iP = vmapP(i)
  
      densM = DDENS_(iM) + DENS_hyd(iM)
      densP = DDENS_(iP) + DENS_hyd(iP)
 
      VelM = ( MOMX_(iM) * nx(i) + MOMY_(iM) * ny(i) + MOMZ_(iM) * nz(i) ) / densM
      VelP = ( MOMX_(iP) * nx(i) + MOMY_(iP) * ny(i) + MOMZ_(iP) * nz(i) ) / densP
 
      alpha = max( abs(VelM), abs(VelP)  )
      alph_dens_M(i) = alpha * densM * Gsqrt(iM)
      alph_dens_P(i) = alpha * densP * Gsqrt(iP)
    end do
 
    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_advtest

!-- private ---

!OCL SERIAL
!> Add the contribution of an RK stage of the dynamical core to the coefficients of the stabilization terms
!!
!! The coefficients are written as alph_dens_{M,P} = beta -/+ hdif.
!! - beta = alpha * {Gsqrt*DENS} gives the diffusion of the tracers. With HEVI, alpha at the top and bottom faces
!!   does not include the sound speed, so that the time step of the tracer advection, which is explicit also
!!   in the vertical direction, is not limited by the vertical propagation of the sound waves.
!! - hdif = alpha_dens * [Gsqrt*DDENS] / 2 is the stabilization term in the numerical flux of the density.
!!   It is necessary for a uniform tracer to remain uniform, and must be the same as that in the dynamical core:
!!   the jump is that of DDENS (not of the total density), and with HEVI, alpha_dens at the top and bottom faces
!!   includes the sound speed and is evaluated at the beginning of the time step (alph_vi).
  subroutine atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_dyn( alph_dens_M, alph_dens_P, alph_vi, &
    DDENS_, MOMX_, MOMY_, MOMZ_, DPRES_, DENS_hyd, PRES_hyd,    &
    Rtot, CVtot, CPtot,                                         &
    Gsqrt, G11, G12, G22, GsqrtH, gam, G13, G23,                &
    nx, ny, nz, vmapM, vmapP, iM2Dto3D,                         &
    lmesh, lmesh2D, elem, elem2D,                               &
    rkstage, tavg_weight_h, tavg_weight_v, is_hevi )
 
    use scale_const, only: &
     GRAV => CONST_GRAV,  &
     Rdry => CONST_Rdry,  &
     CPdry => CONST_CPdry, &
     CVdry => CONST_CVdry, &
     PRES00 => CONST_PRE00
   
    implicit none
 
    class(LocalMesh3D), intent(in) :: lmesh
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase3D), intent(in) :: elem  
    class(ElementBase2D), intent(in) :: elem2D
    real(RP), intent(inout) ::  alph_dens_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(inout) ::  alph_dens_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(inout) ::  alph_vi(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  DDENS_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  MOMX_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  MOMY_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  MOMZ_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  DPRES_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  PRES_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  Rtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  CVtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  CPtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: Gsqrt(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G11(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  G12(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  G22(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  GsqrtH(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  gam(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G13(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G23(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nx(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: ny(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: iM2Dto3D(elem%NfpTot)    
    integer, intent(in) :: rkstage
    real(RP), intent(in) :: tavg_weight_h
    real(RP), intent(in) :: tavg_weight_v
    logical, intent(in) :: is_hevi
    
    integer :: ke, iP(elem%NfpTot), iM(elem%NfpTot)
    integer :: ke2D
    real(RP) :: VelP(elem%NfpTot), VelM(elem%NfpTot), alpha(elem%NfpTot)
    real(RP) :: densM(elem%NfpTot), densP(elem%NfpTot)
    real(RP) :: gamm, rgamm
    real(RP) :: tavg_weight(elem%NfpTot) 
    real(RP) :: alpha_dens(elem%NfpTot)
    real(RP) :: beta(elem%NfpTot), hdif(elem%NfpTot)

    real(RP) :: Gnn_M(elem%NfpTot), Gnn_P(elem%NfpTot)
    real(RP) :: GnnV_M(elem%NfpTot), GnnV_P(elem%NfpTot)
    real(RP) :: G11_(elem%NfpTot), G12_(elem%NfpTot), G22_(elem%NfpTot)
    real(RP) :: G13_M(elem%NfpTot), G13_P(elem%NfpTot)
    real(RP) :: G23_M(elem%NfpTot), G23_P(elem%NfpTot)
    real(RP) :: rgam2_M(elem%NfpTot), rgam2_P(elem%NfpTot)
    real(RP) :: RGsqrtV_M(elem%NfpTot), RGsqrtV_P(elem%NfpTot)
    !------------------------------------------------------------------------
 
    gamm = CpDry/CvDry
    rgamm = CvDry/CpDry
 
    !$omp parallel do private( &
    !$omp ke, iM, iP, ke2D, VelP, VelM, alpha, densM, densP, tavg_weight, &
    !$omp alpha_dens, beta, hdif, GnnV_M, GnnV_P,                             &
    !$omp Gnn_M, Gnn_P, G11_, G12_, G22_, G13_M, G13_P, G23_M, G23_P,         &
    !$omp rgam2_M, rgam2_P, RGsqrtV_M, RGsqrtV_P )
    do ke=lmesh%NeS, lmesh%NeE
      iM(:) = vmapM(:,ke); iP(:) = vmapP(:,ke)
      ke2D = lmesh%EMap3Dto2D(ke)
  
      densM(:) = DDENS_(iM) + DENS_hyd(iM)
      densP(:) = DDENS_(iP) + DENS_hyd(iP)

      G11_(:) = G11(iM2Dto3D(:),ke2D)
      G12_(:) = G12(iM2Dto3D(:),ke2D)
      G22_(:) = G22(iM2Dto3D(:),ke2D)
      G13_M(:) = G13(iM); G13_P(:) = G13(iP)
      G23_M(:) = G23(iM); G23_P(:) = G23(iP)

      rgam2_M(:) = 1.0_RP / gam(iM)**2
      rgam2_P(:) = 1.0_RP / gam(iP)**2
      RGsqrtV_M(:) = GsqrtH(iM2Dto3D(:),ke2D) / ( Gsqrt(iM) * rgam2_M(:) )
      RGsqrtV_P(:) = GsqrtH(iM2Dto3D(:),ke2D) / ( Gsqrt(iP) * rgam2_P(:) )

      Gnn_M(:) = rgam2_M(:) * ( G11_(:) * abs( nx(:,ke) ) + G22_(:) * abs( ny(:,ke) ) )
      Gnn_P(:) = rgam2_P(:) * ( G11_(:) * abs( nx(:,ke) ) + G22_(:) * abs( ny(:,ke) ) )
      GnnV_M(:) = RGsqrtV_M(:)**2                                                          &
                + rgam2_M(:) * ( G13_M(:) * ( G11_(:) * G13_M(:) + G12_(:) * G23_M(:) )    &
                               + G23_M(:) * ( G12_(:) * G13_M(:) + G22_(:) * G23_M(:) ) )
      GnnV_P(:) = RGsqrtV_P(:)**2                                                          &
                + rgam2_P(:) * ( G13_P(:) * ( G11_(:) * G13_P(:) + G12_(:) * G23_P(:) )    &
                               + G23_P(:) * ( G12_(:) * G13_P(:) + G22_(:) * G23_P(:) ) )
      if ( .not. is_hevi ) then
        Gnn_M(:) = Gnn_M(:) + GnnV_M(:) * abs( nz(:,ke) )
        Gnn_P(:) = Gnn_P(:) + GnnV_P(:) * abs( nz(:,ke) )
      end if

      VelM(:) = ( MOMX_(iM) * nx(:,ke) + MOMY_(iM) * ny(:,ke)                                                  &
                + ( MOMZ_(iM) * RGsqrtV_M(:) + G13_M(:) * MOMX_(iM) + G23_M(:) * MOMY_(iM) ) * nz(:,ke) ) / densM(:)
      VelP(:) = ( MOMX_(iP) * nx(:,ke) + MOMY_(iP) * ny(:,ke)                                                  &
                + ( MOMZ_(iP) * RGsqrtV_P(:) + G13_P(:) * MOMX_(iP) + G23_P(:) * MOMY_(iP) ) * nz(:,ke) ) / densP(:)
 
      alpha(:) = max( sqrt(  Gnn_M(:) * gamm * ( PRES_hyd(iM) + DPRES_(iM) ) / densM(:) ) + abs(VelM(:)), &
                      sqrt(  Gnn_P(:) * gamm * ( PRES_hyd(iP) + DPRES_(iP) ) / densP(:) ) + abs(VelP(:))  )
      tavg_weight = tavg_weight_h * ( abs(nx(:,ke)) + abs(ny(:,ke)) ) + tavg_weight_v * abs(nz(:,ke))

      alpha_dens(:) = alpha(:)
      if ( is_hevi ) then
        if ( rkstage == 1 ) then
          alph_vi(:,ke) = max( sqrt( GnnV_M(:) * gamm * ( PRES_hyd(iM) + DPRES_(iM) ) / densM(:) ) + abs(VelM(:)), &
                               sqrt( GnnV_P(:) * gamm * ( PRES_hyd(iP) + DPRES_(iP) ) / densP(:) ) + abs(VelP(:))  )
        end if
        where ( abs(nz(:,ke)) > 0.5_RP ) alpha_dens(:) = alph_vi(:,ke)
      end if

      beta(:) = 0.5_RP * alpha(:) * ( Gsqrt(iP) * densP(:) + Gsqrt(iM) * densM(:) )
      hdif(:) = 0.5_RP * alpha_dens(:) * ( Gsqrt(iP) * DDENS_(iP) - Gsqrt(iM) * DDENS_(iM) )

      alph_dens_M(:,ke) = alph_dens_M(:,ke) + tavg_weight(:) * ( beta(:) - hdif(:) )
      alph_dens_P(:,ke) = alph_dens_P(:,ke) + tavg_weight(:) * ( beta(:) + hdif(:) )
    end do
 
    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_cal_alphdens_dyn

!OCL SERIAL
!> Calculate the difference between the numerical flux (with the FCT coefficients) and the flux
!! at the element boundaries from the quantities given by atm_dyn_dgm_trcadvect3d_heve_get_numflux_generalhvc
  subroutine atm_dyn_dgm_trcadvect3d_heve_get_delflux_generalhvc( &
    del_flux,                                     & ! (out)
    QTRC_, numflux, momflx_M, upw_sign, fct_coef, & ! (in)
    Fscale, vmapM, vmapP,                         & ! (in)
    lmesh, elem                                   ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    real(RP), intent(out) ::  del_flux(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: QTRC_(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: numflux(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: momflx_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: upw_sign(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: fct_coef(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: Fscale(elem%NfpTot,lmesh%Ne)      
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    
    integer :: ke, fp, iM
    real(RP) :: R_M, R_P
    !------------------------------------------------------------------------

    !$omp parallel do private( ke, fp, iM, R_M, R_P )
    do ke=lmesh%NeS, lmesh%NeE
      do fp=1, elem%NfpTot
        iM = vmapM(fp,ke)
        R_M = fct_coef(iM)
        R_P = fct_coef(vmapP(fp,ke))
        del_flux(fp,ke) = Fscale(fp,ke) * &
                      (   numflux(fp,ke) * 0.5_RP * ( R_P + R_M - ( R_P - R_M ) * upw_sign(fp,ke) ) &
                        - QTRC_(iM) * momflx_M(fp,ke) )
      end do
    end do

    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_get_delflux_generalhvc


!OCL SERIAL
!> Calculate the numerical flux at the element boundaries and the net outward flux of each element
!!
!! numflux and the sign of the net flux through the face of each face point (upw_sign)
!! are stored for atm_dyn_dgm_trcadvect3d_heve_get_delflux_generalhvc.
  subroutine atm_dyn_dgm_trcadvect3d_heve_get_numflux_generalhvc( &
    net_outward_flux, numflux_, upw_sign,                           & ! (out)
    QTRC_, momflx_M, momflx_P, AlphDens_M, AlphDens_P, JFscale,     & ! (in)
    vmapM, vmapP, FaceIntMat,                                       & ! (in)
    lmesh, elem                                                     ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    real(RP), intent(out) ::  net_outward_flux(lmesh%Ne)
    real(RP), intent(out) ::  numflux_(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) ::  upw_sign(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  QTRC_(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  momflx_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  momflx_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  AlphDens_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  AlphDens_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  JFscale(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    type(SparseMat), intent(in) :: FaceIntMat
    
    integer :: ke
    real(RP) :: QTRC_P(elem%NfpTot), QTRC_M(elem%NfpTot)
    real(RP) :: numflux(elem%NfpTot)
    real(RP) :: outward_flux_tmp(elem%Nfaces)
    integer :: f, p, fp
    !------------------------------------------------------------------------

    !$omp parallel do private( ke, f, p, fp, numflux, outward_flux_tmp, QTRC_M, QTRC_P )
    do ke=lmesh%NeS, lmesh%NeE
      QTRC_M(:) = QTRC_(vmapM(:,ke))
      QTRC_P(:) = QTRC_(vmapP(:,ke))

      numflux(:) = 0.5_RP * ( ( QTRC_P(:) * momflx_P(:,ke) + QTRC_M(:) * momflx_M(:,ke) )  &
                            - AlphDENS_P(:,ke) * QTRC_P(:) + AlphDENS_M(:,ke) * QTRC_M(:)  )        

      call sparsemat_matmul( FaceIntMat, JFscale(:,ke) * numflux(:), outward_flux_tmp )
      net_outward_flux(ke) = sum( max( 0.0_RP, outward_flux_tmp(:) ) )

      numflux_(:,ke) = numflux(:)
      do f=1, elem%Nfaces_h
        do p=1, elem%Nfp_h
          fp = p + (f-1)*elem%Nfp_h
          upw_sign(fp,ke) = sign( 1.0_RP, outward_flux_tmp(f) )
        end do
      end do
      do f=1, elem%Nfaces_v
        do p=1, elem%Nfp_v
          fp = p + (f-1)*elem%Nfp_v + elem%Nfaces_h * elem%Nfp_h
          upw_sign(fp,ke) = sign( 1.0_RP, outward_flux_tmp(elem%Nfaces_h+f) )
        end do
      end do
    end do

    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_get_numflux_generalhvc

!OCL SERIAL
!> Calculate the normal mass flux at the face points (interior and exterior sides) and J(iM) * Fscale
  subroutine atm_dyn_dgm_trcadvect3d_heve_get_momflx_generalhvc( &
    momflx_M, momflx_P, JFscale,                                         & ! (out)
    MOMX_, MOMY_, MOMZ_,                                                 & ! (in)
    Gsqrt, GsqrtH, G13, G23, nx, ny, nz, J, Fscale,                      & ! (in)
    vmapM, vmapP, iM2Dto3D,                                              & ! (in)
    lmesh, elem, lmesh2D, elem2D                                         ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    real(RP), intent(out) ::  momflx_M(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) ::  momflx_P(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out) ::  JFscale(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  MOMX_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  MOMY_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  MOMZ_(elem%Np*lmesh%NeA)  
    real(RP), intent(in) ::  Gsqrt(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GsqrtH(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  G13(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G23(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nx(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: ny(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: J(elem%Np*lmesh%Ne)    
    real(RP), intent(in) :: Fscale(elem%NfpTot,lmesh%Ne)    
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: iM2Dto3D(elem%NfpTot)
    
    integer :: ke, iP(elem%NfpTot), iM(elem%NfpTot)
    integer :: ke2D
    real(RP) :: GsqrtMOMX_P(elem%NfpTot), GsqrtMOMX_M(elem%NfpTot)
    real(RP) :: GsqrtMOMY_P(elem%NfpTot), GsqrtMOMY_M(elem%NfpTot)
    real(RP) :: GsqrtMOMZ_P(elem%NfpTot), GsqrtMOMZ_M(elem%NfpTot)
    real(RP) :: Gsqrt_P(elem%NfpTot), Gsqrt_M(elem%NfpTot)
    real(RP) :: GsqrtV_P(elem%NfpTot), GsqrtV_M(elem%NfpTot)
    real(RP) :: G13_M(elem%NfpTot), G13_P(elem%NfpTot)
    real(RP) :: G23_M(elem%NfpTot), G23_P(elem%NfpTot)
    !------------------------------------------------------------------------

    !$omp parallel do private( &
    !$omp ke, iM, iP, ke2D,                                                                 &
    !$omp GsqrtMOMX_M, GsqrtMOMX_P, GsqrtMOMY_M, GsqrtMOMY_P, GsqrtMOMZ_M, GsqrtMOMZ_P,     &
    !$omp Gsqrt_P, Gsqrt_M, GsqrtV_P, GsqrtV_M, G13_P, G13_M, G23_P, G23_M                  )
    do ke=lmesh%NeS, lmesh%NeE
      iM(:) = vmapM(:,ke); iP(:) = vmapP(:,ke)
      ke2D = lmesh%EMap3Dto2D(ke)

      Gsqrt_M(:) = Gsqrt(iM)
      Gsqrt_P(:) = Gsqrt(iP)
      GsqrtV_M(:) = Gsqrt_M(:) / GsqrtH(iM2Dto3D(:),ke2D)
      GsqrtV_P(:) = Gsqrt_P(:) / GsqrtH(iM2Dto3D(:),ke2D)

      G13_M(:) = G13(iM)
      G13_P(:) = G13(iP)
      G23_M(:) = G23(iM)
      G23_P(:) = G23(iP)

      GsqrtMOMX_M (:) = Gsqrt_M(:) * MOMX_ (iM)
      GsqrtMOMX_P (:) = Gsqrt_P(:) * MOMX_ (iP)
      GsqrtMOMY_M (:) = Gsqrt_M(:) * MOMY_ (iM)
      GsqrtMOMY_P (:) = Gsqrt_P(:) * MOMY_ (iP)
      GsqrtMOMZ_M (:) = Gsqrt_M(:) * MOMZ_ (iM)
      GsqrtMOMZ_P (:) = Gsqrt_P(:) * MOMZ_ (iP)

      momflx_M(:,ke) = ( GsqrtMOMX_M(:) * nx(:,ke) + GsqrtMOMY_M(:) * ny(:,ke)                  &
                     + ( ( GsqrtMOMZ_M(:) / GsqrtV_M(:)                                         &
                         + G13_M(:) * GsqrtMOMX_M(:) + G23_M(:) * GsqrtMOMY_M(:) ) * nz(:,ke) ) &
                     ) 
      momflx_P(:,ke) = ( GsqrtMOMX_P(:) * nx(:,ke) + GsqrtMOMY_P(:) * ny(:,ke)                  &
                     + ( ( GsqrtMOMZ_P(:) / GsqrtV_P(:)                                         &
                         + G13_P(:) * GsqrtMOMX_P(:) + G23_P(:) * GsqrtMOMY_P(:) ) * nz(:,ke) ) &
                     ) 

      JFscale(:,ke) = J(iM) * Fscale(:,ke)
    end do

    return
  end subroutine atm_dyn_dgm_trcadvect3d_heve_get_momflx_generalhvc

end module scale_atm_dyn_dgm_trcadvect3d_heve
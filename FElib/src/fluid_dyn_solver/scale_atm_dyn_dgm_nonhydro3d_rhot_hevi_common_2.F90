!-------------------------------------------------------------------------------
!> module FElib / Fluid dyn solver / Atmosphere / Nonhydrostatic model / HEVI / Common
!!
!! @par Description
!!      HEVI DGM scheme for Atmospheric dynamical process
!!      As the thermodynamics equation, a density * potential temperature equation is used.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
#include "scaleFElib.h"
module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_2
  !-----------------------------------------------------------------------------
  !
  !++ Used modules
  !
  use scale_precision
  use scale_io
  use scale_prc
  use scale_prof
  use scale_const, only: &
    GRAV => CONST_GRAV,  &
    Rdry => CONST_Rdry,  &
    CPdry => CONST_CPdry, &
    CVdry => CONST_CVdry, &
    PRES00 => CONST_PRE00

  use scale_sparsemat  
  use scale_element_base, only: &
    ElementBase2D, ElementBase3D
  use scale_element_modalfilter, only: ModalFilter
  use scale_element_hexahedral, only: HexahedralElement
  use scale_localmesh_2d, only: LocalMesh2D  
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_base3d, only: MeshBase3D
  use scale_localmeshfield_base, only: LocalMeshField3D
  use scale_meshfield_base, only: MeshField3D

  use scale_element_operation_base, only: ElementOperationBase3D

  use scale_atm_dyn_dgm_nonhydro3d_common, only: &
    DENS_VID => PRGVAR_DDENS_ID, RHOT_VID => PRGVAR_DRHOT_ID, &
    MOMX_VID => PRGVAR_MOMX_ID, MOMY_VID => PRGVAR_MOMY_ID,   &
    MOMZ_VID => PRGVAR_MOMZ_ID,                               &
    PRGVAR_NUM
  
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedures
  !
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final
  
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd

  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd_uv

  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_release_lu
  public :: atm_dyn_dgm_nonhydro3d_rhot_hevi_common_lu_reusable

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  logical, public :: VI_use_lapack_flag = .true.

  !> Reuse the LU factors of the vertical implicit system within a time step.
  !! The matrix depends only on the linearization point q^n (fixed within a step) and on
  !! the implicit factor (the diagonal coefficient of the implicit RK part times dt). The
  !! factors computed at the first implicit solve of a step are kept, and the later solves
  !! of the step with the same implicit factor only do the substitutions.
  !! The factors are allocated in the first implicit solve of each step and deallocated
  !! at the end of the step (atm_dyn_dgm_nonhydro3d_rhot_hevi_common_release_lu).
  !! Note: with terrain (GI3 /= 0), the matrix also depends on the horizontal momentum
  !! updated by the uv solve of each stage, so that the reuse approximates the matrix.
  !! The LU factors of the uv system are also reused in the same manner; the uv matrix
  !! depends only on q^n, GsqrtV, the implicit factor and dt, so that its reuse is exact.
  !! The penalty coefficient alpha of the vertical numerical flux, which depends only on q^n,
  !! is also computed only once per step (atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv).
  !! Used only with the fused solver (atm_dyn_dgm_hevi_common_linalgebra_use_block_var3)
  !! and the specialized uv kernel (atm_dyn_dgm_hevi_common_linalgebra_use_block_uv).
  !! Set by the namelist PARAM_ATMOS_DYN_HEVI_VI_SOLVER.
  logical, public :: VI_reuse_lu_flag = .false.
  
  !-----------------------------------------------------------------------------
  !
  !++ Private procedures & variables
  !
  !-------------------

  !> Stored LU factors of the var3 system for one local mesh
  type :: vi_lu_store
    logical :: valid = .false.
    real(RP) :: impl_fac = 0.0_RP
    real(RP), allocatable :: A(:,:,:,:,:,:)   ! LU factors of the diagonal blocks (im,3Nv,3Nv,jm,Ne2D,NeZ)
    integer,  allocatable :: ipiv(:,:,:,:,:)  ! pivot rows                         (im,3Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: L(:,:,:,:,:,:)   ! lower blocks                       (im,3Nv,3,jm,Ne2D,NeZ)
    real(RP), allocatable :: G(:,:,:,:,:,:)   ! D'^-1 U                            (im,3Nv,3,jm,Ne2D,NeZ)
    ! uv system
    logical :: uv_valid = .false.
    real(RP) :: uv_impl_fac = 0.0_RP
    real(RP) :: uv_dt = 0.0_RP
    real(RP), allocatable :: A_uv(:,:,:,:,:,:)   ! LU factors of the diagonal blocks (im,Nv,Nv,jm,Ne2D,NeZ)
    integer,  allocatable :: ipiv_uv(:,:,:,:,:)  ! pivot rows                         (im,Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: L_uv(:,:,:,:)       ! lower blocks                       (im*Nv,jm,Ne2D,NeZ)
    real(RP), allocatable :: G_uv(:,:,:,:)       ! D'^-1 U                            (im*Nv,jm,Ne2D,NeZ)
    ! the penalty coefficient alpha of the vertical numerical flux (depends only on q^n)
    logical :: alph_valid = .false.
    real(RP), allocatable :: alph(:,:)           ! (NfpTot,Ne)
  end type vi_lu_store
  type(vi_lu_store), allocatable, target :: vi_lu_store_list(:) ! indexed by lcdomID

  private :: vi_cal_del_flux_dyn
  private :: vi_cal_del_flux_dyn_uv

contains
  !------------------------------------------------
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init
    implicit none
    namelist / PARAM_ATMOS_DYN_HEVI_VI_SOLVER / &
      VI_reuse_lu_flag

    integer :: ierr
    !---------------------------------------------------------

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_DYN_HEVI_VI_SOLVER,iostat=ierr)
    if( ierr < 0 ) then !--- missing
      LOG_INFO("ATMOS_DYN_nonhydro3d_rhot_hevi_common_2_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
      LOG_ERROR("ATMOS_DYN_nonhydro3d_rhot_hevi_common_2_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_DYN_HEVI_VI_SOLVER. Check!'
      call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_DYN_HEVI_VI_SOLVER)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Init

  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final
    implicit none
    !---------------------------------------------------------
    call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_release_lu()
    if ( allocated(vi_lu_store_list) ) deallocate( vi_lu_store_list )
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_Final

  !> Release the LU factors stored for the reuse within a time step
  !! (see VI_reuse_lu_flag). Called at the end of each time step of the dynamics.
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_release_lu()
    implicit none
    integer :: n
    !---------------------------------------------------------
    if ( .not. allocated(vi_lu_store_list) ) return
    do n=1, size(vi_lu_store_list)
      vi_lu_store_list(n)%valid = .false.
      if ( allocated(vi_lu_store_list(n)%A)    ) deallocate( vi_lu_store_list(n)%A )
      if ( allocated(vi_lu_store_list(n)%ipiv) ) deallocate( vi_lu_store_list(n)%ipiv )
      if ( allocated(vi_lu_store_list(n)%L)    ) deallocate( vi_lu_store_list(n)%L )
      if ( allocated(vi_lu_store_list(n)%G)    ) deallocate( vi_lu_store_list(n)%G )
      vi_lu_store_list(n)%uv_valid = .false.
      if ( allocated(vi_lu_store_list(n)%A_uv)    ) deallocate( vi_lu_store_list(n)%A_uv )
      if ( allocated(vi_lu_store_list(n)%ipiv_uv) ) deallocate( vi_lu_store_list(n)%ipiv_uv )
      if ( allocated(vi_lu_store_list(n)%L_uv)    ) deallocate( vi_lu_store_list(n)%L_uv )
      if ( allocated(vi_lu_store_list(n)%G_uv)    ) deallocate( vi_lu_store_list(n)%G_uv )
      vi_lu_store_list(n)%alph_valid = .false.
      if ( allocated(vi_lu_store_list(n)%alph)    ) deallocate( vi_lu_store_list(n)%alph )
    end do
    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_release_lu

  !> Whether the next call of atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve with impl_fac
  !! will only do the substitutions with the LU factors stored in this step (see
  !! VI_reuse_lu_flag). If so, the inputs of the matrix construction (DENS, W, WT, POT,
  !! DPDRHOT) are not used and atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax can skip them.
  function atm_dyn_dgm_nonhydro3d_rhot_hevi_common_lu_reusable( lmesh, elem, im, impl_fac ) result(flag)
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_use_block_var3 => atm_dyn_dgm_hevi_common_linalgebra_use_block_var3
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    real(RP), intent(in) :: impl_fac
    logical :: flag
    !---------------------------------------------------------
    flag = .false.
    if ( .not. VI_reuse_lu_flag ) return
    if ( .not. linkernel_use_block_var3( elem%Nnode_v, im ) ) return
    if ( .not. allocated(vi_lu_store_list) ) return
    if ( size(vi_lu_store_list) < lmesh%lcdomID ) return
    flag = vi_lu_store_list(lmesh%lcdomID)%valid &
     .and. vi_lu_store_list(lmesh%lcdomID)%impl_fac == impl_fac
    return
  end function atm_dyn_dgm_nonhydro3d_rhot_hevi_common_lu_reusable

!OCL SERIAL  
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax( &
    DENS_t, MOMZ_t, RHOT_t,                                  & ! (out)
    alph,                                                    & ! (in)
    PROG_VARS, PROG_VARS0,                                   & ! (in)
    DDENS00, MOMX00, MOMY00, MOMZ00, DRHOT00,                & ! (in)
    DENS_hyd, PRES_hyd, THERM_hyd,                           & ! (in)
    Rtot, CPtot, CVtot, GsqrtV,                              & ! (in)
    impl_fac, dt,                                            & ! (in)
    lmesh, elem,                                             & ! (in)
    vmapM, vmapP,                                            & ! (in)
    element3D_operation,                                     & ! (in)
    im, jm,                                                  & ! (in)
    b,                                                       & ! (out)
    DENS, W, WT, POT, DPDRHOT                                ) ! (out)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im, jm
    real(RP), intent(out) :: DENS_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMZ_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: RHOT_t(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%NeX*lmesh%NeY,lmesh%NeZ)
    real(RP), intent(in)  :: PROG_VARS  (elem%Np,lmesh%NeX*lmesh%NeY*lmesh%NeZ,PRGVAR_NUM)
    real(RP), intent(in)  :: PROG_VARS0 (elem%Np,lmesh%NeX*lmesh%NeY*lmesh%NeZ,PRGVAR_NUM)
    real(RP), intent(in)  :: DDENS00(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMX00 (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMY00 (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMZ00 (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DRHOT00(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DENS_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: PRES_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: THERM_hyd(elem%Np,lmesh%NeA)  ! hydrostatic part of RHOT
    real(RP), intent(in)  :: Rtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CPtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CVtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)    
    class(ElementOperationBase3D), intent(in) :: element3D_operation
    real(RP), intent(out), optional :: b(im,3,elem%Nnode_v,jm,lmesh%Ne)
    real(RP), intent(out), optional :: DENS(im,elem%Nnode_v,jm,lmesh%Ne)
    real(RP), intent(out), optional :: W(im,elem%Nnode_v,jm,lmesh%Ne)
    real(RP), intent(out), optional :: WT(im,elem%Nnode_v,jm,lmesh%Ne)
    real(RP), intent(out), optional :: POT(im,elem%Nnode_v,jm,lmesh%Ne)
    real(RP), intent(out), optional :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne)

    real(RP) :: Flux(elem%Np,3), DFlux(elem%Np,2,3)
    real(RP) :: del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    real(RP) :: DPRES(elem%Np), RHOT(elem%Np)

    real(RP) :: rdens_, u_, v_, w_, pt_
    real(RP) :: RGsqrtV(elem%Np), RGsqrt(elem%Np)
    real(RP) :: Gsqrt_, GsqrtDPRES_, E33

    integer :: ke_xy, ke_z
    integer :: ke, ke2d
    real(RP) :: rdt
    real(RP) :: drho(elem%Np)
    
    real(RP) :: gamm, rgamm    
    real(RP) :: rP0
    real(RP) :: RovP0, P0ovR

    integer :: i, j, p, pp, pv

    real(RP) :: CPtot_ov_CVtot

    logical :: flag_cal_b
    logical :: flag_cal_mat
    !--------------------------------------------------------

    gamm  = CPDry / CvDry
    rgamm = CvDry / CpDry
    rP0   = 1.0_RP / PRES00
    RovP0 = Rdry * rP0
    P0ovR = PRES00 / Rdry

    rdt = 1.0_RP / dt

    if ( present(b) ) then
      flag_cal_b = .true.
    else
      flag_cal_b = .false.
    end if
    ! The inputs of the matrix construction are computed only if they are requested
    ! (they are not needed when the stored LU factors are reused; see VI_reuse_lu_flag)
    flag_cal_mat = present(DENS) .and. present(W) .and. present(WT) &
             .and. present(POT) .and. present(DPDRHOT)

    call vi_cal_del_flux_dyn( del_flux, & ! (out)
      alph, PROG_VARS, PROG_VARS0,                                              & ! (in)
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,                        & ! (in)
      lmesh%Gsqrt, lmesh%GsqrtH, lmesh%gam, GsqrtV, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2), & ! (in)    
      lmesh%normal_fn(:,:,3), vmapM, vmapP, elem%IndexH2Dto3D_bnd,              & ! (in)
      lmesh, elem, lmesh%lcmesh2D, lmesh%lcmesh2D%refElem2D                     ) ! (in)

    !$omp parallel private( ke_xy, ke_z, ke, ke2d, p, i,j,pv, &
    !$omp DPRES, RHOT, drho, pt_, Flux, DFlux,                &
    !$omp E33, RGsqrtV, CPtot_ov_CVtot                        )

    !$omp do collapse(2)
    do ke_z=1, lmesh%NeZ
    do ke_xy=1, lmesh%NeX*lmesh%NeY
      ke = ke_xy + (ke_z-1)*lmesh%NeX*lmesh%NeY
      ke2d = lmesh%EMap3Dto2D(ke)

      do p=1, elem%Np
        RGsqrtV(p) = 1.0_RP / GsqrtV(p,ke)
      end do

      !-
      do p=1, elem%Np
        Flux(p,DENS_VID) = PROG_VARS(p,ke,MOMZ_VID) &
                         + GsqrtV(p,ke) * lmesh%GI3(p,ke,1) * PROG_VARS(p,ke,MOMX_VID) &
                         + GsqrtV(p,ke) * lmesh%GI3(p,ke,2) * PROG_VARS(p,ke,MOMY_VID)
      end do

      RHOT(:) = THERM_hyd(:,ke) + PROG_VARS(:,ke,RHOT_VID)
      do p=1, elem%Np
        pt_ = RHOT(p) / ( PROG_VARS(p,ke,DENS_VID) + DENS_hyd(p,ke) )
        Flux(p,RHOT_VID) = pt_ * Flux(p,DENS_VID)
      end do

      do p=1, elem%Np
        Flux(p,MOMZ_VID) = PRES00 * ( Rtot(p,ke) * rP0 * RHOT(p) )**(CPtot(p,ke) / CVtot(p,ke)) &
                         - PRES_hyd(p,ke)
      end do

      !-
      call element3D_operation%Dz( Flux(:,DENS_VID), DFlux(:,1,DENS_VID) )
      call element3D_operation%LiftV( del_flux(:,DENS_VID,ke), DFlux(:,2,DENS_VID)  )

      call element3D_operation%Dz( Flux(:,RHOT_VID), DFlux(:,1,RHOT_VID) )
      call element3D_operation%LiftV( del_flux(:,RHOT_VID,ke), DFlux(:,2,RHOT_VID)  )

      call element3D_operation%Dz( Flux(:,MOMZ_VID), DFlux(:,1,MOMZ_VID) )
      call element3D_operation%LiftV( del_flux(:,MOMZ_VID,ke), DFlux(:,2,MOMZ_VID)  )

      !-
      do p=1, elem%Np
        E33 = lmesh%Escale(p,ke,3,3)

        DENS_t(p,ke) = - ( &
              E33 * DFlux(p,1,DENS_VID) &
            + DFlux(p,2,DENS_VID)       ) * RGsqrtV(p)
          
        RHOT_t(p,ke) = - ( &
              E33 * DFlux(p,1,RHOT_VID) &
            + DFlux(p,2,RHOT_VID)       ) * RGsqrtV(p)
      end do

      call element3D_operation%VFilterPM1( PROG_VARS(:,ke,DENS_VID), &
        drho )
      do p=1, elem%Np
        E33 = lmesh%Escale(p,ke,3,3)

        MOMZ_t(p,ke) = - ( &
              E33 * DFlux(p,1,MOMZ_VID) &
            + DFlux(p,2,MOMZ_VID)       ) * RGsqrtV(p) &
            - Grav * drho(p) 
      end do

      if ( flag_cal_mat ) then
        do j=1, jm
        do pv=1, elem%Nnode_v
        do i=1, im
          p = i + (j-1)*im + (pv-1)*im*jm
          DENS(i,pv,j,ke) = DENS_hyd(p,ke) + PROG_VARS(p,ke,DENS_VID)
          POT(i,pv,j,ke) = RHOT(p) / DENS(i,pv,j,ke)
          W(i,pv,j,ke) = PROG_VARS(p,ke,MOMZ_VID) / DENS(i,pv,j,ke)
          WT(i,pv,j,ke) = Flux(p,DENS_VID) / DENS(i,pv,j,ke)
        end do
        end do
        end do
        do j=1, jm
        do pv=1, elem%Nnode_v
        do i=1, im
          p = i + (j-1)*im + (pv-1)*im*jm
          CPtot_ov_CVtot = CPtot(p,ke) / CVtot(p,ke)
          DPDRHOT(i,pv,j,ke) = CPtot_ov_CVtot &
                            * PRES00 * ( Rtot(p,ke) / PRES00 * RHOT(p) )**CPtot_ov_CVtot &
                            / RHOT(p)
        end do
        end do
        end do
      end if

    end do
    end do
    !$omp end do

    if ( flag_cal_b ) then
      !$omp do collapse(2)
      do ke=1, lmesh%Ne
      do pv=1, elem%Nnode_v
      do j=1, jm
      do i=1, im
        p  = i + (j-1)*im + (pv-1)*im*jm
        b(i,1,pv,j,ke) = impl_fac * DENS_t(p,ke)         &
                       - PROG_VARS  (p,ke,DENS_VID)      &
                       + DDENS00(p,ke)
        b(i,2,pv,j,ke) = impl_fac * MOMZ_t(p,ke)         &
                       - PROG_VARS  (p,ke,MOMZ_VID)      &
                       + MOMZ00(p,ke)
        b(i,3,pv,j,ke) = impl_fac * RHOT_t(p,ke)         &
                       - PROG_VARS  (p,ke,RHOT_VID)      &
                       + DRHOT00(p,ke)
      end do
      end do
      end do
      end do
      !$omp end do
    end if
    !$omp end parallel

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve( PROG_VARS, &
    b, DENS, W, WT, POT, DPDRHOT, alph,                          &
    GsqrtV, IntrpMat_VPOrdM1,                                    &
    impl_fac, dt,                                                &
    vmapM, vmapP, lmesh, elem, im, jm                            )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_use_block_var3 => atm_dyn_dgm_hevi_common_linalgebra_use_block_var3

    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: PROG_VARS (elem%Nnode_h1D**2,elem%Nnode_v,lmesh%NeX*lmesh%NeY,lmesh%NeZ,PRGVAR_NUM)
    real(RP), intent(inout) :: b(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DENS(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: W(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: WT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: POT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: IntrpMat_VPOrdM1(elem%Np,elem%Np)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)


    integer :: Colmask(elem%Nnode_v)
    real(RP), allocatable :: G(:,:,:,:,:,:)
    type(vi_lu_store), pointer :: lu_st
    real(RP) :: IntrpMat_VPOrdM1_(elem%Nnode_v,elem%Nnode_v)
    real(RP) :: Dx3(elem%Nnode_v,elem%Nnode_v)
    real(RP) :: Id(elem%Nnode_v,elem%Nnode_v)

    integer :: ke_xy, ke_z
    integer :: i, j, ij, pv, pv2
    integer :: v
    integer :: pp
    integer :: p, p1, p2, p3
    !-----------------------------------------------------------------

    ij = 1
    Colmask(:) = elem%Colmask(:,ij)
    do pv2=1, elem%Nnode_v
    do pv=1, elem%Nnode_v
      p = ij + (pv-1)*elem%Nnode_h1D**2
      Dx3(pv,pv2) = impl_fac * elem%Dx3(p,Colmask(pv2))
      IntrpMat_VPOrdM1_(pv,pv2) = impl_fac * Grav * IntrpMat_VPOrdM1(p,Colmask(pv2))
    end do
    end do

    Id(:,:) = 0.0_RP
    do pv=1, elem%Nnode_v
      Id(pv,pv) = 1.0_RP
    end do

    if ( linkernel_use_block_var3( elem%Nnode_v, im ) ) then
      if ( VI_reuse_lu_flag ) then
        lu_st => get_lu_store( lmesh%lcdomID )
        if ( lu_st%valid .and. lu_st%impl_fac == impl_fac ) then
          ! Substitutions only, with the LU factors stored at the first solve of this step
          call vi_solve_reuse( b,                                       & ! (inout)
            lu_st%A, lu_st%ipiv, lu_st%L, lu_st%G, lmesh, elem, im, jm ) ! (in)
        else
          ! Fused solve, keeping the LU factors for the later solves of this step
          if ( .not. allocated(lu_st%A) ) then
            allocate( lu_st%A(im,3*elem%Nnode_v,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ) )
            allocate( lu_st%ipiv(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ) )
            allocate( lu_st%L(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ) )
            allocate( lu_st%G(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ) )
          end if
          call vi_solve_fused( b, lu_st%G,                             & ! (inout)
            WT, POT, DPDRHOT, alph, GsqrtV, lmesh%normal_fn(:,:,3),    & ! (in)
            Id, Dx3, IntrpMat_VPOrdM1_, impl_fac, lmesh, elem, im, jm, & ! (in)
            Ast=lu_st%A, Lst=lu_st%L, ipivst=lu_st%ipiv                ) ! (out)
          lu_st%valid = .true.
          lu_st%impl_fac = impl_fac
        end if
      else
        ! Construction, block elimination and LU solve of each column at once (fused)
        allocate( G(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ) )
        call vi_solve_fused( b, G,                                     & ! (inout)
          WT, POT, DPDRHOT, alph, GsqrtV, lmesh%normal_fn(:,:,3),      & ! (in)
          Id, Dx3, IntrpMat_VPOrdM1_, impl_fac, lmesh, elem, im, jm    ) ! (in)
        deallocate( G )
      end if
    else
      ! Construction, block elimination and LU solve for all columns per element layer
      call vi_solve_split( b,                                        & ! (inout)
        DENS, W, WT, POT, DPDRHOT, alph, GsqrtV,                     & ! (in)
        Id, Dx3, IntrpMat_VPOrdM1_, impl_fac, dt, lmesh, elem, im, jm ) ! (in)
    end if

    call PROF_rapstart( 'hevi_cal_vi_lin', 3)
    !$omp parallel do collapse(3) private(pv,i,j,p1,pp)
    do ke_z=1, lmesh%NeZ
    do ke_xy=1, lmesh%NeX * lmesh%NeY
    do j=1, jm
      do pv=1, elem%Nnode_v
      do i=1, im
        p1 = 1 + (pv-1)*3
        pp = i + (j-1)*im
        PROG_VARS(pp,pv,ke_xy,ke_z,DENS_VID) = PROG_VARS(pp,pv,ke_xy,ke_z,DENS_VID) + b(i,p1  ,j,ke_xy,ke_z)
        PROG_VARS(pp,pv,ke_xy,ke_z,MOMZ_VID) = PROG_VARS(pp,pv,ke_xy,ke_z,MOMZ_VID) + b(i,p1+1,j,ke_xy,ke_z)
        PROG_VARS(pp,pv,ke_xy,ke_z,RHOT_VID) = PROG_VARS(pp,pv,ke_xy,ke_z,RHOT_VID) + b(i,p1+2,j,ke_xy,ke_z)
      end do
      end do
    end do
    end do
    end do
!    call PROF_rapend( 'hevi_cal_vi_lin_post', 3)
    call PROF_rapend( 'hevi_cal_vi_lin', 3)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve

!OCL SERIAL
  !> Vertical implicit solve (var3): for each element layer, construct the blocks of all
  !! columns (construct_matbnd), eliminate the lower blocks, and solve the diagonal blocks
  !! (atm_dyn_dgm_hevi_common_linalgebra_solve_var3); then backward substitution.
  subroutine vi_solve_split( b,                                   &
    DENS, W, WT, POT, DPDRHOT, alph, GsqrtV,                      &
    Id, Dx3, IntrpMat_VPOrdM1_, impl_fac, dt, lmesh, elem, im, jm )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_solve_var3 => atm_dyn_dgm_hevi_common_linalgebra_solve_var3

    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: b(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DENS(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: W(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: WT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: POT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: Id(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: Dx3(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: IntrpMat_VPOrdM1_(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt

    real(RP) :: tmp_v3(3)
    real(RP) :: BndMatD(im,3*elem%Nnode_v,3*elem%Nnode_v,jm,lmesh%Ne2D)
    real(RP) :: BndMatL(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D)
    real(RP) :: G(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ)

    integer :: ke_xy, ke_z
    integer :: i, j, pv
    integer :: v
    integer :: p1, p2, p3
    !-----------------------------------------------------------------

    do ke_z=1,lmesh%NeZ
#ifdef FAPP
      call fapp_start( 'hevi_matbnd', 1, 0 )
#endif
      call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd( &
        BndMatL, BndMatD, G(:,:,:,:,:,ke_z),                         & ! (out)
        DENS, W, WT, POT, DPDRHOT, alph,                             &
        GsqrtV, lmesh%normal_fn(:,:,3), Id, Dx3, IntrpMat_VPOrdM1_,  &
        impl_fac, dt, lmesh, elem, im, jm, ke_z )
#ifdef FAPP
      call fapp_stop( 'hevi_matbnd', 1, 0 )
#endif

      call PROF_rapstart( 'hevi_cal_vi_lin', 3)        
!      call PROF_rapstart( 'hevi_cal_vi_lin_pre', 3)          
      if ( ke_z > 1 ) then        
        !$omp parallel do private( ke_xy,j,pv,i,v, p1,p2,p3,tmp_v3 ) collapse(2)
        do ke_xy=1, lmesh%NeX * lmesh%NeY
        do j=1, jm
          do pv=1, 3*elem%Nnode_v
          do i=1, im
            p1 = 1 + (elem%Nnode_v-1)*3
            p2 = p1 + 1
            p3 = p1 + 2

            tmp_v3(:) = BndMatL(i,pv,:,j,ke_xy)
            BndMatD(i,pv,1,j,ke_xy) = BndMatD(i,pv,1,j,ke_xy) &
                              - tmp_v3(1) * G(i,p1,1,j,ke_xy,ke_z-1) &
                              - tmp_v3(2) * G(i,p2,1,j,ke_xy,ke_z-1) &
                              - tmp_v3(3) * G(i,p3,1,j,ke_xy,ke_z-1)
            BndMatD(i,pv,2,j,ke_xy) = BndMatD(i,pv,2,j,ke_xy) &
                              - tmp_v3(1) * G(i,p1,2,j,ke_xy,ke_z-1) &
                              - tmp_v3(2) * G(i,p2,2,j,ke_xy,ke_z-1) &
                              - tmp_v3(3) * G(i,p3,2,j,ke_xy,ke_z-1)
            BndMatD(i,pv,3,j,ke_xy) = BndMatD(i,pv,3,j,ke_xy) &
                              - tmp_v3(1) * G(i,p1,3,j,ke_xy,ke_z-1) &
                              - tmp_v3(2) * G(i,p2,3,j,ke_xy,ke_z-1) &
                              - tmp_v3(3) * G(i,p3,3,j,ke_xy,ke_z-1)
            b(i,pv,j,ke_xy,ke_z) = b(i,pv,j,ke_xy,ke_z) &
              - tmp_v3(1) * b(i,p1,j,ke_xy,ke_z-1) &
              - tmp_v3(2) * b(i,p2,j,ke_xy,ke_z-1) &
              - tmp_v3(3) * b(i,p3,j,ke_xy,ke_z-1)              
          end do
          end do
        end do
        end do
      end if
!      call PROF_rapend( 'hevi_cal_vi_lin_pre', 3)

      call PROF_rapstart( 'hevi_cal_vi_lin_core', 3)
#ifdef FAPP
      call fapp_start( 'hevi_lin_core', 2, 0 )
#endif
      call linkernel_solve_var3( BndMatD, b(:,:,:,:,ke_z), G(:,:,:,:,:,ke_z), &
        elem%Nnode_v, im, jm, lmesh%Ne2D, ke_z == lmesh%NeZ )
#ifdef FAPP
      call fapp_stop( 'hevi_lin_core', 2, 0 )
#endif

      call PROF_rapend( 'hevi_cal_vi_lin_core', 3)
      call PROF_rapend( 'hevi_cal_vi_lin', 3)
    end do

    call PROF_rapstart( 'hevi_cal_vi_lin', 3)
!    call PROF_rapstart( 'hevi_cal_vi_lin_post', 3)
    do ke_z=lmesh%NeZ-1, 1, -1
      !$omp parallel do private( ke_xy,j,pv,i, tmp_v3 ) collapse(2)          
      do ke_xy=1, lmesh%NeX * lmesh%NeY
      do j=1, jm
        do pv=1, 3*elem%Nnode_v
        do i=1, im
          tmp_v3(:) = G(i,pv,:,j,ke_xy,ke_z)
          b(i,pv,j,ke_xy,ke_z) = b(i,pv,j,ke_xy,ke_z) &
            - tmp_v3(1) * b(i,1,j,ke_xy,ke_z+1) &
            - tmp_v3(2) * b(i,2,j,ke_xy,ke_z+1) &
            - tmp_v3(3) * b(i,3,j,ke_xy,ke_z+1)
        end do
        end do
      end do
      end do
    end do
    call PROF_rapend( 'hevi_cal_vi_lin', 3)

    return
  end subroutine vi_solve_split

!OCL SERIAL
  !> Vertical implicit solve (var3), fused version: each thread takes columns (ke2D, j)
  !! and, for each element layer, constructs the diagonal block directly into a private
  !! work array, eliminates the lower block, and solves the block; then the backward
  !! substitution of the column. The large arrays BndMatD/BndMatL are not needed.
  !! The arithmetic is the same as vi_solve_split.
  !! If Ast, Lst and ipivst are present, the LU factors of the diagonal blocks, the lower
  !! blocks and the pivot rows are also stored (for vi_solve_reuse).
  subroutine vi_solve_fused( b, G,                                &
    WT, POT, DPDRHOT, alph, GsqrtV, nz,                           &
    Id, Dx3, IntrpMat_VPOrdM1_, impl_fac, lmesh, elem, im, jm,    &
    Ast, Lst, ipivst                                              )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_solve_block_var3 => atm_dyn_dgm_hevi_common_linalgebra_solve_block_var3

    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: b(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(out) :: G(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ)  ! D'^-1 U
    real(RP), intent(in) :: WT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: POT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: Id(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: Dx3(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: IntrpMat_VPOrdM1_(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: impl_fac

    real(RP), intent(out), optional :: Ast(im,3*elem%Nnode_v,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(out), optional :: Lst(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ)
    integer,  intent(out), optional :: ipivst(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)

    real(RP) :: tmp_v3(3)
    real(RP) :: A(im,3*elem%Nnode_v,3*elem%Nnode_v)   ! diagonal block (thread private)
    real(RP) :: Lblk(im,3*elem%Nnode_v,3)             ! lower block (thread private)
    integer :: ipiv(im,3*elem%Nnode_v)                ! pivot rows (thread private)
    logical :: store

    integer :: ke_xy, ke_z
    integer :: i, j, pv
    integer :: p1, p2, p3
    !-----------------------------------------------------------------

    store = present(Ast) .and. present(Lst) .and. present(ipivst)

    call PROF_rapstart( 'hevi_cal_vi_fused', 3)
#ifdef FAPP
    call fapp_start( 'hevi_fused', 1, 0 )
#endif

    p1 = 1 + (elem%Nnode_v-1)*3
    p2 = p1 + 1
    p3 = p1 + 2

    !$omp parallel do collapse(2) private( ke_xy, j, ke_z, pv, i, tmp_v3, A, Lblk, ipiv )
    do ke_xy=1, lmesh%Ne2D
    do j=1, jm
      do ke_z=1, lmesh%NeZ
        if ( store ) then
          ! the block is constructed and factorized directly in the store (no copy)
          call fused_block( Ast(:,:,:,j,ke_xy,ke_z), Lst(:,:,:,j,ke_xy,ke_z),   & ! (out)
            ipivst(:,:,j,ke_xy,ke_z), b, G,                                     & ! (inout)
            WT, POT, DPDRHOT, alph, GsqrtV, nz,                                 & ! (in)
            Id, Dx3, IntrpMat_VPOrdM1_, impl_fac,                               & ! (in)
            lmesh, elem, im, jm, ke_xy, j, ke_z                                 ) ! (in)
        else
          call fused_block( A, Lblk, ipiv, b, G,                                &
            WT, POT, DPDRHOT, alph, GsqrtV, nz,                                 &
            Id, Dx3, IntrpMat_VPOrdM1_, impl_fac,                               &
            lmesh, elem, im, jm, ke_xy, j, ke_z                                 )
        end if
      end do

      ! backward substitution of this column
      do ke_z=lmesh%NeZ-1, 1, -1
        do pv=1, 3*elem%Nnode_v
        do i=1, im
          tmp_v3(:) = G(i,pv,:,j,ke_xy,ke_z)
          b(i,pv,j,ke_xy,ke_z) = b(i,pv,j,ke_xy,ke_z) &
            - tmp_v3(1) * b(i,1,j,ke_xy,ke_z+1) &
            - tmp_v3(2) * b(i,2,j,ke_xy,ke_z+1) &
            - tmp_v3(3) * b(i,3,j,ke_xy,ke_z+1)
        end do
        end do
      end do
    end do
    end do

#ifdef FAPP
    call fapp_stop( 'hevi_fused', 1, 0 )
#endif
    call PROF_rapend( 'hevi_cal_vi_fused', 3)

    return
  end subroutine vi_solve_fused

!OCL SERIAL
  !> One block of vi_solve_fused: construction of the diagonal block A and the lower
  !! block Lblk, elimination of the lower block (A and b), and the LU solve of A x = [b, G].
  !! On return, A holds the LU factors and ipiv the pivot rows.
  subroutine fused_block( A, Lblk, ipiv, b, G,                    &
    WT, POT, DPDRHOT, alph, GsqrtV, nz,                           &
    Id, Dx3, IntrpMat_VPOrdM1_, impl_fac,                         &
    lmesh, elem, im, jm, ke_xy, j, ke_z                           )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_solve_block_var3 => atm_dyn_dgm_hevi_common_linalgebra_solve_block_var3

    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(out) :: A(im,3*elem%Nnode_v,3*elem%Nnode_v)
    real(RP), intent(inout) :: Lblk(im,3*elem%Nnode_v,3)
    integer, intent(out) :: ipiv(im,3*elem%Nnode_v)
    real(RP), intent(inout) :: b(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(inout) :: G(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: WT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: POT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: Id(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: Dx3(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: IntrpMat_VPOrdM1_(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: impl_fac
    integer, intent(in) :: ke_xy, j, ke_z

    real(RP) :: tmp_v3(3)
    integer :: i, pv
    integer :: p1, p2, p3
    !-----------------------------------------------------------------

    p1 = 1 + (elem%Nnode_v-1)*3
    p2 = p1 + 1
    p3 = p1 + 2

    call construct_block( A, Lblk, G(:,:,:,j,ke_xy,ke_z),         & ! (out)
      WT, POT, DPDRHOT, alph, GsqrtV, nz,                         & ! (in)
      Id, Dx3, IntrpMat_VPOrdM1_, impl_fac,                       & ! (in)
      lmesh, elem, im, jm, ke_xy, j, ke_z                         ) ! (in)

    if ( ke_z > 1 ) then
      do pv=1, 3*elem%Nnode_v
      do i=1, im
        tmp_v3(:) = Lblk(i,pv,:)
        A(i,pv,1) = A(i,pv,1) &
                  - tmp_v3(1) * G(i,p1,1,j,ke_xy,ke_z-1) &
                  - tmp_v3(2) * G(i,p2,1,j,ke_xy,ke_z-1) &
                  - tmp_v3(3) * G(i,p3,1,j,ke_xy,ke_z-1)
        A(i,pv,2) = A(i,pv,2) &
                  - tmp_v3(1) * G(i,p1,2,j,ke_xy,ke_z-1) &
                  - tmp_v3(2) * G(i,p2,2,j,ke_xy,ke_z-1) &
                  - tmp_v3(3) * G(i,p3,2,j,ke_xy,ke_z-1)
        A(i,pv,3) = A(i,pv,3) &
                  - tmp_v3(1) * G(i,p1,3,j,ke_xy,ke_z-1) &
                  - tmp_v3(2) * G(i,p2,3,j,ke_xy,ke_z-1) &
                  - tmp_v3(3) * G(i,p3,3,j,ke_xy,ke_z-1)
        b(i,pv,j,ke_xy,ke_z) = b(i,pv,j,ke_xy,ke_z) &
          - tmp_v3(1) * b(i,p1,j,ke_xy,ke_z-1) &
          - tmp_v3(2) * b(i,p2,j,ke_xy,ke_z-1) &
          - tmp_v3(3) * b(i,p3,j,ke_xy,ke_z-1)
      end do
      end do
    end if

    call linkernel_solve_block_var3( A, b(:,:,j,ke_xy,ke_z), G(:,:,:,j,ke_xy,ke_z), &
      ipiv, elem%Nnode_v, im, ke_z == lmesh%NeZ )

    return
  end subroutine fused_block

!OCL SERIAL
  !> Vertical implicit solve (var3) with the LU factors stored by vi_solve_fused in the
  !! same time step: for each column, the forward elimination of b with the lower blocks
  !! and the substitutions with the diagonal blocks, then the backward substitution.
  !! If jm is a multiple of 4, the substitutions of 4 columns (j) are done together
  !! (independent chains of multiply-adds overlap; 8 columns were slower on A64FX). The arithmetic for b is the same as
  !! vi_solve_fused.
  subroutine vi_solve_reuse( b,                                   &
    Ast, ipivst, Lst, G, lmesh, elem, im, jm                      )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_subst_block_var3 => atm_dyn_dgm_hevi_common_linalgebra_subst_block_var3, &
      linkernel_subst_cols4_var3 => atm_dyn_dgm_hevi_common_linalgebra_subst_cols4_var3

    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: b(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: Ast(im,3*elem%Nnode_v,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    integer,  intent(in) :: ipivst(im,3*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: Lst(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: G(im,3*elem%Nnode_v,3,jm,lmesh%Ne2D,lmesh%NeZ)

    real(RP) :: tmp_v3(3)
    integer :: ke_xy, ke_z
    integer :: i, j, pv
    integer :: jb, j0, ncol
    integer :: p1, p2, p3
    !-----------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_reuse', 3)

    p1 = 1 + (elem%Nnode_v-1)*3
    p2 = p1 + 1
    p3 = p1 + 2

    ! number of columns solved together
    if ( mod(jm,4) == 0 ) then
      ncol = 4
    else
      ncol = 1
    end if

    !$omp parallel do collapse(2) private( ke_xy, jb, j0, j, ke_z, pv, i, tmp_v3 )
    do ke_xy=1, lmesh%Ne2D
    do jb=1, jm/ncol
      j0 = (jb-1)*ncol
      do ke_z=1, lmesh%NeZ
        if ( ke_z > 1 ) then
          do j=j0+1, j0+ncol
          do pv=1, 3*elem%Nnode_v
          do i=1, im
            tmp_v3(:) = Lst(i,pv,:,j,ke_xy,ke_z)
            b(i,pv,j,ke_xy,ke_z) = b(i,pv,j,ke_xy,ke_z) &
              - tmp_v3(1) * b(i,p1,j,ke_xy,ke_z-1) &
              - tmp_v3(2) * b(i,p2,j,ke_xy,ke_z-1) &
              - tmp_v3(3) * b(i,p3,j,ke_xy,ke_z-1)
          end do
          end do
          end do
        end if

        if ( ncol == 4 ) then
          call linkernel_subst_cols4_var3( Ast(:,:,:,j0+1:j0+4,ke_xy,ke_z),   &
            ipivst(:,:,j0+1:j0+4,ke_xy,ke_z), b(:,:,j0+1:j0+4,ke_xy,ke_z),   &
            elem%Nnode_v, im )
        else
          call linkernel_subst_block_var3( Ast(:,:,:,j0+1,ke_xy,ke_z),        &
            ipivst(:,:,j0+1,ke_xy,ke_z), b(:,:,j0+1,ke_xy,ke_z),             &
            elem%Nnode_v, im )
        end if
      end do

      ! backward substitution of these columns
      do ke_z=lmesh%NeZ-1, 1, -1
        do j=j0+1, j0+ncol
        do pv=1, 3*elem%Nnode_v
        do i=1, im
          tmp_v3(:) = G(i,pv,:,j,ke_xy,ke_z)
          b(i,pv,j,ke_xy,ke_z) = b(i,pv,j,ke_xy,ke_z) &
            - tmp_v3(1) * b(i,1,j,ke_xy,ke_z+1) &
            - tmp_v3(2) * b(i,2,j,ke_xy,ke_z+1) &
            - tmp_v3(3) * b(i,3,j,ke_xy,ke_z+1)
        end do
        end do
        end do
      end do
    end do
    end do

    call PROF_rapend( 'hevi_cal_vi_reuse', 3)

    return
  end subroutine vi_solve_reuse

  !> The store of the LU factors for the local mesh lcdomID (the list is extended if needed)
  function get_lu_store( lcdomID ) result(lu_st)
    implicit none
    integer, intent(in) :: lcdomID
    type(vi_lu_store), pointer :: lu_st

    type(vi_lu_store), allocatable :: tmp_list(:)
    integer :: n
    !-----------------------------------------------------------------
    if ( .not. allocated(vi_lu_store_list) ) then
      allocate( vi_lu_store_list(lcdomID) )
    else if ( size(vi_lu_store_list) < lcdomID ) then
      allocate( tmp_list(lcdomID) )
      do n=1, size(vi_lu_store_list)
        tmp_list(n)%valid = vi_lu_store_list(n)%valid
        tmp_list(n)%impl_fac = vi_lu_store_list(n)%impl_fac
        if ( allocated(vi_lu_store_list(n)%A) ) then
          call move_alloc( vi_lu_store_list(n)%A,    tmp_list(n)%A )
          call move_alloc( vi_lu_store_list(n)%ipiv, tmp_list(n)%ipiv )
          call move_alloc( vi_lu_store_list(n)%L,    tmp_list(n)%L )
          call move_alloc( vi_lu_store_list(n)%G,    tmp_list(n)%G )
        end if
        tmp_list(n)%uv_valid = vi_lu_store_list(n)%uv_valid
        tmp_list(n)%uv_impl_fac = vi_lu_store_list(n)%uv_impl_fac
        tmp_list(n)%uv_dt = vi_lu_store_list(n)%uv_dt
        if ( allocated(vi_lu_store_list(n)%A_uv) ) then
          call move_alloc( vi_lu_store_list(n)%A_uv,    tmp_list(n)%A_uv )
          call move_alloc( vi_lu_store_list(n)%ipiv_uv, tmp_list(n)%ipiv_uv )
          call move_alloc( vi_lu_store_list(n)%L_uv,    tmp_list(n)%L_uv )
          call move_alloc( vi_lu_store_list(n)%G_uv,    tmp_list(n)%G_uv )
        end if
        tmp_list(n)%alph_valid = vi_lu_store_list(n)%alph_valid
        if ( allocated(vi_lu_store_list(n)%alph) ) &
          call move_alloc( vi_lu_store_list(n)%alph, tmp_list(n)%alph )
      end do
      call move_alloc( tmp_list, vi_lu_store_list )
    end if
    lu_st => vi_lu_store_list(lcdomID)
    return
  end function get_lu_store


!OCL SERIAL  
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv( &
    MOMX_t, MOMY_t,                                          & ! (out)
    alph,                                                    & ! (out)
    PROG_VARS, PROG_VARS0,                                   & ! (in)
    DDENS00, MOMX00, MOMY00, MOMZ00, DRHOT00,                & ! (in)
    DENS_hyd, PRES_hyd, THERM_hyd,                           & ! (in)
    Rtot, CPtot, CVtot, GsqrtV,                              & ! (in)
    impl_fac, dt,                                            & ! (in)
    lmesh, elem,                                             & ! (in)
    vmapM, vmapP,                                            & ! (in)
    element3D_operation,                                     & ! (in)
    im, jm,                                                  & ! (in)
    b1D_ij_uv                                                ) ! (out)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    real(RP), intent(out) :: MOMX_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: MOMY_t(elem%Np,lmesh%NeA)
    real(RP), intent(out) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in)  :: PROG_VARS  (elem%Np,lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in)  :: PROG_VARS0 (elem%Np,lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in)  :: DDENS00(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMX00 (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMY00 (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: MOMZ00 (elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DRHOT00(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: DENS_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: PRES_hyd(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: THERM_hyd(elem%Np,lmesh%NeA)  ! hydrostatic part of RHOT
    real(RP), intent(in)  :: Rtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CPtot(elem%Np,lmesh%NeA)
    real(RP), intent(in)  :: CVtot(elem%Np,lmesh%NeA)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)   
    class(ElementOperationBase3D), intent(in) :: element3D_operation
    integer, intent(in) :: im, jm
    real(RP), intent(out), optional :: b1D_ij_uv(im*elem%Nnode_v,2,jm,lmesh%Ne)

    real(RP) :: RGsqrtV
    real(RP) :: LiftDelFlx(elem%Np,2)
    real(RP) :: del_flux(elem%NfpTot,2,lmesh%Ne)
    integer :: ke_xy, ke_z
    integer :: ke, ke2D
    integer :: fp

    integer :: i, j, p, pp, pv

    logical :: cal_alph
    type(vi_lu_store), pointer :: lu_st
    !--------------------------------------------------------

    ! alpha depends only on q^n: with VI_reuse_lu_flag, it is computed at the first call
    ! in a step and the stored value is used for the later calls of the step
    cal_alph = .true.
    if ( VI_reuse_lu_flag ) then
      lu_st => get_lu_store( lmesh%lcdomID )
      if ( lu_st%alph_valid ) then
        !$omp parallel do
        do ke=lmesh%NeS, lmesh%NeE
          alph(:,ke) = lu_st%alph(:,ke)
        end do
        cal_alph = .false.
      end if
    end if

    call vi_cal_del_flux_dyn_uv( del_flux, alph, & ! (out), (inout)
      cal_alph,                                                                & ! (in)
      PROG_VARS, PROG_VARS0,                                                   & ! (in)
      DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,                       & ! (in)
      lmesh%Gsqrt, lmesh%GIJ(:,:,1,1), lmesh%GIJ(:,:,1,2), lmesh%GIJ(:,:,2,2), & ! (in)
      lmesh%GsqrtH, lmesh%gam, GsqrtV, lmesh%GI3(:,:,1), lmesh%GI3(:,:,2),     & ! (in)    
      lmesh%normal_fn(:,:,3), vmapM, vmapP, elem%IndexH2Dto3D_bnd,             & ! (in)
      lmesh, elem, lmesh%lcmesh2D, lmesh%lcmesh2D%refElem2D                    ) ! (in)

    if ( VI_reuse_lu_flag .and. cal_alph ) then
      if ( .not. allocated(lu_st%alph) ) allocate( lu_st%alph(elem%NfpTot,lmesh%Ne) )
      !$omp parallel do
      do ke=lmesh%NeS, lmesh%NeE
        lu_st%alph(:,ke) = alph(:,ke)
      end do
      lu_st%alph_valid = .true.
    end if

    !$omp parallel private( ke_xy, ke_z, ke, ke2D, fp, pv, i, j, p, pp, &
    !$omp LiftDelFlx, RGsqrtV                         )

    !$omp do collapse(2)
    do ke_z=1, lmesh%NeZ
    do ke_xy=1, lmesh%NeX*lmesh%NeY
      ke = Ke_xy + (ke_z-1)*lmesh%NeX*lmesh%NeY
      ke2D = lmesh%EMap3Dto2D(ke)

      call element3D_operation%LiftV( del_flux(:,1,ke), LiftDelFlx(:,1)  )
      call element3D_operation%LiftV( del_flux(:,2,ke), LiftDelFlx(:,2)  )

      do fp=1, elem%Np
        RGsqrtV = 1.0_RP / GsqrtV(fp,ke)
        MOMX_t(fp,ke) = - LiftDelFlx(fp,1) * RGsqrtV
        MOMY_t(fp,ke) = - LiftDelFlx(fp,2) * RGsqrtV
      end do
    end do
    end do
    !$omp end do

    if ( present( b1D_ij_uv ) ) then
      !$omp do collapse(2)
      do ke=1, lmesh%Ne
      do pv=1, elem%Nnode_v
      do j=1, jm
      do i=1, im
        pp = i + (pv-1)*im
        p  = i + (j-1)*im + (pv-1)*im*jm
        b1D_ij_uv(pp,1,j,ke) = impl_fac * MOMX_t(p,ke)    &
                             - PROG_VARS  (p,ke,MOMX_VID) &
                             + MOMX00(p,ke)
        b1D_ij_uv(pp,2,j,ke) = impl_fac * MOMY_t(p,ke)    &
                             - PROG_VARS  (p,ke,MOMY_VID) &
                             + MOMY00(p,ke)
      end do
      end do
      end do
      end do
      !$omp end do
    end if
    !$omp end parallel

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_eval_Ax_uv

!OCL SERIAL
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv( PROG_VARS, &
    b_uv, alph,                                                  &
    GsqrtV,                                                      &
    impl_fac, dt,                                                &
    vmapM, vmapP, lmesh, elem, im, jm                            )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_solve_uv => atm_dyn_dgm_hevi_common_linalgebra_solve_uv, &
      linkernel_use_block_uv => atm_dyn_dgm_hevi_common_linalgebra_use_block_uv
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: PROG_VARS(elem%Nnode_h1D**2,elem%Nnode_v,lmesh%NeX*lmesh%NeY,lmesh%NeZ,PRGVAR_NUM)
    real(RP), intent(inout) :: b_uv(im*elem%Nnode_v,2,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)

    type(vi_lu_store), pointer :: lu_st
    real(RP), allocatable :: G_uv(:,:,:,:)
    integer :: Nv
    integer :: ke_xy, ke_z
    integer :: i, pv, j
    integer :: p, pp
    !-----------------------------------------------------------------

    Nv = elem%Nnode_v
    if ( VI_reuse_lu_flag .and. linkernel_use_block_uv( Nv, im ) ) then
      lu_st => get_lu_store( lmesh%lcdomID )
      if ( lu_st%uv_valid .and. lu_st%uv_impl_fac == impl_fac .and. lu_st%uv_dt == dt ) then
        call vi_solve_uv_reuse( b_uv, lu_st%A_uv, lu_st%ipiv_uv, lu_st%L_uv, lu_st%G_uv, &
          lmesh, elem, im, jm )
      else
        if ( .not. allocated(lu_st%A_uv) ) then
          allocate( lu_st%A_uv(im,Nv,Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
          allocate( lu_st%ipiv_uv(im,Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
          allocate( lu_st%L_uv(im*Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
          allocate( lu_st%G_uv(im*Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
        end if
        call vi_solve_uv_construct( b_uv, lu_st%G_uv, alph, GsqrtV, impl_fac, dt, &
          vmapM, vmapP, lmesh, elem, im, jm,                                     &
          Ast=lu_st%A_uv, ipivst=lu_st%ipiv_uv, Lst=lu_st%L_uv                   )
        lu_st%uv_valid = .true.
        lu_st%uv_impl_fac = impl_fac
        lu_st%uv_dt = dt
      end if
    else
      allocate( G_uv(im*Nv,jm,lmesh%Ne2D,lmesh%NeZ) )
      call vi_solve_uv_construct( b_uv, G_uv, alph, GsqrtV, impl_fac, dt, &
        vmapM, vmapP, lmesh, elem, im, jm )
      deallocate( G_uv )
    end if

    call PROF_rapstart( 'hevi_cal_vi_lin_uv', 3)
    !$omp parallel do private(ke_z,ke_xy,j,pv,i,pp,p) collapse(2)
    do ke_z=1, lmesh%NeZ
    do ke_xy=1, lmesh%NeX * lmesh%NeY
      do j=1, jm
        do pv=1, elem%Nnode_v
        do i=1, im    
          p = i + (pv-1)*im
          pp = i + (j-1)*im
          PROG_VARS(pp,pv,ke_xy,ke_z,MOMX_VID) = PROG_VARS(pp,pv,ke_xy,ke_z,MOMX_VID) + b_uv(p,1,j,ke_xy,ke_z)
          PROG_VARS(pp,pv,ke_xy,ke_z,MOMY_VID) = PROG_VARS(pp,pv,ke_xy,ke_z,MOMY_VID) + b_uv(p,2,j,ke_xy,ke_z)
        end do
        end do
      end do
    end do
    end do
    call PROF_rapend( 'hevi_cal_vi_lin_uv', 3) 

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_solve_uv

  !> Construct the uv block-tridiagonal system and solve it by the block Thomas algorithm.
  !! If Ast, ipivst and Lst are present, the LU factors of the diagonal blocks, their pivot
  !! rows and the lower blocks are stored for vi_solve_uv_reuse (G_uv is stored by the caller).
  subroutine vi_solve_uv_construct( b_uv, G_uv,         &
    alph, GsqrtV, impl_fac, dt, vmapM, vmapP,           &
    lmesh, elem, im, jm, Ast, ipivst, Lst               )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_solve_uv => atm_dyn_dgm_hevi_common_linalgebra_solve_uv
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: b_uv(im*elem%Nnode_v,2,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(inout) :: G_uv(im*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    real(RP), intent(out), optional :: Ast(im,elem%Nnode_v,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    integer,  intent(out), optional :: ipivst(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(out), optional :: Lst(im*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)

    real(RP) :: tmp
    real(RP) :: BndMatD_uv(im*elem%Nnode_v,elem%Nnode_v,jm,lmesh%Ne2D)
    real(RP) :: BndMatL_uv(im*elem%Nnode_v,jm,lmesh%Ne2D)
    logical :: store

    integer :: ke_xy, ke_z
    integer :: i, pv, j
    integer :: pp, p2
    !-----------------------------------------------------------------

    store = present(Ast) .and. present(ipivst) .and. present(Lst)

    do ke_z=1, lmesh%NeZ
      call atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd_uv( &
        BndMatL_uv, BndMatD_uv,  G_uv(:,:,:,ke_z),                     & ! (out)
        alph, GsqrtV, impl_fac, dt, lmesh, elem, im, jm, vmapM, vmapP, & ! (in)
        ke_z ) ! (in)

      call PROF_rapstart( 'hevi_cal_vi_lin_uv', 3)        
      if ( ke_z > 1 ) then
        !$omp parallel do private( ke_xy,j,pv,i, pp,p2,tmp ) collapse(2)
        do ke_xy=1, lmesh%NeX * lmesh%NeY
        do j=1, jm
            do pv=1, elem%Nnode_v
            do i=1, im
              pp = i + (pv-1)*im
              p2 = i + (elem%Nnode_v-1)*im
              tmp = BndMatL_uv(pp,j,ke_xy)
              BndMatD_uv(pp,1,j,ke_xy) = BndMatD_uv(pp,1,j,ke_xy) - tmp * G_uv(p2,j,ke_xy,ke_z-1)
              b_uv(pp,1,j,ke_xy,ke_z) = b_uv(pp,1,j,ke_xy,ke_z) - tmp * b_uv(p2,1,j,ke_xy,ke_z-1)
              b_uv(pp,2,j,ke_xy,ke_z) = b_uv(pp,2,j,ke_xy,ke_z) - tmp * b_uv(p2,2,j,ke_xy,ke_z-1)
            end do
            end do
        end do
        end do
        if ( store ) Lst(:,:,:,ke_z) = BndMatL_uv(:,:,:)
      end if
      
      if ( store ) then
        call linkernel_solve_uv( BndMatD_uv, b_uv(:,:,:,:,ke_z), G_uv(:,:,:,ke_z), &
          elem%Nnode_v, im, jm, lmesh%Ne2D, ke_z==lmesh%NeZ,                      &
          Ast(:,:,:,:,:,ke_z), ipivst(:,:,:,:,ke_z)                               )
      else
        call linkernel_solve_uv( BndMatD_uv, b_uv(:,:,:,:,ke_z), G_uv(:,:,:,ke_z), &
          elem%Nnode_v, im, jm, lmesh%Ne2D, ke_z==lmesh%NeZ )
      end if

      call PROF_rapend( 'hevi_cal_vi_lin_uv', 3) 
    end do
    call PROF_rapstart( 'hevi_cal_vi_lin_uv', 3)
    do ke_z=lmesh%NeZ-1, 1, -1
      !$omp parallel do private( ke_xy,j,pv,i, pp,p2,tmp ) collapse(2)
      do ke_xy=1, lmesh%NeX * lmesh%NeY
      do j=1, jm
        do pv=1, elem%Nnode_v
        do i=1, im
          pp = i + (pv-1)*im
          p2 = i ! + (1-1)*im        
          tmp = G_uv(pp,j,ke_xy,ke_z)
          b_uv(pp,1,j,ke_xy,ke_z) = b_uv(pp,1,j,ke_xy,ke_z) - tmp * b_uv(p2,1,j,ke_xy,ke_z+1)
          b_uv(pp,2,j,ke_xy,ke_z) = b_uv(pp,2,j,ke_xy,ke_z) - tmp * b_uv(p2,2,j,ke_xy,ke_z+1)
        end do
        end do
      end do
      end do
    end do
    call PROF_rapend( 'hevi_cal_vi_lin_uv', 3) 

    return
  end subroutine vi_solve_uv_construct

  !> Solve the uv system with the LU factors stored by vi_solve_uv_construct
  !! (only the substitutions; the same arithmetic as vi_solve_uv_construct).
!OCL SERIAL
  subroutine vi_solve_uv_reuse( b_uv, Ast, ipivst, Lst, G_uv, &
    lmesh, elem, im, jm )
    use scale_atm_dyn_dgm_hevi_common_linalgebra, only: &
      linkernel_subst_block_uv => atm_dyn_dgm_hevi_common_linalgebra_subst_block_uv
    implicit none
    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im
    integer, intent(in) :: jm
    real(RP), intent(inout) :: b_uv(im*elem%Nnode_v,2,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: Ast(im,elem%Nnode_v,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    integer,  intent(in) :: ipivst(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: Lst(im*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: G_uv(im*elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)

    real(RP) :: tmp
    integer :: ke_xy, ke_z
    integer :: i, pv, j
    integer :: pp, p2
    integer :: Nv
    !-----------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_reuse_uv', 3)
    Nv = elem%Nnode_v

    !$omp parallel do private( ke_xy,j,ke_z,pv,i,pp,p2,tmp ) collapse(2)
    do ke_xy=1, lmesh%NeX * lmesh%NeY
    do j=1, jm
      do ke_z=1, lmesh%NeZ
        if ( ke_z > 1 ) then
          do pv=1, Nv
          do i=1, im
            pp = i + (pv-1)*im
            p2 = i + (Nv-1)*im
            tmp = Lst(pp,j,ke_xy,ke_z)
            b_uv(pp,1,j,ke_xy,ke_z) = b_uv(pp,1,j,ke_xy,ke_z) - tmp * b_uv(p2,1,j,ke_xy,ke_z-1)
            b_uv(pp,2,j,ke_xy,ke_z) = b_uv(pp,2,j,ke_xy,ke_z) - tmp * b_uv(p2,2,j,ke_xy,ke_z-1)
          end do
          end do
        end if
        call linkernel_subst_block_uv( Ast(:,:,:,j,ke_xy,ke_z), ipivst(:,:,j,ke_xy,ke_z), &
          b_uv(:,:,j,ke_xy,ke_z), Nv, im )
      end do
      do ke_z=lmesh%NeZ-1, 1, -1
        do pv=1, Nv
        do i=1, im
          pp = i + (pv-1)*im
          p2 = i
          tmp = G_uv(pp,j,ke_xy,ke_z)
          b_uv(pp,1,j,ke_xy,ke_z) = b_uv(pp,1,j,ke_xy,ke_z) - tmp * b_uv(p2,1,j,ke_xy,ke_z+1)
          b_uv(pp,2,j,ke_xy,ke_z) = b_uv(pp,2,j,ke_xy,ke_z) - tmp * b_uv(p2,2,j,ke_xy,ke_z+1)
        end do
        end do
      end do
    end do
    end do

    call PROF_rapend( 'hevi_cal_vi_reuse_uv', 3)
    return
  end subroutine vi_solve_uv_reuse

!--
!OCL SERIAL  
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd( &
    BndMatL, BndMatD, BndMatU,              & ! (out)
    DENS, W, WT, POT, DPDRHOT,              & ! (in)
    alph, GsqrtV, nz,                       & ! (in)
    Id, fac_Dx3, fac_IntrpMat_VPOrdM1,      & ! (in)
    impl_fac, dt,                           & ! (in)
    lmesh, elem, im, jm,                    & ! (in)
    ke_z                                    ) ! (in)

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im, jm
    real(RP), intent(out) :: BndMatL(im,3,elem%Nnode_v,3,jm,lmesh%Ne2D)
    real(RP), intent(out) :: BndMatD(im,3,elem%Nnode_v,3,elem%Nnode_v,jm,lmesh%Ne2D)
    real(RP), intent(out) :: BndMatU(im,3,elem%Nnode_v,3,jm,lmesh%Ne2D)
    real(RP), intent(in) :: DENS(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: W(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: WT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: POT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: Id(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: fac_Dx3(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: fac_IntrpMat_VPOrdM1(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: ke_z

    integer :: ke2D, j
    !---------------------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_matbnd', 3)

    !$omp parallel do collapse(2)
    do ke2D=1, lmesh%Ne2D
    do j=1, jm
      call construct_block( BndMatD(:,:,:,:,:,j,ke2D), BndMatL(:,:,:,:,j,ke2D), BndMatU(:,:,:,:,j,ke2D), & ! (out)
        WT, POT, DPDRHOT, alph, GsqrtV, nz, Id, fac_Dx3, fac_IntrpMat_VPOrdM1, impl_fac,               & ! (in)
        lmesh, elem, im, jm, ke2D, j, ke_z                                                               ) ! (in)
    end do
    end do

    call PROF_rapend( 'hevi_cal_vi_matbnd', 3)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd

!OCL SERIAL
  !> Construct ONE diagonal block (and the off-diagonal blocks L, U) of the vertical
  !! implicit system for the column (ke2D, j) and the element layer ke_z.
  !! Called inside OpenMP parallel regions (A, Lblk, Ublk: private or disjoint).
  !! Lblk (Ublk) is not defined at the bottom (top) boundary.
  subroutine construct_block( &
    A, Lblk, Ublk,                          & ! (out)
    WT, POT, DPDRHOT,                       & ! (in)
    alph, GsqrtV, nz,                       & ! (in)
    Id, fac_Dx3, fac_IntrpMat_VPOrdM1,      & ! (in)
    impl_fac,                               & ! (in)
    lmesh, elem, im, jm,                    & ! (in)
    ke2D, j, ke_z                           ) ! (in)

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im, jm
    real(RP), intent(out) :: A(im,3,elem%Nnode_v,3,elem%Nnode_v)
    real(RP), intent(inout) :: Lblk(im,3,elem%Nnode_v,3)
    real(RP), intent(inout) :: Ublk(im,3,elem%Nnode_v,3)
    real(RP), intent(in) :: WT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: POT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: DPDRHOT(im,elem%Nnode_v,jm,lmesh%Ne2D,lmesh%NeZ)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: Id(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: fac_Dx3(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: fac_IntrpMat_VPOrdM1(elem%Nnode_v,elem%Nnode_v)
    real(RP), intent(in) :: impl_fac
    integer, intent(in) :: ke2D, j, ke_z

    real(RP) :: rdz(im,elem%Nnode_v)   ! Escale(:,:,3,3) / GsqrtV
    real(RP) :: fac_dz
    real(RP) :: tmp1(im,elem%Nnode_v)
    real(RP) :: tmp2(im,elem%Nnode_v)

    integer :: p, pv, pv1, pv2
    integer :: fp,fp2
    integer :: ke
    integer :: ke_z2, ke_2
    integer :: ij, i
    integer :: f1, f2

    real(RP) :: fac
    logical :: bc_flag

    integer, parameter :: DENS_VID_LC = 1
    integer, parameter :: MOMZ_VID_LC = 2
    integer, parameter :: RHOT_VID_LC = 3
    !---------------------------------------------------------------------------

    ke = ke2D + (ke_z-1)*lmesh%Ne2D

    ! The division is independent of pv2: evaluate it once per node
    ! (Nnode_v divisions per column instead of Nnode_v**2).
    do pv=1, elem%Nnode_v
    do i=1, im
      ij = i + (j-1)*im
      p = ij + (pv-1)*im*jm
      rdz(i,pv) = lmesh%Escale(p,ke,3,3) / GsqrtV(p,ke)
    end do
    end do

    do pv2=1, elem%Nnode_v
    do pv=1, elem%Nnode_v
    do i=1, im
      fac_dz = rdz(i,pv) * fac_Dx3(pv,pv2)
      ! DDENS
      A(i,DENS_VID_LC,pv,DENS_VID_LC,pv2) = Id(pv,pv2)
      A(i,DENS_VID_LC,pv,MOMZ_VID_LC,pv2) = fac_dz
      A(i,DENS_VID_LC,pv,RHOT_VID_LC,pv2) = 0.0_RP

      ! MOMZ
      A(i,MOMZ_VID_LC,pv,MOMZ_VID_LC,pv2) = Id(pv,pv2) ! &
                                        !+ fac_dz_p(i,pv,pv2,j) * 2.0_RP * W0(i,pv2,j)  [ <- d_MOMZ ( MOMZ x MOMZ / DENS ) ]
      A(i,MOMZ_VID_LC,pv,DENS_VID_LC,pv2) = fac_IntrpMat_VPOrdM1(pv,pv2) ! &
                                        !- fac_dz_p(i,pv,pv2,j) * W0(i,pv2,j)**2        [ <- d_DENS ( MOMZ x MOMZ / DENS ) ]
      A(i,MOMZ_VID_LC,pv,RHOT_VID_LC,pv2) = fac_dz * DPDRHOT(i,pv2,j,ke2D,ke_z)

      ! DRHOT
      A(i,RHOT_VID_LC,pv,DENS_VID_LC,pv2) = - fac_dz * POT(i,pv2,j,ke2D,ke_z) * WT(i,pv2,j,ke2D,ke_z)
      A(i,RHOT_VID_LC,pv,MOMZ_VID_LC,pv2) =   fac_dz * POT(i,pv2,j,ke2D,ke_z)
      A(i,RHOT_VID_LC,pv,RHOT_VID_LC,pv2) = Id(pv,pv2) + fac_dz * WT(i,pv2,j,ke2D,ke_z)
    end do
    end do
    end do

    do f1=1, 2
      if (f1==1) then
        ke_z2 = max(ke_z-1,1)
        pv1 = 1; pv2 = elem%Nnode_v; f2 = 2
      else
        ke_z2 = min(ke_z+1,lmesh%NeZ)
        pv1 = elem%Nnode_v; pv2 = 1; f2 = 1
      end if
      ke_2 = ke2D + (ke_z2-1)*lmesh%Ne2D

      if ( (ke_z == 1 .and. f1==1) .or. (ke_z == lmesh%NeZ .and. f1==elem%Nfaces_v) ) then
        bc_flag = .true.
        pv2 = pv1; f2 = f1
      else 
        bc_flag = .false.    
      end if

      do pv=1, elem%Nnode_v
      do i=1, im
        ij = i + (j-1)*im
        fp  = elem%Nfp_h * elem%Nfaces_h + (f1-1)*elem%Nfp_v + ij
        fp2 = elem%Nfp_h * elem%Nfaces_h + (f2-1)*elem%Nfp_v + ij
        p = ij + (pv-1)*im*jm

        !--
        fac  = 0.5_RP * impl_fac / GsqrtV(p,ke) * elem%Lift(p,fp) * lmesh%Fscale(fp,ke)
        tmp1(i,pv) = fac * max( alph(fp,ke), alph(fp2,ke_2) )
        tmp2(i,pv) = fac * nz(fp,ke)
      end do
      end do

      !--

      if ( bc_flag ) then
        do pv=1, elem%Nnode_v
        do i=1, im
         ! d ( Eqs. ) / d DENS
          A(i,RHOT_VID_LC,pv,DENS_VID_LC,pv1) = A(i,RHOT_VID_LC,pv,DENS_VID_LC,pv1) + 2.0_RP * tmp2(i,pv) * POT(i,pv1,j,ke2D,ke_z) * WT(i,pv1,j,ke2D,ke_z)

         ! d ( Eqs. ) / d MOMZ            
          A(i,DENS_VID_LC,pv,MOMZ_VID_LC,pv1) = A(i,DENS_VID_LC,pv,MOMZ_VID_LC,pv1) - 2.0_RP * tmp2(i,pv)
          A(i,MOMZ_VID_LC,pv,MOMZ_VID_LC,pv1) = A(i,MOMZ_VID_LC,pv,MOMZ_VID_LC,pv1) + 2.0_RP * tmp1(i,pv)
          A(i,RHOT_VID_LC,pv,MOMZ_VID_LC,pv1) = A(i,RHOT_VID_LC,pv,MOMZ_VID_LC,pv1) - 2.0_RP * tmp2(i,pv) * POT(i,pv1,j,ke2D,ke_z)

         ! d ( Eqs. ) / d RHOT
          A(i,RHOT_VID_LC,pv,RHOT_VID_LC,pv1) = A(i,RHOT_VID_LC,pv,RHOT_VID_LC,pv1) - 2.0_RP * tmp2(i,pv) * WT(i,pv1,j,ke2D,ke_z)

        end do
        end do
      else
        do pv=1, elem%Nnode_v
        do i=1, im
          ! d ( Eqs. ) / d DENS
          A(i,DENS_VID_LC,pv,DENS_VID_LC,pv1) = A(i,DENS_VID_LC,pv,DENS_VID_LC,pv1) + tmp1(i,pv)
          A(i,RHOT_VID_LC,pv,DENS_VID_LC,pv1) = A(i,RHOT_VID_LC,pv,DENS_VID_LC,pv1) + tmp2(i,pv) * POT(i,pv1,j,ke2D,ke_z) * WT(i,pv1,j,ke2D,ke_z)

          ! d ( Eqs. ) / d MOMZ
          A(i,DENS_VID_LC,pv,MOMZ_VID_LC,pv1) = A(i,DENS_VID_LC,pv,MOMZ_VID_LC,pv1) - tmp2(i,pv)
          A(i,MOMZ_VID_LC,pv,MOMZ_VID_LC,pv1) = A(i,MOMZ_VID_LC,pv,MOMZ_VID_LC,pv1) + tmp1(i,pv)
          A(i,RHOT_VID_LC,pv,MOMZ_VID_LC,pv1) = A(i,RHOT_VID_LC,pv,MOMZ_VID_LC,pv1) - tmp2(i,pv) * POT(i,pv1,j,ke2D,ke_z)

          ! d ( Eqs. ) / d RHOT
          A(i,MOMZ_VID_LC,pv,RHOT_VID_LC,pv1) = A(i,MOMZ_VID_LC,pv,RHOT_VID_LC,pv1) - tmp2(i,pv) * DPDRHOT(i,pv1,j,ke2D,ke_z)
          A(i,RHOT_VID_LC,pv,RHOT_VID_LC,pv1) = A(i,RHOT_VID_LC,pv,RHOT_VID_LC,pv1) + tmp1(i,pv) &
                                                                                                              - tmp2(i,pv) * WT(i,pv1,j,ke2D,ke_z)
        end do
        end do
        if ( f1 == 1 ) then
          do pv=1, elem%Nnode_v
          do i=1, im
            ! d ( Eqs. ) / d DENS
            Lblk(i,DENS_VID_LC,pv,DENS_VID_LC) = - tmp1(i,pv)
            Lblk(i,MOMZ_VID_LC,pv,DENS_VID_LC) = 0.0_RP
            Lblk(i,RHOT_VID_LC,pv,DENS_VID_LC) = - tmp2(i,pv) * POT(i,pv2,j,ke2D,ke_z2) * WT(i,pv2,j,ke2D,ke_z2)
            ! d ( Eqs. ) / d MOMZ
            Lblk(i,DENS_VID_LC,pv,MOMZ_VID_LC) = + tmp2(i,pv)
            Lblk(i,MOMZ_VID_LC,pv,MOMZ_VID_LC) = - tmp1(i,pv)            
            Lblk(i,RHOT_VID_LC,pv,MOMZ_VID_LC) = + tmp2(i,pv) * POT(i,pv2,j,ke2D,ke_z2)
            ! d ( Eqs. ) / d RHOT
            Lblk(i,DENS_VID_LC,pv,RHOT_VID_LC) = 0.0_RP  
            Lblk(i,MOMZ_VID_LC,pv,RHOT_VID_LC) = + tmp2(i,pv) * DPDRHOT(i,pv2,j,ke2D,ke_z2)
            Lblk(i,RHOT_VID_LC,pv,RHOT_VID_LC) = - tmp1(i,pv) &
                                                           + tmp2(i,pv) * WT(i,pv2,j,ke2D,ke_z2)
          end do
          end do            
        else
          do pv=1, elem%Nnode_v
          do i=1, im
            ! d ( Eqs. ) / d DENS
            Ublk(i,DENS_VID_LC,pv,DENS_VID_LC) = - tmp1(i,pv)
            Ublk(i,MOMZ_VID_LC,pv,DENS_VID_LC) = 0.0_RP
            Ublk(i,RHOT_VID_LC,pv,DENS_VID_LC) = - tmp2(i,pv) * POT(i,pv2,j,ke2D,ke_z2) * WT(i,pv2,j,ke2D,ke_z2)
            ! d ( Eqs. ) / d MOMZ
            Ublk(i,DENS_VID_LC,pv,MOMZ_VID_LC) = + tmp2(i,pv)
            Ublk(i,MOMZ_VID_LC,pv,MOMZ_VID_LC) = - tmp1(i,pv)            
            Ublk(i,RHOT_VID_LC,pv,MOMZ_VID_LC) = + tmp2(i,pv) * POT(i,pv2,j,ke2D,ke_z2)
            ! d ( Eqs. ) / d RHOT
            Ublk(i,DENS_VID_LC,pv,RHOT_VID_LC) = 0.0_RP  
            Ublk(i,MOMZ_VID_LC,pv,RHOT_VID_LC) = + tmp2(i,pv) * DPDRHOT(i,pv2,j,ke2D,ke_z2)
            Ublk(i,RHOT_VID_LC,pv,RHOT_VID_LC) = - tmp1(i,pv) &
                                                           + tmp2(i,pv) * WT(i,pv2,j,ke2D,ke_z2)
          end do
          end do            
        end if   
      end if

    end do ! end do for f

    return
  end subroutine construct_block


!OCL SERIAL  
  subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd_uv( &
    BndMatL_uv, BndMatD_uv, BndMatU_uv,     & ! (out)
    alph, GsqrtV,                           & ! (in)
    impl_fac, dt,                           & ! (in)
    lmesh, elem, im, jm,                    & ! (in)
    vmapM, vmapP, ke_z                      ) ! (in)

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem
    integer, intent(in) :: im, jm
    real(RP), intent(out) :: BndMatL_uv(im,elem%Nnode_v,jm,lmesh%Ne2D)
    real(RP), intent(out) :: BndMatD_uv(im,elem%Nnode_v,elem%Nnode_v,jm,lmesh%Ne2D)
    real(RP), intent(out) :: BndMatU_uv(im,elem%Nnode_v,jm,lmesh%Ne2D)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) :: GsqrtV(elem%Np,lmesh%Ne)
    real(RP), intent(in) :: impl_fac
    real(RP), intent(in) :: dt
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)    
    integer, intent(in) :: ke_z

    integer :: Colmask(elem%Nnode_v)
    real(RP) :: Id(elem%Nnode_v,elem%Nnode_v)
    real(RP) :: Dd(elem%Nnode_v)
    real(RP) :: tmp1(im,elem%Nnode_v)

    integer :: p, pv, pv1, pv2
    integer :: fp,fp2
    integer :: ke, ke2D
    integer :: ke_z2, ke_2
    integer :: ij, i, j
    integer :: f1, f2

    real(RP) :: fac
    logical :: bc_flag
    !---------------------------------------------------------------------------

    call PROF_rapstart( 'hevi_cal_vi_matbnd_uv', 3)

    Id(:,:) = 0.0_RP
    do p=1, elem%Nnode_v
      Id(p,p) = 1.0_RP
    end do

    !$omp parallel private(ke2D,j,ke, pv2,pv,i, f1, ke_z2, pv1,f2, bc_flag, ij,fp,fp2,p, fac,tmp1) 
    !$omp do collapse(2)
    do ke2D=1, lmesh%Ne2D
    do j=1, jm
      ke = ke2D + (ke_z-1)*lmesh%Ne2D

      do pv2=1, elem%Nnode_v
      do pv=1, elem%Nnode_v
      do i=1, im
        BndMatD_uv(i,pv,pv2,j,ke2D) = Id(pv,pv2)
      end do
      end do
      end do

      do f1=1, 2
        if (f1==1) then
          ke_z2 = max(ke_z-1,1)
          pv1 = 1; f2 = 2
        else
          ke_z2 = min(ke_z+1,lmesh%NeZ)
          pv1 = elem%Nnode_v; f2 = 1
        end if
        ke_2 = ke2D + (ke_z2-1)*lmesh%Ne2D

        if ( (ke_z == 1 .and. f1==1) .or. (ke_z == lmesh%NeZ .and. f1==elem%Nfaces_v) ) then
          bc_flag = .true.
          f2 = f1
        else 
          bc_flag = .false.    
        end if

        do pv=1, elem%Nnode_v
        do i=1, im
          ij = i + (j-1)*im
          fp  = elem%Nfp_h * elem%Nfaces_h + (f1-1)*elem%Nfp_v + ij
          fp2 = elem%Nfp_h * elem%Nfaces_h + (f2-1)*elem%Nfp_v + ij
          p = ij + (pv-1)*im*jm

          !--
          fac  = 0.5_RP * impl_fac / GsqrtV(p,ke)
          tmp1(i,pv) = fac * elem%Lift(p,fp) * lmesh%Fscale(fp,ke) &
              * max( alph(fp,ke), alph(fp2,ke_2) )
        end do
        end do

        if (bc_flag) then
        else
          BndMatD_uv(:,:,pv1,j,ke2D) = BndMatD_uv(:,:,pv1,j,ke2D) + tmp1(:,:)
          if (f1 == 1) then
            BndMatL_uv(:,:,j,ke2D) = - tmp1(:,:)
          else
            BndMatU_uv(:,:,j,ke2D) = - tmp1(:,:)
          end if
        end if
      end do ! end do for f

    end do ! end do for j
    end do ! end do for ke2D
    !$omp end do
    !$omp end parallel
    call PROF_rapend( 'hevi_cal_vi_matbnd_uv', 3)

    return
  end subroutine atm_dyn_dgm_nonhydro3d_rhot_hevi_common_construct_matbnd_uv

!-- private ----------------

!OCL SERIAL  
  subroutine vi_cal_del_flux_dyn_uv( del_flux, alph,          & ! (out), (inout)
    cal_alph,                                                 & ! (in)
    PVARS_, PVARS0_,                                          & ! (in)
    DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,        & ! (in)
    Gsqrt, G11, G12, G22, GsqrtH, gam, GsqrtV, G13, G23,      & ! (in)
    nz, vmapM, vmapP, iM2Dto3D, lmesh, elem, lmesh2D, elem2D  ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D
    real(RP), intent(out) ::  del_flux(elem%NfpTot,2,lmesh%Ne)
    real(RP), intent(inout) :: alph(elem%NfpTot,lmesh%Ne)  ! computed if cal_alph, otherwise given
    logical, intent(in) :: cal_alph
    real(RP), intent(in) ::  PVARS_ (elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in) ::  PVARS0_(elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in) ::  DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  PRES_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  THERM_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  Rtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  CPtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  CVtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  Gsqrt(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G11(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  G12(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  G22(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) ::  GsqrtH(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) :: gam(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GsqrtV(elem%Np*lmesh%Ne)
    real(RP), intent(in) ::  G13(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G23(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: iM2Dto3D(elem%NfpTot)
    
    integer :: fp, ke, ke2D
    integer :: iP(elem%NfpTot), iM(elem%NfpTot)
    real(RP) :: MOMX0(elem%NfpTot,2)
    real(RP) :: MOMY0(elem%NfpTot,2)
    real(RP) :: DRHOT0(elem%NfpTot,2)
    real(RP) :: rhot_hyd(elem%NfpTot,2)
    real(RP) :: CPtot_ov_CVtot(elem%NfpTot,2)
    real(RP) :: Rtot_(elem%NfpTot,2)
    real(RP) :: wt0(elem%NfpTot,2)
    real(RP) :: pres0(elem%NfpTot,2)
    real(RP) :: rdens0(elem%NfpTot,2)

    real(RP) :: Gsqrt_(elem%NfpTot,2)
    real(RP) :: GsqrtV_(elem%NfpTot,2)
    real(RP) :: RGsqrtV(elem%NfpTot,2)
    real(RP) :: rgam2(elem%NfpTot,2)
    real(RP) :: G13_(elem%NfpTot,2)
    real(RP) :: G23_(elem%NfpTot,2)
    real(RP) :: Gxz_(elem%NfpTot,2)
    real(RP) :: Gyz_(elem%NfpTot,2)
    real(RP) :: G11_, G12_, G22_
    real(RP) :: Gnn_M, Gnn_P

    real(RP) :: tmp1

    real(RP) :: gamm, rgamm, PRES0ovRdry, rP0

    integer :: fs, fe
    integer, parameter :: IN = 1
    integer, parameter :: EX = 2
    !------------------------------------------------------------------------

    ! Only the vertical faces are treated: in the vertical implicit part, a horizontal face
    ! is connected to itself (vmapP = vmapM) and nz = 0 there, so that its flux is zero.
    ! The entries of the horizontal faces in del_flux are not set (they are ignored by LiftV).
    fs = elem%Nfp_h * elem%Nfaces_h + 1
    fe = elem%NfpTot

    gamm  = CpDry / CvDry
    rgamm = CvDry / CpDry
    PRES0ovRdry = PRES00 / Rdry
    rP0 = 1.0_RP / PRES00
    
    !$omp parallel private( ke, ke2D, fp, iM, iP,                        &
    !$omp MOMX0, MOMY0, DRHOT0, wt0, rdens0, pres0,                      &
    !$omp CPtot_ov_CVtot, Rtot_, rhot_hyd,                               &
    !$omp Gsqrt_, GsqrtV_, RGsqrtV, G11_, G12_, G22_, G13_, G23_, rgam2, &
    !$omp Gxz_, Gyz_, Gnn_M, Gnn_P,                                      &
    !$omp tmp1 )  

    !$omp do
    do ke=lmesh%NeS, lmesh%NeE
      ke2D = lmesh%EMap3Dto2D(ke)
      iM(:) = vmapM(:,ke); iP(:) = vmapP(:,ke)

      if ( cal_alph ) then
      alph(1:fs-1,ke) = 0.0_RP
      Gsqrt_(fs:fe,IN) = Gsqrt(iM(fs:fe))
      Gsqrt_(fs:fe,EX) = Gsqrt(iP(fs:fe))

      rgam2(fs:fe,IN) = 1.0_RP / gam(iM(fs:fe))**2
      rgam2(fs:fe,EX) = 1.0_RP / gam(iP(fs:fe))**2
      GsqrtV_(fs:fe,IN) = GsqrtV(iM(fs:fe))
      GsqrtV_(fs:fe,EX) = GsqrtV(iP(fs:fe))
      RGsqrtV(fs:fe,:) = 1.0_RP / GsqrtV_(fs:fe,:)      

      G13_(fs:fe,IN) = G13(iM(fs:fe))
      G13_(fs:fe,EX) = G13(iP(fs:fe))
      G23_(fs:fe,IN) = G23(iM(fs:fe))
      G23_(fs:fe,EX) = G23(iP(fs:fe))

      MOMX0(fs:fe,IN) = PVARS0_(iM(fs:fe),MOMX_VID)
      MOMX0(fs:fe,EX) = PVARS0_(iP(fs:fe),MOMX_VID)
      MOMY0(fs:fe,IN) = PVARS0_(iM(fs:fe),MOMY_VID)
      MOMY0(fs:fe,EX) = PVARS0_(iP(fs:fe),MOMY_VID)
      DRHOT0(fs:fe,IN) = PVARS0_(iM(fs:fe),RHOT_VID)
      DRHOT0(fs:fe,EX) = PVARS0_(iP(fs:fe),RHOT_VID)
      
      Rtot_(fs:fe,IN) = Rtot(iM(fs:fe))
      Rtot_(fs:fe,EX) = Rtot(iP(fs:fe))
      CPtot_ov_CVtot(fs:fe,IN) = CPtot(iM(fs:fe)) / CVtot(iM(fs:fe))
      CPtot_ov_CVtot(fs:fe,EX) = CPtot(iP(fs:fe)) / CVtot(iP(fs:fe))

      !-
      rdens0(fs:fe,IN) = 1.0_RP / ( DENS_hyd(iM(fs:fe)) + PVARS0_(iM(fs:fe),DENS_VID) )
      rdens0(fs:fe,EX) = 1.0_RP / ( DENS_hyd(iP(fs:fe)) + PVARS0_(iP(fs:fe),DENS_VID) )

      wt0(fs:fe,IN) = ( PVARS0_(iM(fs:fe),MOMZ_VID) * RGsqrtV(fs:fe,IN) + G13_(fs:fe,IN) * MOMX0(fs:fe,IN)  &
                                                            + G23_(fs:fe,IN) * MOMY0(fs:fe,IN)  ) * rdens0(fs:fe,IN)     
      wt0(fs:fe,EX) = ( PVARS0_(iP(fs:fe),MOMZ_VID) * RGsqrtV(fs:fe,EX) + G13_(fs:fe,EX) * MOMX0(fs:fe,EX)  &
                                                            + G23_(fs:fe,EX) * MOMY0(fs:fe,EX)  ) * rdens0(fs:fe,EX)
      
      rhot_hyd(fs:fe,IN) = THERM_hyd(iM(fs:fe))
      rhot_hyd(fs:fe,EX) = THERM_hyd(iP(fs:fe))
      pres0(fs:fe,:) = PRES00 * ( Rtot_(fs:fe,:) * rP0 * ( rhot_hyd(fs:fe,:) + DRHOT0(fs:fe,:) ) )**CPtot_ov_CVtot(fs:fe,:)

      !-
      do fp=fs, fe
        G11_ = G11(iM2Dto3D(fp),ke2D);  G12_ = G12(iM2Dto3D(fp),ke2D);  G22_ = G22(iM2Dto3D(fp),ke2D)

        Gxz_(fp,IN) = rgam2(fp,IN) * ( G11_ * G13_(fp,IN) + G12_ * G23_(fp,IN) )
        Gxz_(fp,EX) = rgam2(fp,EX) * ( G11_ * G13_(fp,EX) + G12_ * G23_(fp,EX) )

        Gyz_(fp,IN) = rgam2(fp,IN) * ( G12_ * G13_(fp,IN) + G22_ * G23_(fp,IN) )
        Gyz_(fp,EX) = rgam2(fp,EX) * ( G12_ * G13_(fp,EX) + G22_ * G23_(fp,EX) )
      end do

      do fp=fs, fe
        Gnn_M = ( 1.0_RP * RGsqrtV(fp,IN)**2 + G13_(fp,IN) * Gxz_(fp,IN) + G23_(fp,IN) * Gyz_(fp,IN) ) * abs( nz(fp,ke) )
        Gnn_P = ( 1.0_RP * RGsqrtV(fp,EX)**2 + G13_(fp,EX) * Gxz_(fp,EX) + G23_(fp,EX) * Gyz_(fp,EX) ) * abs( nz(fp,ke) )

        alph(fp,ke) = nz(fp,ke)**2 * max( abs( wt0(fp,IN) ) + sqrt( Gnn_M * gamm * pres0(fp,IN) * rdens0(fp,IN) ), &
                                          abs( wt0(fp,EX) ) + sqrt( Gnn_P * gamm * pres0(fp,EX) * rdens0(fp,EX) )  )
      end do
      end if ! cal_alph

      !---- 
      do fp=fs, fe
        tmp1 = - 0.5_RP * lmesh%Fscale(fp,ke) * alph(fp,ke)
        del_flux(fp,1,ke) = tmp1 * ( PVARS_(iP(fp),MOMX_VID) - PVARS_(iM(fp),MOMX_VID) )
        del_flux(fp,2,ke) = tmp1 * ( PVARS_(iP(fp),MOMY_VID) - PVARS_(iM(fp),MOMY_VID) )                       
      end do
    end do
    !$omp end do
    !$omp end parallel

    return
  end subroutine vi_cal_del_flux_dyn_uv

!OCL SERIAL  
  subroutine vi_cal_del_flux_dyn( del_flux, alph,            & ! (out)
    PVARS_, PVARS0_,                                         & ! (in)
    DENS_hyd, PRES_hyd, THERM_hyd, Rtot, CPtot, CVtot,       & ! (in)
    Gsqrt, GsqrtH, gam, GsqrtV, G13, G23,                    & ! (in)
    nz, vmapM, vmapP, iM2Dto3D, lmesh, elem, lmesh2D, elem2D ) ! (in)

    implicit none

    class(LocalMesh3D), intent(in) :: lmesh
    class(ElementBase3D), intent(in) :: elem  
    class(LocalMesh2D), intent(in) :: lmesh2D
    class(ElementBase2D), intent(in) :: elem2D 
    real(RP), intent(out) ::  del_flux(elem%NfpTot,PRGVAR_NUM,lmesh%Ne)
    real(RP), intent(in) :: alph(elem%NfpTot,lmesh%Ne)
    real(RP), intent(in) ::  PVARS_ (elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in) ::  PVARS0_(elem%Np*lmesh%Ne,PRGVAR_NUM)
    real(RP), intent(in) ::  DENS_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  PRES_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  THERM_hyd(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  Rtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  CPtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  CVtot(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  Gsqrt(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GsqrtH(elem2D%Np,lmesh2D%Ne)
    real(RP), intent(in) :: gam(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  GsqrtV(elem%Np*lmesh%Ne)
    real(RP), intent(in) ::  G13(elem%Np*lmesh%NeA)
    real(RP), intent(in) ::  G23(elem%Np*lmesh%NeA)
    real(RP), intent(in) :: nz(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapM(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: vmapP(elem%NfpTot,lmesh%Ne)
    integer, intent(in) :: iM2Dto3D(elem%NfpTot)
    
    integer :: fp, ke, ke2D, ke_z, ke_xy
    integer :: iP(elem%NfpTot), iM(elem%NfpTot)
    real(RP) :: DDENS(elem%NfpTot,2)
    real(RP) :: MOMZ(elem%NfpTot,2)
    real(RP) :: MOMW(elem%NfpTot,2)
    real(RP) :: DRHOT(elem%NfpTot,2)
    real(RP) :: rhot_hyd(elem%NfpTot,2)
    real(RP) :: CPtot_ov_CVtot(elem%NfpTot,2)
    real(RP) :: Rtot_(elem%NfpTot,2)
    real(RP) :: pott(elem%NfpTot,2)
    real(RP) :: dpres(elem%NfpTot,2)
    real(RP) :: dens(elem%NfpTot,2)

    real(RP) :: Gsqrt_(elem%NfpTot,2)
    real(RP) :: GsqrtV_(elem%NfpTot,2)
    real(RP) :: rgam2(elem%NfpTot,2)
    real(RP) :: G13_(elem%NfpTot,2)
    real(RP) :: G23_(elem%NfpTot,2)

    real(RP) :: tmp1

    real(RP) :: rgamm, PRES0ovRdry, rP0

    integer :: fs, fe
    integer, parameter :: IN = 1
    integer, parameter :: EX = 2
    !------------------------------------------------------------------------

    ! Only the vertical faces are treated: in the vertical implicit part, a horizontal face
    ! is connected to itself (vmapP = vmapM) and nz = 0 there, so that its flux is zero.
    ! The entries of the horizontal faces in del_flux are not set (they are ignored by LiftV).
    fs = elem%Nfp_h * elem%Nfaces_h + 1
    fe = elem%NfpTot

    rgamm = CvDry / CpDry
    PRES0ovRdry = PRES00 / Rdry
    rP0 = 1.0_RP / PRES00
    
    !$omp parallel private( ke_z, ke_xy, ke, ke2D, fp, iM, iP, &
    !$omp DDENS, MOMZ, MOMW, DRHOT,                           &
    !$omp CPtot_ov_CVtot, Rtot_, rhot_hyd, pott, dpres, dens, &
    !$omp Gsqrt_, GsqrtV_, G13_, G23_, rgam2                  )  

    !$omp do collapse(2)
    do ke_z=1, lmesh%NeZ
    do ke_xy=1, lmesh%Ne2D
      ke = ke_xy + (ke_z-1)*lmesh%Ne2D
      ke2D = lmesh%EMap3Dto2D(ke)

      iM(:) = vmapM(:,ke); iP(:) = vmapP(:,ke)

      Gsqrt_(fs:fe,IN) = Gsqrt(iM(fs:fe))
      Gsqrt_(fs:fe,EX) = Gsqrt(iP(fs:fe))

      rgam2(fs:fe,IN) = 1.0_RP / gam(iM(fs:fe))**2
      rgam2(fs:fe,EX) = 1.0_RP / gam(iP(fs:fe))**2
      GsqrtV_(fs:fe,IN) = GsqrtV(iM(fs:fe))
      GsqrtV_(fs:fe,EX) = GsqrtV(iP(fs:fe))

      G13_(fs:fe,IN) = G13(iM(fs:fe))
      G13_(fs:fe,EX) = G13(iP(fs:fe))
      G23_(fs:fe,IN) = G23(iM(fs:fe))
      G23_(fs:fe,EX) = G23(iP(fs:fe))

      DDENS(fs:fe,IN) = PVARS_(iM(fs:fe),DENS_VID)
      DDENS(fs:fe,EX) = PVARS_(iP(fs:fe),DENS_VID)
      MOMZ(fs:fe,IN) = PVARS_(iM(fs:fe),MOMZ_VID)
      MOMZ(fs:fe,EX) = PVARS_(iP(fs:fe),MOMZ_VID)
      DRHOT(fs:fe,IN) = PVARS_(iM(fs:fe),RHOT_VID)
      DRHOT(fs:fe,EX) = PVARS_(iP(fs:fe),RHOT_VID)

      Rtot_(fs:fe,IN) = Rtot(iM(fs:fe))
      Rtot_(fs:fe,EX) = Rtot(iP(fs:fe))
      CPtot_ov_CVtot(fs:fe,IN) = CPtot(iM(fs:fe)) / CVtot(iM(fs:fe))
      CPtot_ov_CVtot(fs:fe,EX) = CPtot(iP(fs:fe)) / CVtot(iP(fs:fe))
      !-

      dens(fs:fe,IN) = DENS_hyd(iM(fs:fe)) + DDENS(fs:fe,IN)
      dens(fs:fe,EX) = DENS_hyd(iP(fs:fe)) + DDENS(fs:fe,EX)

      rhot_hyd(fs:fe,IN) = THERM_hyd(iM(fs:fe))
      rhot_hyd(fs:fe,EX) = THERM_hyd(iP(fs:fe))
      pott(fs:fe,:) = ( rhot_hyd(fs:fe,:) + DRHOT(fs:fe,:) ) / dens(fs:fe,:)

      dpres(fs:fe,:) = PRES00 * ( Rtot_(fs:fe,:) * rP0 * dens(fs:fe,:) * pott(fs:fe,:) )**CPtot_ov_CVtot(fs:fe,:)
      dpres(fs:fe,IN) = dpres(fs:fe,IN) - PRES_hyd(iM(fs:fe)) 
      dpres(fs:fe,EX) = dpres(fs:fe,EX) - PRES_hyd(iP(fs:fe)) 
      
      !-
      MOMW(fs:fe,IN) = MOMZ(fs:fe,IN) &
              + GsqrtV_(fs:fe,IN) * G13_(fs:fe,IN) * PVARS_(iM(fs:fe),MOMX_VID) &
              + GsqrtV_(fs:fe,IN) * G23_(fs:fe,IN) * PVARS_(iM(fs:fe),MOMY_VID)
      MOMW(fs:fe,EX) = MOMZ(fs:fe,EX) &
              + GsqrtV_(fs:fe,EX) * G13_(fs:fe,EX) * PVARS_(iP(fs:fe),MOMX_VID) &
              + GsqrtV_(fs:fe,EX) * G23_(fs:fe,EX) * PVARS_(iP(fs:fe),MOMY_VID)
      
      !----                  
                    
      if ( ke_z == 1 .or. ke_z == lmesh%NeZ) then
        do fp=fs, fe
          if ( iM(fp) == iP(fp) ) then
            MOMZ(fp,EX) = - MOMZ(fp,IN) &
                          - 2.0_RP * GsqrtV_(fp,IN) * (  G13_(fp,IN) * PVARS_(iM(fp),MOMX_VID) &
                                                       + G23_(fp,IN) * PVARS_(iM(fp),MOMY_VID) )          
            MOMW(fp,EX) = - MOMW(fp,IN)
          end if
        end do
      else
      end if

      do fp=fs, fe
        tmp1 = 0.5_RP * lmesh%Fscale(fp,ke)

        del_flux(fp,DENS_VID,ke) = tmp1 * ( &
                  + ( MOMW(fp,EX) - MOMW(fp,IN) ) * nz(fp,ke)    &
                  - alph(fp,ke) * ( DDENS(fp,EX) - DDENS(fp,IN) ) )
        
        
        del_flux(fp,MOMZ_VID,ke) = tmp1 * ( &
                  + ( dpres(fp,EX) - dpres(fp,IN) ) * nz(fp,ke) &                    
                  - alph(fp,ke) * ( MOMZ(fp,EX) - MOMZ(fp,IN) ) )
        
        del_flux(fp,RHOT_VID,ke) = tmp1 * ( &
                  + ( pott(fp,EX) * MOMW(fp,EX)  - pott(fp,IN) * MOMW(fp,IN) ) * nz(fp,ke) &
                  - alph(fp,ke) * ( DRHOT(fp,EX) - DRHOT(fp,IN) ) )
      end do
    end do
    end do
    !$omp end do
    !$omp end parallel

    return
  end subroutine vi_cal_del_flux_dyn
end module scale_atm_dyn_dgm_nonhydro3d_rhot_hevi_common_2

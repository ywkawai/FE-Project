!-------------------------------------------------------------------------------
!> module compare_microphysics_f
!!
!! @par Description
!!      bind(C) entry points to the cloud microphysics of the SCALE library and the sedimentation of
!!      FElib (Fortran) for compare_microphysics.cpp (C++ main program)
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

  !> The tendencies due to LSCOND, as calc_tendency_lscond and AtmosPhyMac_calc_tendency_core of
  !! mod_atmos_phy_mac (without the precipitation).
  subroutine lscond( np, ne, dt, DENS, PRES, Rtot, CVtot, CPtot, QTRC, RHOQ_t, RHOH ) &
      bind(C, name="felib_cmp_mp_f_lscond")
    use scale_const, only: PRE00 => CONST_PRE00
    use scale_atm_phy_mac_lscond, only: ATMOS_PHY_MAC_lscond_adjustment
    integer(c_int), value :: np, ne
    real(c_double), value :: dt
    real(c_double), intent(in), dimension(np,ne) :: DENS, PRES, Rtot, CVtot, CPtot
    real(c_double), intent(in) :: QTRC(np,ne,2)
    real(c_double), intent(out) :: RHOQ_t(np,ne,2), RHOH(np,ne)

    real(RP), dimension(np,ne) :: TEMP1, CPtot1, CVtot1, RHOE_t, CP_t, CV_t, EVAPORATE
    real(RP) :: QTRC1(np,ne,2)
    real(RP) :: dt_
    integer :: np_, ne_
    !--------------------------------------------------
    np_ = np; ne_ = ne; dt_ = dt
    TEMP1(:,:) = PRES(:,:) / ( DENS(:,:) * Rtot(:,:) )
    CPtot1(:,:) = CPtot(:,:)
    CVtot1(:,:) = CVtot(:,:)
    QTRC1(:,:,:) = QTRC(:,:,:)
    call ATMOS_PHY_MAC_lscond_adjustment( np_, 1, np_, ne_, 1, ne_, 1, 1, 1, DENS, PRES, dt_, &
      TEMP1, QTRC1, CPtot1, CVtot1, RHOE_t, EVAPORATE )

    RHOQ_t(:,:,1) = ( QTRC1(:,:,1) - QTRC(:,:,1) ) * DENS(:,:) / dt
    RHOQ_t(:,:,2) = ( QTRC1(:,:,2) - QTRC(:,:,2) ) * DENS(:,:) / dt
    CP_t(:,:) = ( CPtot1(:,:) - CPtot(:,:) ) / dt
    CV_t(:,:) = ( CVtot1(:,:) - CVtot(:,:) ) / dt
    RHOH(:,:) = RHOE_t(:,:) &
      - ( CP_t(:,:) + log( PRES(:,:) / PRE00 ) * ( CVtot(:,:) / CPtot(:,:) * CP_t(:,:) - CV_t(:,:) ) ) &
      * PRES(:,:) / Rtot(:,:)
  end subroutine lscond

  !> The sedimentation in nstep steps, or the removal of the condensate if nstep = 0, and the tendencies
  !! of the momentum, as
  !! AtmosPhyMp_calc_tendency_core of mod_atmos_phy_mp, on a mesh made here (one local mesh,
  !! [0,1] x [0,1] x [0,zmax]). RHOQ has nl tracers of the liquid water, then ni ones of the ice.
  !! state: DENS, CPtot, CVtot, RHOE [inout]; mom: MOMX, MOMY, MOMZ, and their tendencies in mom_t
  subroutine sedimentation( porder_h, porder_v, NeGX, NeGY, NeGZ, zmax, np, nea, ne, np2, ne2, nl, ni, nstep, dt, &
      GsqrtV, zlev, state, RHOQ, vterm, mom, mom_t, FLX_hydro, sflx )                                        &
      bind(C, name="felib_cmp_mp_f_sedimentation")
    use scale_element_hexahedral, only: HexahedralElement
    use scale_mesh_cubedom3d, only: MeshCubeDom3D
    use scale_localmesh_3d, only: LocalMesh3D
    use scale_sparsemat, only: SparseMat
    use scale_atm_phy_cloud_dgm_common, only: &
      atm_phy_cloud_dgm_common_sedimentation, atm_phy_cloud_dgm_common_sedimentation_momentum, &
      atm_phy_cloud_dgm_common_condensate_removal, atm_phy_cloud_dgm_common_condensate_removal_momentum
    use scale_element_line, only: LineElement
    integer(c_int), value :: porder_h, porder_v, NeGX, NeGY, NeGZ, np, nea, ne, np2, ne2, nl, ni, nstep
    real(c_double), value :: zmax, dt
    real(c_double), intent(in) :: GsqrtV(np,nea), zlev(np,ne)
    real(c_double), intent(inout) :: state(np,ne,4), RHOQ(np,ne,nl+ni)
    real(c_double), intent(in) :: vterm(np,ne,nl+ni), mom(np,ne,3)
    real(c_double), intent(out) :: mom_t(np,ne,3), FLX_hydro(np,ne), sflx(np2,ne2,3)

    type(HexahedralElement), target :: elem
    type(LineElement) :: elem1D
    type(MeshCubeDom3D), target :: mesh
    class(LocalMesh3D), pointer :: lm
    type(SparseMat) :: Dz, Lift
    real(RP) :: s(np,NeGZ,ne2,4), q(np,NeGZ,ne2,nl+ni), vt(np,NeGZ,ne2,nl+ni), m(np,NeGZ,ne2,3)
    real(RP) :: TEMP(np,NeGZ,ne2), flx(np,NeGZ,ne2), dens0(np,NeGZ,ne2)
    real(RP), allocatable :: sf(:,:,:), mt(:,:,:), nz(:,:,:), IntWeight(:,:)
    integer, allocatable :: vmapM(:,:), vmapP(:,:)
    real(RP) :: dt_, rnstep
    integer :: ke, ke2D, kz, step, qla, qia, qha
    !--------------------------------------------------
    call elem%Init( porder_h, porder_v, .true. )
    call mesh%Init( NeGX, NeGY, NeGZ, 0.0_RP, 1.0_RP, 0.0_RP, 1.0_RP, 0.0_RP, zmax, &
      .true., .true., .false., elem, 1, 1, 1, nproc=1, myrank=0 )
    call mesh%Generate()
    lm => mesh%lcmesh_list(1)
    lm%Gsqrt(:,:) = GsqrtV(:,:) ! only on the host, where the sedimentation works
    lm%zlev(:,1:ne) = zlev(:,:)
    call Dz%Init( elem%Dx3, storage_format='ELL' )
    call Lift%Init( elem%Lift, storage_format='ELL' )
    allocate( vmapM(elem%NfpTot,NeGZ), vmapP(elem%NfpTot,NeGZ), IntWeight(elem%Nfaces,elem%NfpTot) )
    allocate( nz(elem%NfpTot,NeGZ,ne2), sf(np2,lm%Ne2DA,3), mt(np,lm%NeA,3) )
    call lm%GetVmapZ1D( vmapM, vmapP )
    call elem%Generate_FaceIntweight( IntWeight )

    do ke2D=1, ne2
    do kz=1, NeGZ
      ke = ke2D + (kz-1)*ne2
      s (:,kz,ke2D,:) = state(:,ke,:)
      q (:,kz,ke2D,:) = RHOQ (:,ke,:)
      vt(:,kz,ke2D,:) = vterm(:,ke,:)
      m (:,kz,ke2D,:) = mom  (:,ke,:)
      nz(:,kz,ke2D) = lm%normal_fn(:,ke,3)
    end do
    end do
    dens0(:,:,:) = s(:,:,:,1)
    TEMP(:,:,:) = s(:,:,:,4) / ( s(:,:,:,1) * s(:,:,:,3) )
    flx = 0.0_RP; sf = 0.0_RP
    qla = nl; qia = ni; qha = nl + ni
    if ( nstep == 0 ) then
      call elem1D%Init( porder_v, .true. )
      dt_ = dt
      call atm_phy_cloud_dgm_common_condensate_removal( &
        s(:,:,:,1), q, s(:,:,:,2), s(:,:,:,3), s(:,:,:,4), sf(:,:,1), sf(:,:,2), sf(:,:,3), &
        TEMP, dt_, qha, qla, qia, 1, lm, elem, elem1D )
      call atm_phy_cloud_dgm_common_condensate_removal_momentum( mt(:,:,1), mt(:,:,2), mt(:,:,3), &
        dens0, m(:,:,:,1), m(:,:,:,2), m(:,:,:,3), s(:,:,:,1), 1.0_RP / dt_, lm, elem )
      call elem1D%Final()
    end if
    rnstep = 1.0_RP / real(max(nstep,1),kind=RP); dt_ = dt * rnstep
    do step=1, nstep
      call atm_phy_cloud_dgm_common_sedimentation( &
        s(:,:,:,1), q, s(:,:,:,2), s(:,:,:,3), s(:,:,:,4), flx, sf(:,:,1), sf(:,:,2), sf(:,:,3), &
        TEMP, vt, dt_, rnstep, Dz, Lift, nz, vmapM, vmapP, IntWeight, qha, qla, qia, lm, elem )
      TEMP(:,:,:) = s(:,:,:,4) / ( s(:,:,:,1) * s(:,:,:,3) )
    end do
    if ( nstep > 0 ) call atm_phy_cloud_dgm_common_sedimentation_momentum( mt(:,:,1), mt(:,:,2), mt(:,:,3), &
      dens0, m(:,:,:,1), m(:,:,:,2), m(:,:,:,3), flx, Dz, Lift, nz, vmapM, vmapP, lm, elem )

    do ke2D=1, ne2
    do kz=1, NeGZ
      ke = ke2D + (kz-1)*ne2
      state(:,ke,:) = s(:,kz,ke2D,:)
      RHOQ (:,ke,:) = q(:,kz,ke2D,:)
      FLX_hydro(:,ke) = flx(:,kz,ke2D)
    end do
    end do
    mom_t(:,:,:) = mt(:,1:ne,:)
    sflx(:,:,:) = sf(:,1:ne2,:)
    call Dz%Final(); call Lift%Final()
    call mesh%Final()
    call elem%Final()
  end subroutine sedimentation

  !> The terminal velocities of KESSLER in a column.
  subroutine kessler_vterm( ka, DENS, RHOQ, REF_DENS, vterm ) bind(C, name="felib_cmp_mp_f_kessler_vterm")
    use scale_atmos_phy_mp_kessler, only: ATMOS_PHY_MP_kessler_terminal_velocity
    integer(c_int), value :: ka
    real(c_double), intent(in) :: DENS(ka), RHOQ(ka,2), REF_DENS(ka)
    real(c_double), intent(out) :: vterm(ka,2)

    integer :: ka_
    !--------------------------------------------------
    ka_ = ka
    call ATMOS_PHY_MP_kessler_terminal_velocity( ka_, 1, ka_, DENS, RHOQ, REF_DENS, vterm )
  end subroutine kessler_vterm

  !> Forget the registered tracers, to register those of another scheme.
  subroutine reset_tracers() bind(C, name="felib_cmp_mp_f_reset_tracers")
    use scale_tracer, only: TRACER_finalize
    use scale_atmos_hydrometeor, only: ATMOS_HYDROMETEOR_finalize, ATMOS_HYDROMETEOR_setup
    !--------------------------------------------------
    call TRACER_finalize
    call ATMOS_HYDROMETEOR_finalize
    call ATMOS_HYDROMETEOR_setup
  end subroutine reset_tracers

  !> The tendencies due to TOMITA08, as calc_tendency_Tomita08 and AtmosPhyMp_calc_tendency_core of
  !! mod_atmos_phy_mp (without the precipitation): the columns are made from the nodes, and the arrays are only on
  !! the host. The scheme is finalized, so that it can be set up for other sizes.
  subroutine tomita08( np2, nv, nez, ne2, dt, DENS, PRES, Rtot, CVtot, CPtot, QTRC, RHOQ_t, RHOH, EVAPORATE ) &
      bind(C, name="felib_cmp_mp_f_tomita08")
    use scale_const, only: PRE00 => CONST_PRE00, UNDEF => CONST_UNDEF
    use scale_atmos_phy_mp_tomita08, only: &
      ATMOS_PHY_MP_tomita08_setup, ATMOS_PHY_MP_tomita08_adjustment, ATMOS_PHY_MP_tomita08_finalize
    integer(c_int), value :: np2, nv, nez, ne2
    real(c_double), value :: dt
    real(c_double), intent(in), dimension(np2,nv,ne2,nez) :: DENS, PRES, Rtot, CVtot, CPtot
    real(c_double), intent(in) :: QTRC(np2,nv,ne2,nez,6)
    real(c_double), intent(out) :: RHOQ_t(np2,nv,ne2,nez,6)
    real(c_double), intent(out), dimension(np2,nv,ne2,nez) :: RHOH, EVAPORATE

    real(RP), dimension(nv,nez,np2,ne2) :: DENS_z, PRES_z, CCN_z, TEMP_z, CPtot_z, CVtot_z, RHOE_t_z, EVAP_z
    real(RP) :: QTRC_z(nv,nez,np2,ne2,6)
    real(RP), dimension(np2) :: CP_t, CV_t
    real(DP) :: dt_
    integer :: ka, ia, ja, k, kz, h, ke2D, iq
    !--------------------------------------------------
    ka = nv * nez; ia = np2; ja = ne2; dt_ = dt
    CCN_z(:,:,:,:) = UNDEF
    do ke2D=1, ne2
    do h=1, np2
    do kz=1, nez
      DENS_z (:,kz,h,ke2D) = DENS (h,:,ke2D,kz)
      PRES_z (:,kz,h,ke2D) = PRES (h,:,ke2D,kz)
      TEMP_z (:,kz,h,ke2D) = PRES (h,:,ke2D,kz) / ( DENS(h,:,ke2D,kz) * Rtot(h,:,ke2D,kz) )
      CPtot_z(:,kz,h,ke2D) = CPtot(h,:,ke2D,kz)
      CVtot_z(:,kz,h,ke2D) = CVtot(h,:,ke2D,kz)
      QTRC_z(:,kz,h,ke2D,:) = QTRC(h,:,ke2D,kz,:)
    end do
    end do
    end do
    call ATMOS_PHY_MP_tomita08_setup( ka, 1, ka, ia, 1, ia, ja, 1, ja )
    call ATMOS_PHY_MP_tomita08_adjustment( ka, 1, ka, ia, 1, ia, ja, 1, ja, DENS_z, PRES_z, CCN_z, dt_, &
      TEMP_z, QTRC_z, CPtot_z, CVtot_z, RHOE_t_z, EVAP_z )
    call ATMOS_PHY_MP_tomita08_finalize

    do kz=1, nez
    do ke2D=1, ne2
    do k=1, nv
      do iq=1, 6
        RHOQ_t(:,k,ke2D,kz,iq) = ( QTRC_z(k,kz,:,ke2D,iq) - QTRC(:,k,ke2D,kz,iq) ) * DENS(:,k,ke2D,kz) / dt
      end do
      CP_t(:) = ( CPtot_z(k,kz,:,ke2D) - CPtot(:,k,ke2D,kz) ) / dt
      CV_t(:) = ( CVtot_z(k,kz,:,ke2D) - CVtot(:,k,ke2D,kz) ) / dt
      RHOH(:,k,ke2D,kz) = RHOE_t_z(k,kz,:,ke2D) &
        - ( CP_t(:) + log( PRES(:,k,ke2D,kz) / PRE00 ) &
                    * ( CVtot(:,k,ke2D,kz) / CPtot(:,k,ke2D,kz) * CP_t(:) - CV_t(:) ) ) &
        * PRES(:,k,ke2D,kz) / Rtot(:,k,ke2D,kz)
      EVAPORATE(:,k,ke2D,kz) = EVAP_z(k,kz,:,ke2D)
    end do
    end do
    end do
  end subroutine tomita08

  !> The terminal velocities of TOMITA08 in a column. The scheme must be set up.
  subroutine tomita08_vterm( ka, DENS, TEMP, RHOQ, vterm ) bind(C, name="felib_cmp_mp_f_tomita08_vterm")
    use scale_atmos_phy_mp_tomita08, only: ATMOS_PHY_MP_tomita08_terminal_velocity
    integer(c_int), value :: ka
    real(c_double), intent(in) :: DENS(ka), TEMP(ka), RHOQ(ka,5)
    real(c_double), intent(inout) :: vterm(ka,5)

    integer :: ka_
    !--------------------------------------------------
    ka_ = ka
    call ATMOS_PHY_MP_tomita08_terminal_velocity( ka_, 1, ka_, DENS, TEMP, RHOQ, vterm )
  end subroutine tomita08_vterm

end module compare_microphysics_f

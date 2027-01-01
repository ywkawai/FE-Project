!-------------------------------------------------------------------------------
!> module compare_moist_thermodyn_f
!!
!! @par Description
!!      bind(C) entry points to the SCALE library and FElib (Fortran) for
!!      compare_moist_thermodyn.cpp (C++ main program)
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
      ATMOS_HYDROMETEOR_dry, I_QV, CV_VAPOR, CP_VAPOR, CV_WATER, CP_WATER, CV_ICE, CP_ICE, LHV, LHF
    integer(c_int), intent(out) :: dry, iqv
    real(c_double), intent(out) :: tbl(8)
    !--------------------------------------------------
    dry = merge( 1_c_int, 0_c_int, ATMOS_HYDROMETEOR_dry )
    iqv = int( I_QV, c_int )
    tbl(:) = (/ CV_VAPOR, CP_VAPOR, CV_WATER, CP_WATER, LHV, CV_ICE, CP_ICE, LHF /)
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

  !> The surface fluxes at a node, with the parameters of the configuration file.
  !! in: U, V, TEMP, DENS, SFC_TEMP, QV, SFC_PRES; out: MU, MV, SH, LH, QV
  subroutine sf_flux( simple, in, out ) bind(C, name="felib_cmp_moist_f_sf_flux")
    use scale_atmos_phy_sf_const, only: ATMOS_PHY_SF_const_setup, ATMOS_PHY_SF_const_flux
    use scale_atm_phy_sf_bulk_simple, only: ATMOS_PHY_SF_simple_setup, ATMOS_PHY_SF_simple_flux
    integer(c_int), value :: simple
    real(c_double), intent(in) :: in(7)
    real(c_double), intent(out) :: out(5)

    logical, save :: initialized = .false.
    real(RP), dimension(1,1) :: w, u, v, temp, dens, sfc_temp, qv, pres, z1, mw, mu, mv, sh, lh, fqv, u10, v10
    !--------------------------------------------------
    if ( .not. initialized ) then
      call ATMOS_PHY_SF_const_setup
      call ATMOS_PHY_SF_simple_setup
      initialized = .true.
    end if
    w = 0.0_RP; z1 = 10.0_RP
    u = in(1); v = in(2); temp = in(3); dens = in(4); sfc_temp = in(5); qv = in(6); pres = in(7)
    if ( simple /= 0 ) then
      call ATMOS_PHY_SF_simple_flux( 1, 1, 1, 1, 1, 1, w, u, v, temp, pres, qv, dens, sfc_temp, pres, z1, &
        mw, mu, mv, sh, lh, fqv, u10, v10 )
    else
      call ATMOS_PHY_SF_const_flux( 1, 1, 1, 1, 1, 1, w, u, v, sfc_temp, z1, dens, &
        mw, mu, mv, sh, lh, fqv, u10, v10 )
    end if
    out(:) = (/ mu(1,1), mv(1,1), sh(1,1), lh(1,1), fqv(1,1) /)
  end subroutine sf_flux

  !> hydrostatic_build_rho_XYZ, on a mesh made here (one local mesh, [0,1] x [0,1] x [0,zmax]).
  subroutine build_rho( porder_h, porder_v, NeGX, NeGY, NeGZ, zmax, np, nea, np2, ne2a, moist, with_sfc, &
      GsqrtV, zlev, DENS_hyd, PRES_hyd, PT, Rtot, CPtot_ov_CVtot, SFC_PRES, DDENS )                    &
      bind(C, name="felib_cmp_moist_f_build_rho")
    use scale_element_hexahedral, only: HexahedralElement
    use scale_mesh_cubedom3d, only: MeshCubeDom3D
    use scale_localmesh_3d, only: LocalMesh3D
    use scale_atm_dyn_dgm_hydrostatic, only: hydrostatic_build_rho_XYZ
    integer(c_int), value :: porder_h, porder_v, NeGX, NeGY, NeGZ, np, nea, np2, ne2a, moist, with_sfc
    real(c_double), value :: zmax
    real(c_double), intent(in), dimension(np,nea) :: GsqrtV, zlev, DENS_hyd, PRES_hyd, PT, Rtot, CPtot_ov_CVtot
    real(c_double), intent(in) :: SFC_PRES(np2,ne2a)
    real(c_double), intent(out) :: DDENS(np,nea)

    type(HexahedralElement), target :: elem
    type(MeshCubeDom3D), target :: mesh
    class(LocalMesh3D), pointer :: lm
    real(RP), dimension(np,NeGZ,NeGX,NeGY) :: PT_z, Rtot_z, gam_z
    real(RP), allocatable :: sfc(:,:)  ! absent as an actual argument if it is not allocated
    integer :: ke, kx, ky, kz
    !--------------------------------------------------
    call elem%Init( porder_h, porder_v, .true. )
    call mesh%Init( NeGX, NeGY, NeGZ, 0.0_RP, 1.0_RP, 0.0_RP, 1.0_RP, 0.0_RP, zmax, &
      .false., .false., .false., elem, 1, 1, 1, nproc=1, myrank=0 )
    call mesh%Generate()
    ! set only on the host, where hydrostatic_build_rho_XYZ works (not by Set_geometric_with_vcoord)
    lm => mesh%lcmesh_list(1)
    lm%Gsqrt(:,:) = GsqrtV(:,:)
    lm%zlev(:,lm%NeS:lm%NeE) = zlev(:,lm%NeS:lm%NeE)
    do ky=1, NeGY
    do kx=1, NeGX
    do kz=1, NeGZ
      ke = kx + (ky-1)*NeGX + (kz-1)*NeGX*NeGY
      PT_z  (:,kz,kx,ky) = PT(:,ke)
      Rtot_z(:,kz,kx,ky) = Rtot(:,ke)
      gam_z (:,kz,kx,ky) = CPtot_ov_CVtot(:,ke)
    end do
    end do
    end do
    if ( with_sfc /= 0 ) allocate( sfc, source=SFC_PRES )
    if ( moist /= 0 ) then
      call hydrostatic_build_rho_XYZ( DDENS, DENS_hyd, PRES_hyd, PT_z, Rtot_z, gam_z, &
        lm%pos_en(:,:,1), lm%pos_en(:,:,2), lm%pos_en(:,:,3), lm, elem, sfc )
    else
      call hydrostatic_build_rho_XYZ( DDENS, DENS_hyd, PRES_hyd, PT_z,                &
        lm%pos_en(:,:,1), lm%pos_en(:,:,2), lm%pos_en(:,:,3), lm, elem, sfc )
    end if
    call mesh%Final()
    call elem%Final()
  end subroutine build_rho

end module compare_moist_thermodyn_f

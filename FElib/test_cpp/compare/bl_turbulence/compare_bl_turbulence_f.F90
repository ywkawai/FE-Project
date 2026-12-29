!-------------------------------------------------------------------------------
!> module compare_bl_turbulence_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_bl_turbulence.cpp (C++ main program),
!!      which compares the boundary layer turbulence on the regional and global domains:
!!
!!        felib_cmp_bl_f_init        HexahedralElement, MeshCubeDom3D (one process, nlocal local meshes
!!                                   along x) or, for RPlanet > 0, MeshCubedSphereDom3D, and
!!                                   atm_phy_bl_dgm_mynn_lv2_Init
!!        felib_cmp_bl_f_set_vcoord  Set_geometric_with_vcoord of the mesh
!!        felib_cmp_bl_f_coef        atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef on a local mesh
!!        felib_cmp_bl_f_tend        atm_phy_bl_dgm_common_calc_tendency on a local mesh; the tracers are
!!                                   those registered to scale_tracer
!!        felib_cmp_bl_f_final
!!
!!      lcdomID is 0-based (as in C++).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_bl_turbulence_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_sparsemat, only: SparseMat
  use scale_tracer, only: QA
  use scale_element_line, only: LineElement
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_localmeshfield_base, only: LocalMeshField3D, LocalMeshFieldBaseList
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_atm_phy_bl_dgm_mynn_lv2, only: &
    atm_phy_bl_dgm_mynn_lv2_Init, atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef
  use scale_atm_phy_bl_dgm_common, only: &
    atm_phy_bl_dgm_common_calc_tendency
  implicit none
  private

  type(HexahedralElement), target, save :: elem
  ! allocatable: made again for each case (see compare_bnd_modalfilter_f.F90)
  type(MeshCubeDom3D), allocatable, target, save :: mesh_r         ! one of the two is allocated
  type(MeshCubedSphereDom3D), allocatable, target, save :: mesh_g
  type(SparseMat), save :: Dx, Dy, Dz, Lift

contains

  subroutine felib_cmp_bl_f_init( porder_h, porder_v, NeGX, NeGY, NeGZ, xmax, ymax, zmax, nlocal, &
      RPlanet, lumped, ok ) bind(C, name="felib_cmp_bl_f_init")
    integer(c_int), value :: porder_h, porder_v, NeGX, NeGY, NeGZ, nlocal, lumped
    real(c_double), value :: xmax, ymax, zmax, RPlanet
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return

    call elem%Init( porder_h, porder_v, lumped == 1 )
    call Dx%Init( elem%Dx1 )
    call Dy%Init( elem%Dx2 )
    call Dz%Init( elem%Dx3 )
    call Lift%Init( elem%Lift )

    if ( RPlanet > 0.0_RP ) then
      allocate( mesh_g )
      call mesh_g%Init( NeGX, NeGY, NeGZ, RPlanet, 0.0_RP, zmax, elem, nlocal, nproc=1, myrank=0, shallow_approx=.true. )
      call mesh_g%Generate()
      call atm_phy_bl_dgm_mynn_lv2_Init( mesh_g )
    else
      allocate( mesh_r )
      call mesh_r%Init( NeGX, NeGY, NeGZ, 0.0_RP, xmax, 0.0_RP, ymax, 0.0_RP, zmax, &
        .true., .true., .false., elem, nlocal, nlocal, 1, nproc=1, myrank=0 )
      call mesh_r%Generate()
      call atm_phy_bl_dgm_mynn_lv2_Init( mesh_r )
    end if
    ok = 1
    return
  end subroutine felib_cmp_bl_f_init

  subroutine felib_cmp_bl_f_final() bind(C, name="felib_cmp_bl_f_final")
    if ( allocated(mesh_g) ) then
      call mesh_g%Final()
      deallocate( mesh_g )
    else
      call mesh_r%Final()
      deallocate( mesh_r )
    end if
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    return
  end subroutine felib_cmp_bl_f_final

  subroutine felib_cmp_bl_f_set_vcoord( lcdomID, Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_bl_f_set_vcoord")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    if ( allocated(mesh_g) ) then
      call mesh_g%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    else
      call mesh_r%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    end if
    return
  end subroutine felib_cmp_bl_f_set_vcoord

  subroutine felib_cmp_bl_f_coef( lcdomID, Np, Ne, NeA, DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot, Nu, Kh, TKE ) &
      bind(C, name="felib_cmp_bl_f_coef")
    integer(c_int), value :: lcdomID, Np, Ne, NeA
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, DENS_hyd, PT, Rtot
    real(c_double), intent(out), dimension(Np,Ne) :: Nu, Kh, TKE

    type(LocalMesh3D), pointer :: lmesh
    real(RP), allocatable, dimension(:,:) :: NuA, KhA, TKEA, zero
    logical, allocatable :: is_bound(:,:)
    !-------------------------------------------------------
    call get_lcmesh( lcdomID, lmesh )
    allocate( NuA(Np,NeA), KhA(Np,NeA), TKEA(Np,NeA), zero(Np,NeA), is_bound(elem%NfpTot,Ne) )
    zero(:,:) = 0.0_RP; is_bound(:,:) = .false.   ! no effect on the results
    call atm_phy_bl_dgm_mynn_lv2_cal_VViscDiffCoef( NuA, KhA, TKEA, &
      DDENS, MOMX, MOMY, zero, zero, DENS_hyd, zero, Rtot, zero, PT, Dz, Lift, lmesh, elem, is_bound )
    Nu(:,:) = NuA(:,1:Ne); Kh(:,:) = KhA(:,1:Ne); TKE(:,:) = TKEA(:,1:Ne)
    return
  end subroutine felib_cmp_bl_f_coef

  subroutine felib_cmp_bl_f_tend( lcdomID, Np, Ne, NeA, NQ, DDENS, MOMX, MOMY, PT, DENS_hyd, QTRC, Nu, Kh, &
      C_IP, dt, use_delta_form, RHOU_t, RHOV_t, RHOT_t, RHOQ_t ) bind(C, name="felib_cmp_bl_f_tend")
    integer(c_int), value :: lcdomID, Np, Ne, NeA, NQ, use_delta_form
    real(c_double), intent(in), dimension(Np,NeA) :: DDENS, MOMX, MOMY, PT, DENS_hyd, Nu, Kh
    real(c_double), intent(in) :: QTRC(Np,NeA,NQ)
    real(c_double), value :: C_IP, dt
    real(c_double), intent(out), dimension(Np,Ne) :: RHOU_t, RHOV_t, RHOT_t
    real(c_double), intent(out) :: RHOQ_t(Np,Ne,NQ)

    type(LocalMesh3D), pointer :: lmesh
    type(LineElement) :: elem1D
    type(ElementOperationGeneral) :: op
    type(LocalMeshField3D), target :: q(NQ), qt(NQ)
    type(LocalMeshFieldBaseList) :: q_list(QA), qt_list(QA)
    real(RP), allocatable, dimension(:,:) :: tu, tv, tt, zero
    integer, allocatable, dimension(:,:) :: vmapM, vmapP
    integer :: iq
    !-------------------------------------------------------
    if ( NQ /= QA ) stop 'felib_cmp_bl_f_tend: NQ /= QA'
    call get_lcmesh( lcdomID, lmesh )
    allocate( tu(Np,NeA), tv(Np,NeA), tt(Np,NeA), zero(Np,NeA) )
    allocate( vmapM(elem%NfpTot,Ne), vmapP(elem%NfpTot,Ne) )
    zero(:,:) = 0.0_RP   ! no effect on the results
    call lmesh%GetVmapZ3D( vmapM, vmapP )
    call elem1D%Init( elem%PolyOrder_v, .false. )
    call op%Init( elem, Dx, Dy, Dz, Lift )
    do iq=1, QA
      call q (iq)%Init( lmesh ); q(iq)%val(:,:) = QTRC(:,:,iq); q_list(iq)%ptr => q(iq)
      call qt(iq)%Init( lmesh ); qt_list(iq)%ptr => qt(iq)
    end do
    call atm_phy_bl_dgm_common_calc_tendency( tu, tv, tt, qt_list, &
      DDENS, MOMX, MOMY, zero, q_list, PT, DENS_hyd, zero, Nu, Kh, op, C_IP, dt, lmesh, elem, elem1D, &
      vmapM == vmapP, use_delta_form == 1 )
    RHOU_t(:,:) = tu(:,1:Ne); RHOV_t(:,:) = tv(:,1:Ne); RHOT_t(:,:) = tt(:,1:Ne)
    do iq=1, QA
      RHOQ_t(:,:,iq) = qt(iq)%val(:,1:Ne)
      call q(iq)%Final(); call qt(iq)%Final()
    end do
    call op%Final()
    call elem1D%Final()
    return
  end subroutine felib_cmp_bl_f_tend

!- private ------

  subroutine get_lcmesh( lcdomID, lmesh )
    integer, intent(in) :: lcdomID
    type(LocalMesh3D), pointer, intent(out) :: lmesh
    if ( allocated(mesh_g) ) then
      lmesh => mesh_g%lcmesh_list(lcdomID+1)
    else
      lmesh => mesh_r%lcmesh_list(lcdomID+1)
    end if
    return
  end subroutine get_lcmesh

end module compare_bl_turbulence_f

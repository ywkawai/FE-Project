!-------------------------------------------------------------------------------
!> module compare_radiation_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_radiation.cpp (C++ main program),
!!      which compares the radiation on the regional and global domains:
!!
!!        felib_cmp_rd_f_init        HexahedralElement, MeshCubeDom3D (one process, nlocal local meshes
!!                                   along x) or, for RPlanet > 0, MeshCubedSphereDom3D, and the
!!                                   element operation (tensorprod /= 0: ElementOperationTensorProd3D)
!!        felib_cmp_rd_f_set_vcoord  Set_geometric_with_vcoord of the mesh
!!        felib_cmp_rd_f_solarins    atm_phy_rd_solarins_simple_setup and _get at the latitudes of the 2D
!!                                   local mesh, which are also returned
!!        felib_cmp_rd_f_flux        AtmPhyRadSimple (Init, calculate_rad_flux) and
!!                                   ATM_PHY_RD_DGM_calc_heating on a local mesh
!!        felib_cmp_rd_f_final
!!
!!      nml is the namelist to be read, whose lines are separated by '|'. lcdomID is 0-based (as in C++).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_radiation_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io, only: IO_FID_CONF
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_localmesh_3d, only: LocalMesh3D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_atmos_phy_rd_common, only: I_up, I_dn, I_LW, I_SW
  use scale_atm_phy_rd_dgm_simple, only: AtmPhyRadSimple
  use scale_atm_phy_rd_dgm_common, only: ATM_PHY_RD_DGM_calc_heating
  use scale_atm_phy_rd_solarins_simple, only: &
    atm_phy_rd_solarins_simple_setup, atm_phy_rd_solarins_simple_get
  implicit none
  private

  type(HexahedralElement), target, save :: elem
  ! allocatable: made again for each case (see compare_bnd_modalfilter_f.F90)
  type(MeshCubeDom3D), allocatable, target, save :: mesh_r         ! one of the two is allocated
  type(MeshCubedSphereDom3D), allocatable, target, save :: mesh_g
  type(SparseMat), save :: Dx, Dy, Dz, Lift
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr_tp
  type(ElementOperationGeneral), allocatable, target, save :: optr_g
  class(ElementOperationBase3D), pointer, save :: optr => null()

contains

  subroutine felib_cmp_rd_f_init( porder_h, porder_v, NeGX, NeGY, NeGZ, xmax, ymax, zmax, nlocal, &
      RPlanet, tensorprod, ok ) bind(C, name="felib_cmp_rd_f_init")
    integer(c_int), value :: porder_h, porder_v, NeGX, NeGY, NeGZ, nlocal, tensorprod
    real(c_double), value :: xmax, ymax, zmax, RPlanet
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return

    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1 )
    call Dy%Init( elem%Dx2 )
    call Dz%Init( elem%Dx3 )
    call Lift%Init( elem%Lift )
    if ( tensorprod /= 0 ) then
      call ElementOperationTensorprod3D_create( elem, optr_tp )
      optr => optr_tp
    else
      allocate( optr_g )
      call optr_g%Init( elem, Dx, Dy, Dz, Lift )
      optr => optr_g
    end if

    if ( RPlanet > 0.0_RP ) then
      allocate( mesh_g )
      call mesh_g%Init( NeGX, NeGY, NeGZ, RPlanet, 0.0_RP, zmax, elem, nlocal, nproc=1, myrank=0, shallow_approx=.true. )
      call mesh_g%Generate()
    else
      allocate( mesh_r )
      call mesh_r%Init( NeGX, NeGY, NeGZ, 0.0_RP, xmax, 0.0_RP, ymax, 0.0_RP, zmax, &
        .true., .true., .false., elem, nlocal, nlocal, 1, nproc=1, myrank=0 )
      call mesh_r%Generate()
    end if
    ok = 1
    return
  end subroutine felib_cmp_rd_f_init

  subroutine felib_cmp_rd_f_final() bind(C, name="felib_cmp_rd_f_final")
    if ( allocated(mesh_g) ) then
      call mesh_g%Final()
      deallocate( mesh_g )
    else
      call mesh_r%Final()
      deallocate( mesh_r )
    end if
    call optr%Final()
    nullify( optr )
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    if ( allocated(optr_g) ) deallocate( optr_g )
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    return
  end subroutine felib_cmp_rd_f_final

  subroutine felib_cmp_rd_f_set_vcoord( lcdomID, Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_rd_f_set_vcoord")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    if ( allocated(mesh_g) ) then
      call mesh_g%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    else
      call mesh_r%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    end if
    return
  end subroutine felib_cmp_rd_f_set_vcoord

  subroutine felib_cmp_rd_f_solarins( lcdomID, Np2D, Ne2D, nml, lat, solins ) &
      bind(C, name="felib_cmp_rd_f_solarins")
    integer(c_int), value :: lcdomID, Np2D, Ne2D
    character(kind=c_char), intent(in) :: nml(*)
    real(c_double), intent(out) :: lat(Np2D,Ne2D), solins(Np2D,Ne2D)

    type(LocalMesh3D), pointer :: lmesh
    real(RP) :: cosSZA(Np2D)
    integer :: ke, fid_org
    !-------------------------------------------------------
    call get_lcmesh( lcdomID, lmesh )
    call open_nml( nml, fid_org )
    call atm_phy_rd_solarins_simple_setup()
    call close_nml( fid_org )
    lat(:,:) = lmesh%lcmesh2D%lat(:,1:Ne2D)
    do ke=1, Ne2D
      call atm_phy_rd_solarins_simple_get( solins(:,ke), cosSZA, lmesh%lcmesh2D%lat(:,ke), Np2D )
    end do
    return
  end subroutine felib_cmp_rd_f_solarins

  !> flux2d: the surface (1:4) and the top (5:8); LW_up, LW_dn, SW_up, SW_dn
  subroutine felib_cmp_rd_f_flux( lcdomID, Np, Ne, Nh, Nv, Ne2D, NeZ, nml, DDENS, DENS_hyd, PRES, Rtot, QV, &
      SOLINS, SFC_TEMP, SFC_ALB, FLX_net, RHOH, flux2d ) bind(C, name="felib_cmp_rd_f_flux")
    integer(c_int), value :: lcdomID, Np, Ne, Nh, Nv, Ne2D, NeZ
    character(kind=c_char), intent(in) :: nml(*)
    real(c_double), intent(in), dimension(Np,Ne) :: DDENS, DENS_hyd, PRES, Rtot, QV
    real(c_double), intent(in), dimension(Nh,Ne2D) :: SOLINS, SFC_TEMP, SFC_ALB
    real(c_double), intent(out) :: FLX_net(Np,Ne), RHOH(Np,Ne), flux2d(Nh,Ne2D,8)

    type(LocalMesh3D), pointer :: lmesh
    type(AtmPhyRadSimple) :: rd
    real(RP), allocatable :: flux(:,:,:,:), flux_top(:,:,:,:), sflx_up(:,:,:), sflx_dn(:,:,:)
    real(RP), allocatable, dimension(:,:) :: s, t, a, DDENSA, DENS_hydA, CVtot, RHOHA
    real(RP), allocatable, dimension(:,:,:,:) :: PRES_z, TEMP_z, DENS_z, QV_z
    integer :: h, v, k2, kz, p, ke, fid_org
    !-------------------------------------------------------
    call get_lcmesh( lcdomID, lmesh )
    call open_nml( nml, fid_org )
    call rd%Init()
    call close_nml( fid_org )

    allocate( flux(Np,Ne,2,2), flux_top(Nh,Ne2D,2,2), sflx_up(Nh,Ne2D,2), sflx_dn(Nh,Ne2D,2) )
    allocate( s(Nh,lmesh%lcmesh2D%NeA), t(Nh,lmesh%lcmesh2D%NeA), a(Nh,lmesh%lcmesh2D%NeA) )
    s(:,1:Ne2D) = SOLINS(:,:); t(:,1:Ne2D) = SFC_TEMP(:,:); a(:,1:Ne2D) = SFC_ALB(:,:)
    allocate( PRES_z(Nv,NeZ,Nh,Ne2D), TEMP_z(Nv,NeZ,Nh,Ne2D), DENS_z(Nv,NeZ,Nh,Ne2D), QV_z(Nv,NeZ,Nh,Ne2D) )
    do k2=1, Ne2D
    do h=1, Nh
    do kz=1, NeZ
    do v=1, Nv
      p = h + (v-1)*Nh; ke = k2 + (kz-1)*Ne2D
      PRES_z(v,kz,h,k2) = PRES(p,ke)
      DENS_z(v,kz,h,k2) = DENS_hyd(p,ke) + DDENS(p,ke)
      TEMP_z(v,kz,h,k2) = PRES(p,ke) / ( Rtot(p,ke) * DENS_z(v,kz,h,k2) )
      QV_z  (v,kz,h,k2) = QV(p,ke)
    end do
    end do
    end do
    end do
    call rd%calculate_rad_flux( flux, flux_top, sflx_up, sflx_dn, &
      s, PRES_z, TEMP_z, DENS_z, QV_z, t, a, lmesh, elem, lmesh%lcmesh2D, lmesh%lcmesh2D%refElem2D )
    call rd%Final()

    FLX_net(:,:) = flux(:,:,I_LW,I_up) - flux(:,:,I_LW,I_dn) + flux(:,:,I_SW,I_up) - flux(:,:,I_SW,I_dn)
    flux2d(:,:,1) = sflx_up(:,:,I_LW); flux2d(:,:,2) = sflx_dn(:,:,I_LW)
    flux2d(:,:,3) = sflx_up(:,:,I_SW); flux2d(:,:,4) = sflx_dn(:,:,I_SW)
    flux2d(:,:,5) = flux_top(:,:,I_LW,I_up); flux2d(:,:,6) = flux_top(:,:,I_LW,I_dn)
    flux2d(:,:,7) = flux_top(:,:,I_SW,I_up); flux2d(:,:,8) = flux_top(:,:,I_SW,I_dn)

    allocate( DDENSA(Np,lmesh%NeA), DENS_hydA(Np,lmesh%NeA), CVtot(Np,lmesh%NeA), RHOHA(Np,lmesh%NeA) )
    DDENSA(:,1:Ne) = DDENS(:,:); DENS_hydA(:,1:Ne) = DENS_hyd(:,:); CVtot(:,:) = 717.0_RP
    call ATM_PHY_RD_DGM_calc_heating( RHOHA, flux, DDENSA, DENS_hydA, CVtot, lmesh, elem, &
      lmesh%lcmesh2D%refElem2D, optr )
    RHOH(:,:) = RHOHA(:,1:Ne)
    return
  end subroutine felib_cmp_rd_f_flux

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

  !> Make IO_FID_CONF a scratch file with nml and the namelists of the original one
  subroutine open_nml( nml, fid_org )
    character(kind=c_char), intent(in) :: nml(*)
    integer, intent(out) :: fid_org
    character(len=1024) :: line
    integer :: i, fid, ierr
    !-------------------------------------------------------
    fid_org = IO_FID_CONF
    open( newunit=fid, status='scratch', form='formatted' )
    line = ''
    i = 1
    do while ( nml(i) /= c_null_char )
      if ( nml(i) == '|' ) then
        write(fid,'(A)') trim(line)
        line = ''
      else
        line(len_trim(line)+1:) = nml(i)
      end if
      i = i + 1
    end do
    rewind(fid_org)
    do
      read(fid_org,'(A)',iostat=ierr) line
      if ( ierr /= 0 ) exit
      write(fid,'(A)') trim(line)
    end do
    IO_FID_CONF = fid
    return
  end subroutine open_nml

  subroutine close_nml( fid_org )
    integer, intent(in) :: fid_org
    close( IO_FID_CONF )
    IO_FID_CONF = fid_org
    return
  end subroutine close_nml

end module compare_radiation_f

!-------------------------------------------------------------------------------
!> module compare_turbulence_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_turbulence.cpp (C++ main program),
!!      which compares the sub-grid scale turbulence schemes on the regional and global domains:
!!
!!        felib_cmp_tb_f_init        HexahedralElement, MeshCubeDom3D (one process, NLocalMeshPerPrc
!!                                   local meshes along x) or, for RPlanet > 0, MeshCubedSphereDom3D
!!                                   and SMAGORINSKY_GLOBAL, AtmDynBnd (Init reads
!!                                   PARAM_ATMOS_DYN_BND of the configuration file given to
!!                                   ScaleSetup; SetBCInfo), the fields and their managers, the modal
!!                                   filter, and AtmPhyTbDGMDriver%Init with the given parameters
!!        felib_cmp_tb_f_set_vcoord  Set_geometric_with_vcoord of the mesh
!!        felib_cmp_tb_f_set, _get   the interior of a field of a group: 0 the prognostic variables,
!!                                   1 the auxiliary ones, 2 the tracers, 3 the tendencies, 4 the
!!                                   auxiliary variables of the turbulence (T, DF), 5 TKE, Nu, Kh;
!!                                   id is the Fortran ID in the group minus 1
!!        felib_cmp_tb_f_tendency    the halo exchange and AtmPhyTbDGMDriver%Tendency
!!        felib_cmp_tb_f_final
!!
!!      The tracers are those registered to scale_tracer. lcdomID is 0-based (as in C++).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_turbulence_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io, only: IO_FID_CONF
  use scale_tracer, only: QA
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_modalfilter, only: ModalFilter
  use scale_mesh_base3d, only: MeshBase3D
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_mesh_cubedspheredom3d, only: MeshCubedSphereDom3D
  use scale_meshfield_base, only: MeshField3D
  use scale_meshfield_filter_operation_3d, only: MeshFieldFilterOperation3D
  use scale_meshfieldcomm_cubedom3d, only: MeshFieldCommCubeDom3D
  use scale_meshfieldcomm_cubedspheredom3d, only: MeshFieldCommCubedSphereDom3D
  use scale_model_var_manager, only: ModelVarManager, VariableInfo
  use scale_model_mesh_manager, only: ModelMesh3D
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd
  use scale_atm_dyn_dgm_nonhydro3d_common, only: PRGVAR_NUM, AUXVAR_NUM
  use scale_atm_phy_tb_dgm_common, only: &
    ATMOS_PHY_TB_AUX_NUM, ATMOS_PHY_TB_DIAG_NUM, ATMOS_PHY_TB_TENDS_NUM1, &
    ATMOS_PHY_TB_AUX_SCALAR_NUM, ATMOS_PHY_TB_AUX_HVEC_NUM, ATMOS_PHY_TB_AUX_HTENSOR_NUM
  use scale_atm_phy_tb_dgm_driver, only: AtmPhyTbDGMDriver
  implicit none
  private

  integer, parameter :: MAX_COMM = 8

  !> The part of AtmosMeshRM and AtmosMeshGM of the model that the driver needs
  type, extends(ModelMesh3D) :: TestModelMesh
    type(MeshFieldCommCubeDom3D) :: comm_list(MAX_COMM)
    type(MeshFieldCommCubedSphereDom3D) :: comm_list_g(MAX_COMM)
  contains
    procedure :: Create_communicator => TestModelMesh_create_communicator
  end type TestModelMesh

  type(HexahedralElement), target, save :: elem
  ! allocatable: made again for each case (see compare_bnd_modalfilter_f.F90)
  type(MeshCubeDom3D), allocatable, target, save :: mesh_r         ! one of the two is allocated
  type(MeshCubedSphereDom3D), allocatable, target, save :: mesh_g
  class(MeshBase3D), pointer, save :: mesh => null()               ! it
  type(TestModelMesh), allocatable, target, save :: model_mesh
  type(SparseMat), save :: Dx, Dy, Dz, Sx, Sy, Sz, Lift
  type(AtmDynBnd), allocatable, save :: bnd
  type(AtmPhyTbDGMDriver), allocatable, save :: driver
  type(ModalFilter), save :: mfilter
  type(MeshFieldFilterOperation3D), save :: gfilter  ! not used
  logical, save :: use_mfilter = .false.

  type :: FieldGroup
    type(ModelVarManager) :: mng
    type(MeshField3D), allocatable :: f(:)
  end type FieldGroup
  type(FieldGroup), allocatable, target, save :: grp(:)
  integer, parameter :: PRG = 0, AUX = 1, TRC = 2, TEND = 3, TBAUX = 4, TBDIAG = 5
  logical, save :: initialized = .false.

contains

  subroutine TestModelMesh_create_communicator( this, sfield_num, hvfield_num, htensorfield_num, &
      var_manager, field_list, commid, field_list_is, field_list_ie )
    class(TestModelMesh), target, intent(inout) :: this
    integer, intent(in) :: sfield_num, hvfield_num, htensorfield_num
    class(ModelVarManager), intent(inout) :: var_manager
    class(MeshField3D), intent(in) :: field_list(:)
    integer, intent(out) :: commid
    integer, intent(in), optional :: field_list_is, field_list_ie
    commid = this%Get_communicatorID( MAX_COMM )
    if ( allocated(mesh_g) ) then
      call this%comm_list_g(commid)%Init( sfield_num, hvfield_num, htensorfield_num, mesh_g )
      call var_manager%MeshFieldComm_Prepare( this%comm_list_g(commid), field_list, field_list_is, field_list_ie )
    else
      call this%comm_list(commid)%Init( sfield_num, hvfield_num, htensorfield_num, mesh_r )
      call var_manager%MeshFieldComm_Prepare( this%comm_list(commid), field_list, field_list_is, field_list_ie )
    end if
    return
  end subroutine TestModelMesh_create_communicator

  subroutine felib_cmp_tb_f_init( porder_h, porder_v, &
      NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, perx, pery, perz, nlocal, &
      RPlanet, smg, dns_nu, dns_mu, Cs, nu_max, filter_fac, consistent_tke, &
      mfilter_flag, etac_h, alpha_h, order_h, alpha_v, order_v, ok ) &
      bind(C, name="felib_cmp_tb_f_init")
    integer(c_int), value :: porder_h, porder_v
    integer(c_int), value :: NeGX, NeGY, NeGZ, perx, pery, perz, nlocal
    real(c_double), value :: xmin, xmax, ymin, ymax, zmin, zmax
    real(c_double), value :: RPlanet
    integer(c_int), value :: smg, consistent_tke, mfilter_flag, order_h, order_v
    real(c_double), value :: dns_nu, dns_mu, Cs, nu_max, filter_fac, etac_h, alpha_h, alpha_v
    integer(c_int), intent(out) :: ok

    type(HexahedralElement) :: elem_mf
    integer :: fid_org, fid, commid
    character(len=32) :: tb_type
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_tb_f_final()

    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1, storage_format='ELL' )
    call Dy%Init( elem%Dx2, storage_format='ELL' )
    call Dz%Init( elem%Dx3, storage_format='ELL' )
    call Sx%Init( elem%Sx1, storage_format='ELL' )
    call Sy%Init( elem%Sx2, storage_format='ELL' )
    call Sz%Init( elem%Sx3, storage_format='ELL' )
    call Lift%Init( elem%Lift, storage_format='ELL' )

    if ( RPlanet > 0.0_RP ) then
      allocate( mesh_g )
      call mesh_g%Init( NeGX, NeGY, NeGZ, RPlanet, zmin, zmax, elem, nlocal, nproc=1, myrank=0, shallow_approx=.true. )
      call mesh_g%Generate()
      mesh => mesh_g
    else
      allocate( mesh_r )
      call mesh_r%Init( NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, &
        perx /= 0, pery /= 0, perz /= 0, elem, nlocal, nlocal, 1, nproc=1, myrank=0 )
      call mesh_r%Generate()
      mesh => mesh_r
    end if
    allocate( model_mesh )
    call model_mesh%ModelMesh3D_Init( mesh )

    allocate( bnd )
    call bnd%Init()
    call bnd%SetBCInfo( mesh )

    allocate( grp(0:5) )
    call regist( grp(PRG), PRGVAR_NUM )
    call model_mesh%Create_communicator( PRGVAR_NUM, 0, 0, grp(PRG)%mng, grp(PRG)%f, commid )
    call regist( grp(AUX), AUXVAR_NUM )
    call model_mesh%Create_communicator( AUXVAR_NUM, 0, 0, grp(AUX)%mng, grp(AUX)%f, commid )
    call regist( grp(TRC), QA )
    call model_mesh%Create_communicator( QA, 0, 0, grp(TRC)%mng, grp(TRC)%f, commid )
    call regist( grp(TEND), ATMOS_PHY_TB_TENDS_NUM1 + QA )
    call regist( grp(TBAUX), ATMOS_PHY_TB_AUX_NUM )
    call model_mesh%Create_communicator( ATMOS_PHY_TB_AUX_SCALAR_NUM, ATMOS_PHY_TB_AUX_HVEC_NUM, &
      ATMOS_PHY_TB_AUX_HTENSOR_NUM, grp(TBAUX)%mng, grp(TBAUX)%f, commid )
    call regist( grp(TBDIAG), ATMOS_PHY_TB_DIAG_NUM )

    ! Init reads the parameters from IO_FID_CONF: give it a scratch file with them
    open( newunit=fid, status='scratch', form='formatted' )
    write(fid,'(A)') '&PARAM_ATMOS_PHY_TB_DGM_DNS'
    write(fid,'(A,ES25.17,A)') ' DNS_NU = ', dns_nu, ','
    write(fid,'(A,ES25.17,A)') ' DNS_MU = ', dns_mu, ','
    write(fid,'(A)') '/'
    if ( RPlanet > 0.0_RP ) then
      write(fid,'(A)') '&PARAM_ATMOS_PHY_TB_DGM_GLOBALSMG'
    else
      write(fid,'(A)') '&PARAM_ATMOS_PHY_TB_DGM_SMG'
    end if
    write(fid,'(A,ES25.17,A)') ' Cs = ', Cs, ','
    write(fid,'(A,ES25.17,A)') ' NU_MAX = ', nu_max, ','
    write(fid,'(A,ES25.17,A)') ' filter_fac = ', filter_fac, ','
    write(fid,'(A,L1,A)') ' consistent_tke = ', consistent_tke /= 0, ','
    write(fid,'(A)') '/'
    fid_org = IO_FID_CONF
    IO_FID_CONF = fid
    tb_type = 'DNS'; if ( smg /= 0 ) tb_type = 'SMAGORINSKY'
    if ( RPlanet > 0.0_RP ) tb_type = 'SMAGORINSKY_GLOBAL'
    allocate( driver )
    call driver%Init( tb_type, 1.0_DP, model_mesh )
    IO_FID_CONF = fid_org
    close( fid )

    use_mfilter = ( mfilter_flag /= 0 )
    if ( use_mfilter ) then  ! as in mod_atmos_phy_tb
      call elem_mf%Init( porder_h, porder_v, .false. )
      call mfilter%Init( elem_mf, etac_h, alpha_h, order_h, 0.0_RP, alpha_v, order_v )
      call elem_mf%Final()
    end if

    initialized = .true.
    ok = 1
    return
  contains
    subroutine regist( g, num )
      type(FieldGroup), intent(inout), target :: g
      integer, intent(in) :: num
      integer :: v
      character(len=8) :: name
      allocate( g%f(num) )
      call g%mng%Init()
      do v=1, num
        write(name,'(A,I2.2)') 'fld', v
        call g%mng%Regist( VariableInfo( v, name, 'test field', '1', 3, 'XYZ', '' ), mesh, g%f(v), &
          .false., fill_zero=.true. )
      end do
      return
    end subroutine regist
  end subroutine felib_cmp_tb_f_init

  subroutine felib_cmp_tb_f_final() bind(C, name="felib_cmp_tb_f_final")
    integer :: i
    if ( .not. initialized ) return
    call driver%Final()
    deallocate( driver )
    do i=0, 5
      call grp(i)%mng%Final()
    end do
    deallocate( grp )
    if ( use_mfilter ) call mfilter%Final()
    call bnd%Final()
    deallocate( bnd )
    do i=1, model_mesh%communicator_num
      if ( allocated(mesh_g) ) then
        call model_mesh%comm_list_g(i)%Final()
      else
        call model_mesh%comm_list(i)%Final()
      end if
    end do
    deallocate( model_mesh )
    if ( allocated(mesh_g) ) then
      call mesh_g%Final()
      deallocate( mesh_g )
    else
      call mesh_r%Final()
      deallocate( mesh_r )
    end if
    nullify( mesh )
    call Dx%Final(); call Dy%Final(); call Dz%Final()
    call Sx%Final(); call Sy%Final(); call Sz%Final(); call Lift%Final()
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_cmp_tb_f_final

  subroutine felib_cmp_tb_f_set_vcoord( lcdomID, Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_tb_f_set_vcoord")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    if ( allocated(mesh_g) ) then
      call mesh_g%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    else
      call mesh_r%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    end if
    return
  end subroutine felib_cmp_tb_f_set_vcoord

  subroutine felib_cmp_tb_f_set( lcdomID, group, id, Np, Ne, v ) bind(C, name="felib_cmp_tb_f_set")
    integer(c_int), value :: lcdomID, group, id, Np, Ne
    real(c_double), intent(in) :: v(Np,Ne)
    grp(group)%f(id+1)%local(lcdomID+1)%val(:,1:Ne) = v(:,:)
    return
  end subroutine felib_cmp_tb_f_set

  subroutine felib_cmp_tb_f_get( lcdomID, group, id, Np, Ne, v ) bind(C, name="felib_cmp_tb_f_get")
    integer(c_int), value :: lcdomID, group, id, Np, Ne
    real(c_double), intent(out) :: v(Np,Ne)
    v(:,:) = grp(group)%f(id+1)%local(lcdomID+1)%val(:,1:Ne)
    return
  end subroutine felib_cmp_tb_f_get

  subroutine felib_cmp_tb_f_tendency() bind(C, name="felib_cmp_tb_f_tendency")
    type(MeshField3D) :: diag_nu_kh(2)  ! only for the quasi-global filter
    call grp(PRG)%mng%MeshFieldComm_Exchange()
    call grp(AUX)%mng%MeshFieldComm_Exchange()
    call grp(TRC)%mng%MeshFieldComm_Exchange()
    call driver%Tendency( grp(TEND)%mng, grp(PRG)%mng, grp(TRC)%mng, grp(AUX)%mng, &
      grp(TBAUX)%mng, grp(TBDIAG)%mng, bnd, Dx, Dy, Dz, Sx, Sy, Sz, Lift, mesh,    &
      .false., gfilter, diag_nu_kh, use_mfilter, mfilter )
    return
  end subroutine felib_cmp_tb_f_tendency

end module compare_turbulence_f

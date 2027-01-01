!-------------------------------------------------------------------------------
!> module compare_numdiff_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_numdiff.cpp (C++ main program),
!!      which compares the numerical diffusion of the atmospheric dynamical core:
!!
!!        felib_cmp_nd_f_init        HexahedralElement, MeshCubeDom3D (one process, NLocalMeshPerPrc
!!                                   local meshes along x), the element operator, AtmDynBnd (Init
!!                                   reads PARAM_ATMOS_DYN_BND of the configuration file given to
!!                                   ScaleSetup; SetBCInfo), the fields and their managers, and
!!                                   AtmDyn_Nonhydro3D_Numdiff%Init with the given parameters
!!        felib_cmp_nd_f_set_vcoord  MeshCubeDom3D%Set_geometric_with_vcoord
!!        felib_cmp_nd_f_set, _get   the interior of a field: ID 0-4 the prognostic variables
!!                                   (DDENS, THERM, MOMZ, MOMX, MOMY), 5 DENS_hyd, 6 THERM_hyd,
!!                                   7... the tracers
!!        felib_cmp_nd_f_apply       AtmDyn_Nonhydro3D_Numdiff%Apply
!!        felib_cmp_nd_f_final
!!
!!      The tracers are those registered to scale_tracer. lcdomID is 0-based (as in C++).
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_numdiff_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_io, only: IO_FID_CONF
  use scale_tracer, only: QA
  use scale_sparsemat, only: SparseMat
  use scale_element_hexahedral, only: HexahedralElement
  use scale_element_operation_base, only: ElementOperationBase3D
  use scale_element_operation_general, only: ElementOperationGeneral
  use scale_element_operation_tensorprod3D, only: &
    ElementOperationTensorProd3D, ElementOperationTensorprod3D_create
  use scale_mesh_cubedom3d, only: MeshCubeDom3D
  use scale_meshfield_base, only: MeshField3D
  use scale_meshfieldcomm_cubedom3d, only: MeshFieldCommCubeDom3D
  use scale_model_var_manager, only: ModelVarManager, VariableInfo
  use scale_model_mesh_manager, only: ModelMesh3D
  use scale_atm_dyn_dgm_bnd, only: AtmDynBnd
  use scale_atm_dyn_dgm_nonhydro3d_numdiff, only: AtmDyn_Nonhydro3D_Numdiff
  implicit none
  private

  integer, parameter :: MAX_COMM = 8

  !> The part of AtmosMeshRM of the model that numdiff needs
  type, extends(ModelMesh3D) :: TestModelMesh
    type(MeshCubeDom3D), pointer :: mesh => null()
    type(MeshFieldCommCubeDom3D) :: comm_list(MAX_COMM)
  contains
    procedure :: Create_communicator => TestModelMesh_create_communicator
  end type TestModelMesh

  type(HexahedralElement), target, save :: elem
  ! allocatable: made again for each case (see compare_bnd_modalfilter_f.F90)
  type(MeshCubeDom3D), allocatable, target, save :: mesh
  type(TestModelMesh), allocatable, target, save :: model_mesh
  type(SparseMat), target, save :: Dx, Dy, Dz, Lift
  class(ElementOperationTensorProd3D), allocatable, target, save :: optr_tp
  type(ElementOperationGeneral), target, save :: optr_g
  class(ElementOperationBase3D), pointer, save :: optr => null()
  type(AtmDynBnd), allocatable, save :: bnd
  type(AtmDyn_Nonhydro3D_Numdiff), allocatable, save :: numdiff
  type(ModelVarManager), allocatable, target, save :: prg_mng, aux_mng, trc_mng
  type(MeshField3D), allocatable, target, save :: prg(:), aux(:), trc(:)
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
    call this%comm_list(commid)%Init( sfield_num, hvfield_num, htensorfield_num, this%mesh )
    call var_manager%MeshFieldComm_Prepare( this%comm_list(commid), field_list, field_list_is, field_list_ie )
    return
  end subroutine TestModelMesh_create_communicator

  subroutine felib_cmp_nd_f_init( porder_h, porder_v, tensorprod, &
      NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, perx, pery, perz, nlocal, &
      dt, lap_num, coef_h, coef_v, diffuse_dens, diffuse_qtrc, therm_pt, nsubstep, batch_size, ok ) &
      bind(C, name="felib_cmp_nd_f_init")
    integer(c_int), value :: porder_h, porder_v, tensorprod
    integer(c_int), value :: NeGX, NeGY, NeGZ, perx, pery, perz, nlocal
    real(c_double), value :: xmin, xmax, ymin, ymax, zmin, zmax, dt, coef_h, coef_v
    integer(c_int), value :: lap_num, diffuse_dens, diffuse_qtrc, therm_pt, nsubstep, batch_size
    integer(c_int), intent(out) :: ok

    integer :: fid_org, fid, commid
    character(len=5) :: therm
    !-------------------------------------------------------

    ok = 0
    if ( RP /= c_double ) return
    if ( initialized ) call felib_cmp_nd_f_final()

    call elem%Init( porder_h, porder_v, .true. )
    call Dx%Init( elem%Dx1, storage_format='ELL' )
    call Dy%Init( elem%Dx2, storage_format='ELL' )
    call Dz%Init( elem%Dx3, storage_format='ELL' )
    call Lift%Init( elem%Lift, storage_format='ELL' )
    if ( tensorprod /= 0 ) then
      call ElementOperationTensorprod3D_create( elem, optr_tp )
      optr => optr_tp
    else
      call optr_g%Init( elem, Dx, Dy, Dz, Lift )
      optr => optr_g
    end if

    allocate( mesh )
    call mesh%Init( NeGX, NeGY, NeGZ, xmin, xmax, ymin, ymax, zmin, zmax, &
      perx /= 0, pery /= 0, perz /= 0, elem, nlocal, nlocal, 1, nproc=1, myrank=0 )
    call mesh%Generate()
    allocate( model_mesh )
    call model_mesh%ModelMesh3D_Init( mesh )
    model_mesh%mesh => mesh

    allocate( bnd )
    call bnd%Init()
    call bnd%SetBCInfo( mesh )

    allocate( prg_mng, aux_mng, trc_mng, prg(5), aux(3), trc(QA) )
    call regist( prg_mng, prg )
    call model_mesh%Create_communicator( 3, 1, 0, prg_mng, prg, commid )
    call regist( aux_mng, aux )
    call model_mesh%Create_communicator( 3, 0, 0, aux_mng, aux, commid )
    call regist( trc_mng, trc )

    ! Init reads the parameters from IO_FID_CONF: give it a scratch file with them
    therm = 'DRHOT'; if ( therm_pt /= 0 ) therm = 'PT'
    open( newunit=fid, status='scratch', form='formatted' )
    write(fid,'(A)') '&PARAM_ATMOS_DYN_NUMDIFF'
    write(fid,'(A,I4,A)') ' ND_LAPLACIAN_NUM = ', lap_num, ','
    write(fid,'(A,ES25.17,A)') ' ND_COEF_h = ', coef_h, ','
    write(fid,'(A,ES25.17,A)') ' ND_COEF_v = ', coef_v, ','
    write(fid,'(A,L1,A)') ' ND_DIFFUSE_DENS = ', diffuse_dens /= 0, ','
    write(fid,'(A,L1,A)') ' ND_DIFFUSE_QTRC = ', diffuse_qtrc /= 0, ','
    write(fid,'(A)') " ND_THERM_TYPE = '"//trim(therm)//"',"
    write(fid,'(A,I4,A)') ' ND_NSUBSTEP = ', nsubstep, ','
    write(fid,'(A,I4,A)') ' ND_BATCH_SIZE = ', batch_size, ','
    write(fid,'(A)') '/'
    fid_org = IO_FID_CONF
    IO_FID_CONF = fid
    allocate( numdiff )
    call numdiff%Init( model_mesh, dt )
    IO_FID_CONF = fid_org
    close( fid )

    initialized = .true.
    ok = 1
    return
  contains
    subroutine regist( mng, fld )
      type(ModelVarManager), intent(inout) :: mng
      type(MeshField3D), intent(inout), target :: fld(:)
      integer :: v
      character(len=8) :: name
      call mng%Init()
      do v=1, size(fld)
        write(name,'(A,I2.2)') 'fld', v
        call mng%Regist( VariableInfo( v, name, 'test field', '1', 3, 'XYZ', '' ), mesh, fld(v), &
          .false., fill_zero=.true. )
      end do
      return
    end subroutine regist
  end subroutine felib_cmp_nd_f_init

  subroutine felib_cmp_nd_f_final() bind(C, name="felib_cmp_nd_f_final")
    integer :: i
    if ( .not. initialized ) return
    call numdiff%Final()
    deallocate( numdiff )
    call prg_mng%Final(); call aux_mng%Final(); call trc_mng%Final()
    deallocate( prg_mng, aux_mng, trc_mng, prg, aux, trc )
    call bnd%Final()
    deallocate( bnd )
    do i=1, model_mesh%communicator_num
      call model_mesh%comm_list(i)%Final()
    end do
    deallocate( model_mesh )
    call optr%Final()
    if ( allocated(optr_tp) ) deallocate( optr_tp )
    nullify( optr )
    call mesh%Final()
    deallocate( mesh )
    call Dx%Final(); call Dy%Final(); call Dz%Final(); call Lift%Final()
    call elem%Final()
    initialized = .false.
    return
  end subroutine felib_cmp_nd_f_final

  subroutine felib_cmp_nd_f_set_vcoord( lcdomID, Np, NeA, GsqrtV, zlev, G13, G23 ) &
      bind(C, name="felib_cmp_nd_f_set_vcoord")
    integer(c_int), value :: lcdomID, Np, NeA
    real(c_double), intent(in) :: GsqrtV(Np,NeA), zlev(Np,NeA), G13(Np,NeA), G23(Np,NeA)
    call mesh%Set_geometric_with_vcoord( lcdomID+1, GsqrtV, zlev, G13, G23 )
    return
  end subroutine felib_cmp_nd_f_set_vcoord

  function field_ptr( id ) result(p)
    integer, intent(in) :: id
    type(MeshField3D), pointer :: p
    if ( id < 5 ) then
      p => prg(id+1)
    else if ( id < 7 ) then
      p => aux(id-3)  ! AUXVAR_DENSHYDRO_ID = 2, AUXVAR_THERMHYDRO_ID = 3
    else
      p => trc(id-6)
    end if
    return
  end function field_ptr

  subroutine felib_cmp_nd_f_set( lcdomID, id, Np, Ne, v ) bind(C, name="felib_cmp_nd_f_set")
    integer(c_int), value :: lcdomID, id, Np, Ne
    real(c_double), intent(in) :: v(Np,Ne)
    type(MeshField3D), pointer :: p
    p => field_ptr( id )
    p%local(lcdomID+1)%val(:,1:Ne) = v(:,:)
    return
  end subroutine felib_cmp_nd_f_set

  subroutine felib_cmp_nd_f_get( lcdomID, id, Np, Ne, v ) bind(C, name="felib_cmp_nd_f_get")
    integer(c_int), value :: lcdomID, id, Np, Ne
    real(c_double), intent(out) :: v(Np,Ne)
    type(MeshField3D), pointer :: p
    p => field_ptr( id )
    v(:,:) = p%local(lcdomID+1)%val(:,1:Ne)
    return
  end subroutine felib_cmp_nd_f_get

  !> One step, after the exchange of the halos of the hydrostatic fields
  subroutine felib_cmp_nd_f_apply() bind(C, name="felib_cmp_nd_f_apply")
    call aux_mng%MeshFieldComm_Exchange()
    call numdiff%Apply( prg_mng, aux_mng, bnd, optr, mesh, TRC_VARS=trc_mng, is_therm_rhot=.true. )
    return
  end subroutine felib_cmp_nd_f_apply

end module compare_numdiff_f

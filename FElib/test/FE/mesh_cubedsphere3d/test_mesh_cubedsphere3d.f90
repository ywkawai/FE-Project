#include "scalelib.h"
program test_mesh_cubedsphere3d
  use scale_precision
  use scale_prc
  use scale_io  
  use scale
  use scale_element_hexahedral
  use scale_mesh_cubedspheredom3d
  use scale_localmesh_3d

  use mod_test_meshfield_util, only: &
    TEST_elemID3D, TEST_nodeID3D
  use scale_unittest_util, only: UNITTEST_init, UNITTEST_final
  use scale_unittest_assert, only: UNITTEST_assert_equal
  implicit none

  type(HexahedralElement) :: refElem
  integer, parameter :: PolyOrder_h = 2
  integer, parameter :: PolyOrder_v = 2
  integer, parameter :: NeGX = 3
  integer, parameter :: NeGY = 3
  integer, parameter :: NeGZ = 2
  integer, parameter :: NLocalMeshPerPrc = 6
  real(RP), parameter :: RPlanet = 6.327E6_RP

  real(RP), parameter :: dom_zmin = 0.0_RP
  real(RP), parameter :: dom_zmax = 1.0_RP

  type(MeshCubedSphereDom3D) :: mesh
  integer :: n

  !-------------------------------------------------
  call init()

  do n=1, mesh%LOCAL_MESH_NUM
    call check_connectivity( mesh%lcmesh_list(n), refElem )
  end do  
  do n=1, mesh%LOCAL_MESH_NUM
    call check_vcoord_twice( mesh, n, mesh%lcmesh_list(n), refElem )
  end do

  call final()
  
contains
  subroutine init()
    use scale_const, only: CONST_setup
    implicit none
    integer :: comm, myrank, nprocs
    logical :: ismaster
    !-------------------------------

    call UNITTEST_init( "test_mesh_cubedsphere3d",          &
      comm=comm, myrank=myrank, nprocs=nprocs, ismaster=ismaster )

    ! Set the planet radius (CONST_RADIUS) used in the conversion to longitude and latitude
    call CONST_setup()

    !------
    call refElem%Init(PolyOrder_h, PolyOrder_v, .true.)

    call mesh%Init( NeGX, NeGY, NeGZ, RPlanet, dom_zmin, dom_zmax, refElem, NLocalMeshPerPrc, &
      shallow_approx=.false. )

    call mesh%Generate()

    return
  end subroutine init

  subroutine final()
    implicit none
    !-------------------------------
    
    call mesh%Final()
    call refElem%Final()
    
    call UNITTEST_final()

    return
  end subroutine final  

  subroutine check_connectivity( lcmesh, elem )
    type(LocalMesh3D), intent(in) :: lcmesh
    type(HexahedralElement), intent(in) :: elem 

    integer :: ke, i, j, k
    integer :: p, q, n
    integer :: EToE_ans(elem%Nfaces,lcmesh%Ne)
    integer :: EToF_ans(elem%Nfaces,lcmesh%Ne)
    integer :: VMapM_h_ans(elem%Nfp_h,elem%Nfaces_h,lcmesh%Ne)
    integer :: VMapP_h_ans(elem%Nfp_h,elem%Nfaces_h,lcmesh%Ne)
    integer :: VMapM_v_ans(elem%Nfp_v,elem%Nfaces_v,lcmesh%Ne)
    integer :: VMapP_v_ans(elem%Nfp_v,elem%Nfaces_v,lcmesh%Ne)
    integer :: Np, Nnode_h1D, Nnode_v
    integer :: Nfaces_h, Nfp_h, Nfp_v
    integer :: NeX, NeY, NeZ
    integer :: vs, ve
    !---------------------------

    !-- Set answer

    Np = elem%Np
    Nnode_h1D = elem%Nnode_h1D
    Nnode_v = elem%Nnode_v
    Nfaces_h = elem%Nfaces_h
    Nfp_h = elem%Nfp_h
    Nfp_v = elem%Nfp_v
    NeX = lcmesh%NeX
    NeY = lcmesh%NeY
    NeZ = lcmesh%NeZ
    
    LOG_INFO("check_connectivity",*) 'Set information about correct values..'

    do k=1, NeZ
    do j=1, NeY
    do i=1, NeX
      ke = i + (j-1)*NeX + (k-1)*NeX*NeY
      EToE_ans(:,ke) = (/ &
        TEST_elemID3D(lcmesh,i,j-1,k), TEST_elemID3D(lcmesh,i+1,j,k), TEST_elemID3D(lcmesh,i,j+1,k), TEST_elemID3D(lcmesh,i-1,j,k), &
        TEST_elemID3D(lcmesh,i,j,k-1), TEST_elemID3D(lcmesh,i,j,k+1) /)
      EToF_ans(:,ke) = (/ 3, 4, 1, 2, 6, 5 /)
      do q=1, Nnode_v
      do p=1, Nnode_h1D
        n = p + (q-1)*Nnode_h1D
        VMapM_h_ans(n,:,ke) = (ke-1)*Np &
          + (/ TEST_nodeID3D(elem,p,1,q), TEST_nodeID3D(elem,Nnode_h1D,p,q), TEST_nodeID3D(elem,p,Nnode_h1D,q), TEST_nodeID3D(elem,1,p,q)  /)
        VMapP_h_ans(n,:,ke) = (EToE_ans(1:Nfaces_h,ke)-1)*Np &
          + (/ TEST_nodeID3D(elem,p,Nnode_h1D,q), TEST_nodeID3D(elem,1,p,q), TEST_nodeID3D(elem,p,1,q), TEST_nodeID3D(elem,Nnode_h1D,p,q)  /)
      end do
      end do

      do q=1, Nnode_h1D
      do p=1, Nnode_h1D
        n = p + (q-1)*Nnode_h1D
        VMapM_v_ans(n,:,ke) = (ke-1)*Np &
          + (/ TEST_nodeID3D(elem,p,q,1), TEST_nodeID3D(elem,p,q,Nnode_v)  /)
        VMapP_v_ans(n,:,ke) = (EToE_ans(Nfaces_h+1:elem%Nfaces,ke)-1)*Np &
          + (/ TEST_nodeID3D(elem,p,q,Nnode_v), TEST_nodeID3D(elem,p,q,1)  /)
      end do
      end do

      if (j==1) then
        EToE_ans(1,ke) = ke; EToF_ans(1,ke) = 1
        do p=1, Nfp_h
         VMapP_h_ans(p,1,ke) = lcmesh%Ne*Np + (p + ((i-1) + (k-1)*NeX)*Nfp_h)
        end do
      end if
      if (i==NeX) then
        EToE_ans(2,ke) = ke; EToF_ans(2,ke) = 2
        do p=1, Nfp_h
         VMapP_h_ans(p,2,ke) = lcmesh%Ne*Np + Nfp_h*NeX*NeZ + (p + ((j-1) + (k-1)*NeY)*Nfp_h)
        end do
      end if
      if (j==NeY) then
        EToE_ans(3,ke) = ke; EToF_ans(3,ke) = 3
        do p=1, Nfp_h
          VMapP_h_ans(p,3,ke) = lcmesh%Ne*Np + Nfp_h*(NeX + NeY)*NeZ + (p + ((i-1) + (k-1)*NeX)*Nfp_h)
        end do
      end if
      if (i==1) then
        EToE_ans(4,ke) = ke; EToF_ans(4,ke) = 4
        do p=1, Nfp_h
          VMapP_h_ans(p,4,ke) = lcmesh%Ne*Np + Nfp_h*(2*NeX + NeY)*NeZ + (p + ((j-1) + (k-1)*NeY)*Nfp_h)
        end do
      end if
      if (k==1) then
        EToE_ans(5,ke) = ke; EToF_ans(5,ke) = 5
        do p=1, Nfp_v
          VMapP_v_ans(p,1,ke) = lcmesh%Ne*Np + 2*Nfp_h*(NeX + NeY)*NeZ + (p + ((i-1) + (j-1)*NeX)*Nfp_v)
        end do
      end if
      if (k==NeZ) then
        EToE_ans(6,ke) = ke; EToF_ans(6,ke) = 6
        do p=1, Nfp_v
          VMapP_v_ans(p,2,ke) = lcmesh%Ne*Np + 2*Nfp_h*(NeX + NeY)*NeZ + NeX*NeY*Nfp_v + (p + ((i-1) + (j-1)*NeX)*Nfp_v)
        end do
      end if
    end do
    end do
    end do
    
    !---
    LOG_INFO("check_connectivity",*) 'Check the connectivity of 3D mesh..'

    write(*,*) "** my_rank=", lcmesh%PRC_myrank
    write(*,*) " tileID:", lcmesh%tileID
    !write(*,*) " pnlID:", lcmesh%panelID, "-- i (within a panel)=", pi_table(tileID)
    write(*,*) " local mesh:", n, "( total", mesh%LOCAL_MESH_NUM, ")"
    write(*,*) " panel_connect:", mesh%tilePanelID_globalMap(:,lcmesh%tileID)
    write(*,*) " tile_connect:", mesh%tileID_globalMap(:,lcmesh%tileID)
    write(*,*) " face_connect:", mesh%tileFaceID_globalMap(:,lcmesh%tileID)
    write(*,*) " domain size"
    write(*,*) "   NeX, NeY, NeZ:", lcmesh%NeX, lcmesh%NeY, lcmesh%NeZ
    write(*,*) "   [X]     :",  lcmesh%xmin, lcmesh%xmax   
    write(*,*) "   [Y]     :",  lcmesh%ymin, lcmesh%ymax   
    write(*,*) "   [Z]     :",  lcmesh%zmin, lcmesh%zmax   
    
    do ke=1, lcmesh%Ne
      write(*,*) "k=", ke
      call UNITTEST_assert_equal( lcmesh%EToE(ke,:), EToE_ans(:,ke), "EtoE", idx=ke )
      call UNITTEST_assert_equal( lcmesh%EToF(ke,:), EToF_ans(:,ke), "EtoF", idx=ke )
      
      vs = 1
      ve = Nfp_h*elem%Nfaces_h
      call UNITTEST_assert_equal( lcmesh%VMapM(vs:ve,ke), VMapM_h_ans(:,:,ke), "VMapM_h", idx=ke )
      call UNITTEST_assert_equal( lcmesh%VMapP(vs:ve,ke), VMapP_h_ans(:,:,ke), "VMapP_h", idx=ke )
     
      vs = ve+1
      ve = elem%NfpTot
      call UNITTEST_assert_equal( lcmesh%VMapM(vs:ve,ke), VMapM_v_ans(:,:,ke), "VMapM_v", idx=ke )
      call UNITTEST_assert_equal( lcmesh%VMapP(vs:ve,ke), VMapP_v_ans(:,:,ke), "VMapP_v", idx=ke )
      write(*,*) "--------------------------"
    end do 
    write(*,*) "***********************************************************************"
    
    return
  end subroutine check_connectivity

  !> Set the vertical coordinate twice with different metrics: Gsqrt has only the factors of the last one.
  !! The interior nodes and the halo nodes connected to the faces are checked.
  subroutine check_vcoord_twice( mesh3D, lcdomID, lcmesh, elem )
    type(MeshCubedSphereDom3D), intent(inout) :: mesh3D
    integer, intent(in) :: lcdomID
    type(LocalMesh3D), intent(in) :: lcmesh
    type(HexahedralElement), intent(in) :: elem

    real(RP) :: Gsqrt0(elem%Np*lcmesh%NeA), Gsqrt(elem%Np*lcmesh%NeA), gam(elem%Np*lcmesh%NeA)
    real(RP) :: GsqrtV(elem%Np,lcmesh%NeA), zlev(elem%Np,lcmesh%NeA), G13(elem%Np,lcmesh%NeA), G23(elem%Np,lcmesh%NeA)
    logical :: used(elem%Np*lcmesh%NeA)
    integer :: i, itr
    !---------------------------

    used(:) = .false.
    used(1:elem%Np*lcmesh%Ne) = .true.
    do i=1, lcmesh%Ne
      used(lcmesh%VMapP(:,i)) = .true.
    end do

    Gsqrt0(:) = reshape( lcmesh%Gsqrt, shape(Gsqrt0) ) ! horizontal part
    G13(:,:) = 0.0_RP; G23(:,:) = 0.0_RP

    do itr=1, 2
      GsqrtV(:,:) = 0.5_RP + 0.25_RP * itr
      zlev(:,:) = 1.0E4_RP * itr
      !$acc data copyin( GsqrtV, zlev, G13, G23 )
      call mesh3D%Set_geometric_with_vcoord( lcdomID, GsqrtV, zlev, G13, G23 )
      !$acc end data

      Gsqrt(:) = reshape( lcmesh%Gsqrt, shape(Gsqrt) )
      gam  (:) = reshape( lcmesh%gam, shape(gam) )
      if ( any( used .and. abs( Gsqrt / ( GsqrtV(1,1) * gam**2 * Gsqrt0 ) - 1.0_RP ) > 1.0E-12_RP ) ) then
        LOG_ERROR("check_vcoord_twice",*) 'Gsqrt is wrong. local domain, call:', lcdomID, itr
        call PRC_abort
      end if
    end do

    return
  end subroutine check_vcoord_twice

  !--------------------------

end program test_mesh_cubedsphere3d
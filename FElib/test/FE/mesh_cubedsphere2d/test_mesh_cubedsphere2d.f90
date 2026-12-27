#include "scalelib.h"
program test_mesh_cubedsphere2d
  use scale_precision
  use scale_prc
  use scale_io  
  use scale
  use scale_element_quadrilateral
  use scale_mesh_cubedspheredom2d
  use scale_localmesh_2d

  use scale_unittest_util, only: UNITTEST_init, UNITTEST_final
  use scale_unittest_assert, only: UNITTEST_assert_equal
  implicit none

  type(QuadrilateralElement) :: refElem
  integer, parameter :: PolyOrder = 2
  integer, parameter :: NeGX = 3
  integer, parameter :: NeGY = 3
  integer, parameter :: NLocalMeshPerPrc = 6
  real(RP), parameter :: RPlanet = 6.327E6_RP

  type(MeshCubedSphereDom2D) :: mesh
  integer :: n

  !-------------------------------------------------
  call init()
  do n=1, mesh%LOCAL_MESH_NUM
    call check_connectivity( mesh%lcmesh_list(n), refElem )
    call check_vector_conversion( mesh%lcmesh_list(n), refElem )
  end do  
  call final()
  
contains
  subroutine init()
    use scale_const, only: CONST_setup
    implicit none
    integer :: comm, myrank, nprocs
    logical :: ismaster
    !-------------------------------

    call UNITTEST_init( "test_mesh_cubedsphere2d",          &
      comm=comm, myrank=myrank, nprocs=nprocs, ismaster=ismaster )

    call CONST_setup()

    !------
    call refElem%Init(PolyOrder, .true.)

    call mesh%Init( NeGX, NeGY, RPlanet, refElem, NLocalMeshPerPrc )
    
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
    type(LocalMesh2D), intent(in) :: lcmesh
    type(QuadrilateralElement), intent(in) :: elem 

    integer :: k, i, j, f, p
    integer :: EToE_ans(elem%Nfaces,lcmesh%Ne)
    integer :: EToF_ans(elem%Nfaces,lcmesh%Ne)
    integer :: VMapM_ans(elem%Nfp,elem%Nfaces,lcmesh%Ne)
    integer :: VMapP_ans(elem%Nfp,elem%Nfaces,lcmesh%Ne)
    integer :: Np, Nfp
    integer :: NeX, NeY

    !---------------------------

    !-- Set answer

    Np = elem%Np
    Nfp = elem%Nfp
    NeX = lcmesh%NeX
    NeY = lcmesh%NeY
    
    do j=1, NeY
    do i=1, NeX
      k = i + (j-1)*NeX
      EToE_ans(:,k) = (/ i + (j-2)*NeX, i+1 +(j-1)*NeX, i + j*NeX, i-1 +(j-1)*NeX/)
      EToF_ans(:,k) = (/ 3, 4, 1, 2 /)
      do p=1, elem%Nfp
        VMapM_ans(p,:,k) = (k-1)*Np &
          + (/ p, Nfp + (p-1)*Nfp, p + (Nfp-1)*Nfp, 1 + (p-1)*Nfp /)
        VMapP_ans(p,:,k) = (EToE_ans(:,k)-1)*Np &
          + (/ p + (Nfp-1)*Nfp, 1 + (p-1)*Nfp, p, Nfp + (p-1)*Nfp /)
      end do

      if (j==1) then
        EToE_ans(1,k) = k; EToF_ans(1,k) = 1
        do p=1, Nfp
         VMapP_ans(p,1,k) = lcmesh%Ne*Np + (p + (i-1)*Nfp)
        end do
      end if
      if (i==NeX) then
        EToE_ans(2,k) = k; EToF_ans(2,k) = 2
        do p=1, Nfp
         VMapP_ans(p,2,k) = lcmesh%Ne*Np + Nfp*NeX + (p + (j-1)*Nfp)
        end do
      end if
      if (j==NeY) then
        EToE_ans(3,k) = k; EToF_ans(3,k) = 3
        do p=1, Nfp
          VMapP_ans(p,3,k) = lcmesh%Ne*Np + Nfp*NeX + Nfp*NeY  + (p + (i-1)*Nfp)
        end do
      end if
      if (i==1) then
        EToE_ans(4,k) = k; EToF_ans(4,k) = 4
        do p=1, Nfp
          VMapP_ans(p,4,k) = lcmesh%Ne*Np + 2*Nfp*NeX + Nfp*NeY  + (p + (j-1)*Nfp)
        end do
      end if
    end do
    end do
    
    !-- Check the connectivity of 2D mesh. 

    write(*,*) "** my_rank=", lcmesh%PRC_myrank
    write(*,*) " tileID:", lcmesh%tileID
    !write(*,*) " pnlID:", lcmesh%panelID, "-- i (within a panel)=", pi_table(tileID)
    write(*,*) " local mesh:", n, "( total", mesh%LOCAL_MESH_NUM, ")"
    write(*,*) " panel_connect:", mesh%tilePanelID_globalMap(:,lcmesh%tileID)
    write(*,*) " tile_connect:", mesh%tileID_globalMap(:,lcmesh%tileID)
    write(*,*) " face_connect:", mesh%tileFaceID_globalMap(:,lcmesh%tileID)
    write(*,*) " domain size"
    write(*,*) "   NeX, NeY:", lcmesh%NeX, lcmesh%NeY
    write(*,*) "   [X]     :",  lcmesh%xmin, lcmesh%xmax   
    write(*,*) "   [Y]     :",  lcmesh%ymin, lcmesh%ymax   
    
    do k=1, lcmesh%Ne
      write(*,*) "k=", k
      call UNITTEST_assert_equal( lcmesh%EToE(k,:), EToE_ans(:,k), "EtoE", idx=k )
      call UNITTEST_assert_equal( lcmesh%EToF(k,:), EToF_ans(:,k), "EtoF", idx=k )
      call UNITTEST_assert_equal( lcmesh%VMapM(:,k), VMapM_ans(:,:,k), "VMapM", idx=k )
      call UNITTEST_assert_equal( lcmesh%VMapP(:,k), VMapP_ans(:,:,k), "VMapP", idx=k )
      write(*,*) "--------------------------"
    end do 
    write(*,*) "***********************************************************************"
  end subroutine check_connectivity

  !> Check the conversion of the velocity of a rigid-body rotation with a tilted axis from the (lon,lat) components
  !! to the local coordinates, by comparing it with that from the Cartesian components. The mesh has nodes at the poles.
  subroutine check_vector_conversion( lcmesh, elem )
    use scale_const, only: CONST_RADIUS
    use scale_cubedsphere_coord_cnv, only: &
      CubedSphereCoordCnv_LonLat2CSVec, CubedSphereCoordCnv_Cart2CSVec
    implicit none
    type(LocalMesh2D), intent(in) :: lcmesh
    type(QuadrilateralElement), intent(in) :: elem

    real(RP), parameter :: U0 = 40.0_RP
    real(RP), parameter :: tilt = 0.7_RP

    real(RP), dimension(elem%Np,lcmesh%Ne) :: alpha, beta, gam, lon, lat
    real(DP), dimension(elem%Np,lcmesh%Ne) :: VecLon, VecLat, VecX, VecY, VecZ
    real(DP), dimension(elem%Np,lcmesh%Ne) :: U1, V1, U2, V2
    real(RP), dimension(elem%Np,lcmesh%Ne) :: U_ans, V_ans
    integer :: Npt
    real(RP) :: err, err_lat
    !---------------------------

    alpha(:,:) = lcmesh%pos_en(:,:,1)
    beta (:,:) = lcmesh%pos_en(:,:,2)
    gam(:,:) = 1.0_RP
    lon(:,:) = lcmesh%lon(:,1:lcmesh%Ne)
    lat(:,:) = lcmesh%lat(:,1:lcmesh%Ne)
    Npt = elem%Np * lcmesh%Ne

    if ( lcmesh%panelID >= 5 .and. .not. any( cos(lat(:,:)) < 1.0E-6_RP ) ) then
      error stop "No node is at the pole"
    end if

    VecLon(:,:) =   U0 * ( cos(tilt) * cos(lat(:,:)) + sin(tilt) * cos(lon(:,:)) * sin(lat(:,:)) )
    VecLat(:,:) = - U0 * sin(tilt) * sin(lon(:,:))
    ! The outer product of the axis (-sin(tilt), 0, cos(tilt)) and the position
    VecX(:,:) = - U0 * cos(tilt) * cos(lat(:,:)) * sin(lon(:,:))
    VecY(:,:) =   U0 * ( cos(tilt) * cos(lat(:,:)) * cos(lon(:,:)) + sin(tilt) * sin(lat(:,:)) )
    VecZ(:,:) = - U0 * sin(tilt) * cos(lat(:,:)) * sin(lon(:,:))

    !$acc data copyin(alpha, beta, gam, lat, VecLon, VecLat, VecX, VecY, VecZ) copyout(U1, V1, U2, V2, U_ans, V_ans)
    call CubedSphereCoordCnv_LonLat2CSVec( lcmesh%panelID, alpha, beta, gam, Npt, & ! (in)
      VecLon, VecLat,                                                             & ! (in)
      U1, V1 )                                                                      ! (out)
    call CubedSphereCoordCnv_LonLat2CSVec( lcmesh%panelID, alpha, beta, gam, Npt, & ! (in)
      VecLon, VecLat,                                                             & ! (in)
      U2, V2,                                                                     & ! (out)
      lat=lat )                                                                     ! (in)
    call CubedSphereCoordCnv_Cart2CSVec( lcmesh%panelID, alpha, beta, gam, Npt, & ! (in)
      VecX, VecY, VecZ,                                                         & ! (in)
      U_ans, V_ans )                                                              ! (out)
    !$acc end data

    err     = max( maxval(abs(U1 - U_ans)), maxval(abs(V1 - V_ans)) ) * CONST_RADIUS / U0
    err_lat = max( maxval(abs(U2 - U_ans)), maxval(abs(V2 - V_ans)) ) * CONST_RADIUS / U0
    write(*,*) "Vector conversion: panel=", lcmesh%panelID, " error=", err, err_lat
    if ( .not. ( err <= 1.0E3_RP * epsilon(1.0_RP) .and. err_lat <= 1.0E3_RP * epsilon(1.0_RP) ) ) then
      error stop "The conversion of the vector from the (lon,lat) components is wrong"
    end if

    return
  end subroutine check_vector_conversion


  !--------------------------

end program test_mesh_cubedsphere2d
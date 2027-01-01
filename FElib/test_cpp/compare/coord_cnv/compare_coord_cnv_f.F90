!-------------------------------------------------------------------------------
!> module compare_coord_cnv_f
!!
!! @par Description
!!      bind(C) entry points to the Fortran version for compare_coord_cnv.cpp
!!      (C++ main program): all the conversions of scale_cubedsphere_coord_cnv on
!!      a panel, those of scale_geographic_coord_cnv, and get_coriolis_parameter,
!!      for arrays of Np points. panelID is counted from 1 here.
!!
!! @author Yuta Kawai, Team SCALE
!<
!-------------------------------------------------------------------------------
module compare_coord_cnv_f
  use, intrinsic :: iso_c_binding
  use scale_precision
  use scale_cubedsphere_coord_cnv
  use scale_geographic_coord_cnv
  use scale_coriolis_param, only: get_coriolis_parameter
  implicit none
  private

contains

  !> out(:,1:2) CS2LonLatPos, (3:4) LonLat2CSPos of it, (5:6) CS2LonLatVec, (7:8) with lat,
  !! (9:10) LonLat2CSVec, (11:12) with lat, (13:15) CS2CartPos, (16:17) Cart2CSVec,
  !! (18:19) CS2LocalOrthVec_alpha, (20:21) LocalOrth2CSVec_alpha,
  !! (22:25) G_ij, (26:29) GIJ, (30) Gsqrt. ok = 0 if RP is not double.
  subroutine felib_cmp_cnv_f_panel( panelID, Np, alpha, beta, gam, radius, vcs, vll, vcart, out, ok ) &
      bind(C, name="felib_cmp_cnv_f_panel")
    integer(c_int), value :: panelID, Np
    real(c_double), intent(in) :: alpha(Np), beta(Np), gam(Np), radius(Np)
    real(c_double), intent(in) :: vcs(Np,2), vll(Np,2), vcart(Np,3)
    real(c_double), intent(out) :: out(Np,30)
    integer(c_int), intent(out) :: ok
    !-------------------------------------------------------
    ok = 0
    if ( RP /= c_double ) return
    ok = 1

    call CubedSphereCoordCnv_CS2LonLatPos( panelID, alpha, beta, gam, Np, out(:,1), out(:,2) )
    call CubedSphereCoordCnv_LonLat2CSPos( panelID, out(:,1), out(:,2), Np, out(:,3), out(:,4) )
    call CubedSphereCoordCnv_CS2LonLatVec( panelID, alpha, beta, gam, Np, vcs(:,1), vcs(:,2), out(:,5), out(:,6) )
    call CubedSphereCoordCnv_CS2LonLatVec( panelID, alpha, beta, gam, Np, vcs(:,1), vcs(:,2), out(:,7), out(:,8), &
      lat=out(:,2) )
    call CubedSphereCoordCnv_LonLat2CSVec( panelID, alpha, beta, gam, Np, vll(:,1), vll(:,2), out(:,9), out(:,10) )
    call CubedSphereCoordCnv_LonLat2CSVec( panelID, alpha, beta, gam, Np, vll(:,1), vll(:,2), out(:,11), out(:,12), &
      lat=out(:,2) )
    call CubedSphereCoordCnv_CS2CartPos( panelID, alpha, beta, gam, Np, out(:,13), out(:,14), out(:,15) )
    call CubedSphereCoordCnv_Cart2CSVec( panelID, alpha, beta, gam, Np, vcart(:,1), vcart(:,2), vcart(:,3), &
      out(:,16), out(:,17) )
    call CubedSphereCoordCnv_CS2LocalOrthVec_alpha( alpha, beta, radius, Np, vcs(:,1), vcs(:,2), out(:,18), out(:,19) )
    call CubedSphereCoordCnv_LocalOrth2CSVec_alpha( alpha, beta, radius, Np, vll(:,1), vll(:,2), out(:,20), out(:,21) )
    call CubedSphereCoordCnv_GetMetric( alpha, beta, Np, radius(1), out(:,22:25), out(:,26:29), out(:,30) )
    return
  end subroutine felib_cmp_cnv_f_panel

  !> out(:,1:2) LonLat2CSPos
  subroutine felib_cmp_cnv_f_lonlat2cspos( panelID, Np, lon, lat, out ) bind(C, name="felib_cmp_cnv_f_lonlat2cspos")
    integer(c_int), value :: panelID, Np
    real(c_double), intent(in) :: lon(Np), lat(Np)
    real(c_double), intent(out) :: out(Np,2)
    !-------------------------------------------------------
    call CubedSphereCoordCnv_LonLat2CSPos( panelID, lon, lat, Np, out(:,1), out(:,2) )
    return
  end subroutine felib_cmp_cnv_f_lonlat2cspos

  !> out(:,1:3) orth_to_geo_pos, (4:6) geo_to_orth_pos of it, (7:9) orth_to_geo_vec, (10:12) geo_to_orth_vec,
  !! (13:15), (16:18), (19:21) rotateX, Y, Z, (22), (23), (24) Coriolis parameter: PLANE, SPHERE, NONE
  subroutine felib_cmp_cnv_f_geo( Np, orth_p, vec, angle, f0, beta, y0, out ) bind(C, name="felib_cmp_cnv_f_geo")
    integer(c_int), value :: Np
    real(c_double), intent(in) :: orth_p(Np,3), vec(Np,3)
    real(c_double), value :: angle, f0, beta, y0
    real(c_double), intent(out) :: out(Np,24)
    integer :: p
    real(RP) :: r(3)
    !-------------------------------------------------------
    call GeographicCoordCnv_orth_to_geo_pos( orth_p, Np, out(:,1:3) )
    call GeographicCoordCnv_geo_to_orth_pos( out(:,1:3), Np, out(:,4:6) )
    call GeographicCoordCnv_orth_to_geo_vec( vec, out(:,1:3), Np, out(:,7:9) )
    call GeographicCoordCnv_geo_to_orth_vec( vec, out(:,1:3), Np, out(:,10:12) )
    do p=1, Np
      call GeographicCoordCnv_rotateX( orth_p(p,:), angle, r ); out(p,13:15) = r(:)
      call GeographicCoordCnv_rotateY( orth_p(p,:), angle, r ); out(p,16:18) = r(:)
      call GeographicCoordCnv_rotateZ( orth_p(p,:), angle, r ); out(p,19:21) = r(:)
    end do
    call get_coriolis_parameter( out(:,22), 'PLANE', Np, y=orth_p(:,2), f0=f0, beta=beta, y0=y0 )
    call get_coriolis_parameter( out(:,23), 'SPHERE', Np, lat=out(:,2) )
    call get_coriolis_parameter( out(:,24), 'NONE', Np )
    return
  end subroutine felib_cmp_cnv_f_geo

end module compare_coord_cnv_f

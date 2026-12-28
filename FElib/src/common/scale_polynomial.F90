!> Module common / Polynomial
!!
!! @par Description
!!      A module to provide utilities for polynomials
!!
!! @par Reference
!!
!! @author Yuta Kawai, Team SCALE
!!
#include "scaleFElib.h"
module scale_polynomial
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_const, only: &
    PI => CONST_PI
  use scale_io
  
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !  

  public :: Polynomial_GenLegendrePoly
  public :: Polynomial_GenLegendrePoly_sub
  public :: Polynomial_GenDLegendrePoly

  public :: Polynomial_GenGaussLobattoPt
  public :: Polynomial_GenGaussLobattoPtIntWeight

  public :: Polynomial_GenGaussLegendrePt
  public :: Polynomial_GenGaussLegendrePtIntWeight

  public :: Polynomial_GenLagrangePoly
  public :: Polynomial_GenDLagrangePoly_lglpt
  public :: Polynomial_GenDLagrangePoly
  
  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  private :: gen_JacobiGaussQuadraturePts

  !-----------------------------------------------------------------------------

contains
  !> A function to obtain the Lagrange basis functions related to the Gauss-Legendre-Lobatto (GLL) points 
  !!
  !! @param Nord Order of Lagrange polynomial
  !! @param x_lgl Positions of GLL points
  !! @param x Positions where the Lagrange basis functions are evaluated 
!OCL SERIAL
  function Polynomial_GenLagrangePoly(Nord, x_lgl, x) result(l)
    implicit none
    
    integer, intent(in) :: Nord
    real(RP), intent(in) :: x_lgl(Nord+1)
    real(RP), intent(in) :: x(:)
    real(RP) :: l(size(x), Nord+1)

    integer :: n, i
    real(RP) :: P_lgl(Nord+1,Nord+1)    
    real(RP) :: P(size(x),Nord+1)
    real(RP) :: Pr(size(x),Nord+1)

    ! real(RP) :: w(Nord+1)
    ! real(RP) :: int_w(Nord+1)
    !---------------------------------------------------------------------------

    P_lgl(:,:)  = Polynomial_GenLegendrePoly(Nord, x_lgl)
    P (:,:)  = Polynomial_GenLegendrePoly(Nord, x)
    Pr(:,:) = Polynomial_GenDLegendrePoly(Nord, x, P)

    do n=1, Nord+1
      do i=1, size(x)
        if ( abs(x(i)-x_lgl(n)) < 1E-15_RP ) then
          l(i,n) = 1.0_RP
        else
          l(i,n) = &
            (x(i) - 1.0_RP)*(x(i) + 1.0_RP)*Pr(i,Nord+1)              &
            / (dble(Nord*(Nord+1))*P_lgl(n,Nord+1)*(x(i) - x_lgl(n)))
        end if
      end do
    end do

    !- Calculate interpolation coefficient based on barycentric form
    ! Eq. (3.46) in Wang, Huybrechs & Vandewalle (2012): Explicit barycentric weights for polynomial interpolation in the roots or extrema of classical orthogonal polynomials 
    ! int_w(:) = Polynomial_GenGaussLobattoPtIntWeight( Nord )
    ! do n=1, Nord+1
    !   w(n) = (-1)**mod(n-1,2) * sqrt(int_w(n))
    ! end do
    ! do n=1, Nord+1
    !   do i=1, size(x)
    !     if ( abs(x(i)-x_lgl(n)) < 1E-16_RP ) then
    !       l(i,n) = 1.0_RP
    !     else
    !       l(i,n) = &
    !           ( w(n) / ( x(i) - x_lgl(n) ) ) &
    !         / sum( w(:) / ( x(i) - x_lgl(:) ) )
    !     end if
    !   end do      
    ! end do

    return
  end function Polynomial_GenLagrangePoly

  !> Differential values of Lagrange basis functions at the GLL points
  !!
  !! @param Nord Order of Lagrange polynomial
  !! @param x_lgl Positions of GLL points
!OCL SERIAL
  function Polynomial_GenDLagrangePoly_lglpt(Nord, x_lgl) result(lr)
    implicit none

    integer, intent(in) :: Nord
    real(RP), intent(in) :: x_lgl(Nord+1)
    real(RP) :: lr(Nord+1, Nord+1) !> lr(n,k) = derivative of k-th Lagrange basis at x_lgl(n)

    integer :: n, k
    real(RP) :: P(Nord+1,Nord+1)
    real(RP) :: lr_nn
    !---------------------------------------------------------------------------

    P(:,:)  = Polynomial_GenLegendrePoly(Nord, x_lgl)

    do n=1, Nord+1
      lr_nn = 0.0_RP
      do k=1, Nord+1
        if (k==1 .and. n==1) then
          lr(k,n) = - 0.25_RP*dble(Nord*(Nord+1))
        else if (k==Nord+1 .and. n==Nord+1) then
          lr(k,n) = + 0.25_RP*dble(Nord*(Nord+1))
        else if (k==n) then
          lr(k,n) = 0.0_RP
        else
          lr(k,n) = P(n,Nord+1)/(P(k,Nord+1)*(x_lgl(n) - x_lgl(k)))
        end if

        if ( k /= n ) then
          lr_nn = lr_nn + lr(k,n)
        end if        
      end do
      lr(n,n) = - lr_nn
    end do
    
    return
  end function Polynomial_GenDLagrangePoly_lglpt

  !> Differential values of Lagrange basis functions defined at GLL nodes, evaluated at arbitrary points.
  !!
  !! @param Nord    Polynomial order
  !! @param x_lgl   GLL interpolation nodes
  !! @param Neval   Number of evaluation points
  !! @param x_eval  Evaluation points
!OCL SERIAL
  function Polynomial_GenDLagrangePoly( Nord, x_lgl, x_eval ) result(lr)
    implicit none
    integer, intent(in) :: Nord
    real(RP), intent(in) :: x_lgl(Nord+1)
    real(RP), intent(in) :: x_eval(:)
    real(RP) :: lr(size(x_eval),Nord+1) !> lr(m,k) = derivative of k-th Lagrange basis at x_eval(m)

    real(RP) :: P(Nord+1,Nord+1)
    real(RP) :: bw(Nord+1)       ! Barycentric weights. Common normalization factor is unnecessary.

    real(RP) :: a(Nord+1)
    real(RP) :: S1, S2
    real(RP) :: dx
    real(RP) :: tol

    integer :: k, j, m
    integer :: knode
    !-------------------------------------------------------------

    P(:,:) = Polynomial_GenLegendrePoly(Nord, x_lgl)
    bw(:) = 1.0_RP / P(:,Nord+1)

    tol = 100.0_RP * epsilon(1.0_RP)

    do m = 1, size(x_eval)

      !- Check whether evaluation point coincides with a GLL node
      knode = 0
      do k=1, Nord+1
        if ( abs(x_eval(m)-x_lgl(k)) <= tol ) then
          knode = k
          exit
        end if
      end do

      if ( knode /= 0 ) then
        !* Evaluation exactly at a GLL node. Use the existing nodal formula.
        do k = 1, Nord+1
          if ( k /= knode ) then
            lr(m,k) = P(knode,Nord+1) / ( P(k,Nord+1) * ( x_lgl(knode)-x_lgl(k) ) )
          else
            lr(m,k) = 0.0_RP
          end if
        end do

        ! Sum of derivatives of all basis functions is zero: sum_k l'_k(x) = 0
        lr(m,knode) = -sum(lr(m,:))

      else
        !* General evaluation point
        !  l'_k(x) = l_k(x) * [ ( sum_j w_j/(x - x_j,lgl)**2 ) / [sum_j a_j(x)] - 1 / ( x - x_k,lgl ) ]
        ! where
        !  l_k(x) = a_k(x) / sum_j a_j(x),
        !  a_k(x) = w_k / ( x - x_k,lgl )

        S1 = 0.0_RP; S2 = 0.0_RP
        do j = 1, Nord+1
          dx = x_eval(m) - x_lgl(j)
          
          a(j) = bw(j) / dx
          S1 = S1 + a(j)
          S2 = S2 + bw(j) / ( dx * dx )
        end do

        !　l'_k(x)
        do k = 1, Nord+1
          dx = x_eval(m) - x_lgl(k)
          lr(m,k) = ( a(k) / S1 ) * ( S2 / S1 - 1.0_RP / dx )
        end do

      end if

    end do
    return
  end function Polynomial_GenDLagrangePoly

  !> A function to obtain the values of Legendre polynomials which are evaluated at arbitrary points. 
  !!
  !! @param Nord Order of Lagrange polynomial
  !! @param x Positions where the Legendre polynomials are evaluated
  !! @param P Values of the Legendre polynomials at x
!OCL SERIAL
  subroutine Polynomial_GenLegendrePoly_sub(Nord, x, P)
    implicit none

    integer, intent(in) :: Nord
    real(RP), intent(in) :: x(:)
    real(RP), intent(out) :: P(size(x), Nord+1)

    integer :: n
    !---------------------------------------------------------------------------

    if (Nord < 0) then
       LOG_ERROR("Polynomial_GenLegendrePoly",*)   "Nord must be larger than 0."
    end if

    P(:,1) = 1.0_RP
    if (Nord==0) return

    P(:,2) = x(:)
    do n=2, Nord
      P(:,n+1) = ( dble(2*n-1)*x(:)*P(:,n) - dble(n-1)*P(:,n-1) )/dble(n)
    end do
    
    return    
  end subroutine Polynomial_GenLegendrePoly_sub

  !> A function to obtain the values of Legendre polynomials which are evaluated at arbitrary points.   
  !!
  !! @param Nord Order of Lagrange polynomial
  !! @param x Positions where the Legendre polynomials are evaluated
  !! @param P Values of the Legendre polynomials at x
!OCL SERIAL
  function Polynomial_GenLegendrePoly(Nord, x) result(P)
    implicit none

    integer, intent(in) :: Nord
    real(RP), intent(in) :: x(:)
    real(RP) :: P(size(x), Nord+1)
    !---------------------------------------------------------------------------

    call Polynomial_GenLegendrePoly_sub( Nord, x(:), & ! (in)
       P(:,:)                                         ) ! (out)
    return    
  end function Polynomial_GenLegendrePoly

  !> A function to obtain differential values of Legendre polynomials which are evaluated at arbitrary points. 
  !! 
  !! @param Nord Order of Lagrange polynomial
  !! @param x Positions where the Legendre polynomials are evaluated
  !! @param P Values of the Legendre polynomials at x
!OCL SERIAL
  function Polynomial_GenDLegendrePoly(Nord, x, P) result(GradP)
    implicit none
 
    integer, intent(in) :: Nord
    real(RP), intent(in) :: x(:)
    real(RP), intent(in) :: P(:,:)
    real(RP) :: GradP(size(x), Nord+1)

    integer :: n
    !---------------------------------------------------------------------------

    if (Nord < 0) then
      LOG_ERROR("Polynomial_GenDLegendrePoly",*)   "Nord must be larger than 0."
    end if

    GradP(:,1) = 0.0_RP
    if (Nord == 0) return

    GradP(:,2) = 1.0_RP
    do n=2, Nord
      GradP(:,n+1) = 2.0_RP*x(:)*GradP(:,n) - GradP(:,n-1) + P(:,n)
    end do

    return    
  end function Polynomial_GenDLegendrePoly

  !> A function to calculate the Legendre-Gauss-Lobatto (LGL) points.
  !!
  !! @param Nord Order of Lagrange polynomial
  !! @param pts Position of the LGL points
!OCL SERIAL
  function Polynomial_GenGaussLobattoPt(Nord) result(pts)
    implicit none

    integer, intent(in) :: Nord
    real(RP) :: pts(Nord+1)

    integer :: N1
    !---------------------------------------------------------------------------

    pts(1) = -1.0_RP; pts(Nord+1) = 1.0_RP
    if (Nord==1) return

    call gen_JacobiGaussQuadraturePts( 1, 1, Nord-2, pts(2:Nord) )
    return   
  end function Polynomial_GenGaussLobattoPt

  !> A function to calculate the Gauss-Lobbato weights. 
  !!  
  !! @param Nord Order of Lagrange polynomial
  !! @param int_weight_lgl Gauss-Lobbato weights
!OCL SERIAL
  function Polynomial_GenGaussLobattoPtIntWeight(Nord) result(int_weight_lgl)
    implicit none

    integer, intent(in) :: Nord
    real(RP) :: int_weight_lgl(Nord+1)

    real(RP) :: lglPts1D(Nord+1)
    real(RP) :: P1D_ori(Nord+1, Nord+1)
    !---------------------------------------------------------------------------

    lglPts1D(:)      = polynomial_genGaussLobattoPt( Nord )
    P1D_ori(:,:)     = polynomial_genLegendrePoly( Nord, lglPts1D )

    int_weight_lgl(:) = 2.0_RP/(dble(Nord*(Nord+1))*P1D_ori(:,Nord+1)**2)

    return
  end function Polynomial_GenGaussLobattoPtIntWeight

  !> A function to calculate the Gauss-Legendre (GL) points.
  !!
  !! @param Nord Order of the Legendre polynomial
  !! @param pts Position of the GL points
!OCL SERIAL
  function Polynomial_GenGaussLegendrePt(Nord) result(pts)
    implicit none

    integer, intent(in) :: Nord
    real(RP) :: pts(Nord)
    !---------------------------------------------------------------------------

    call gen_JacobiGaussQuadraturePts( 0, 0, Nord-1, pts(:) )
    return   
  end function Polynomial_GenGaussLegendrePt

  !> A function to calculate the Gauss-Legendre (GL) weights. 
  !! 
  !! @param Nord Order of the Legendre polynomial
  !! @param int_weight_gl Gauss-Legendre weights
!OCL SERIAL
  function Polynomial_GenGaussLegendrePtIntWeight(Nord) result(int_weight_gl)
    implicit none

    integer, intent(in) :: Nord
    real(RP) :: int_weight_gl(Nord)

    real(RP) :: glPts1D(Nord)
    real(RP) :: P1D_ori(Nord, Nord+1)
    real(RP) :: dP1D_ori(Nord, Nord+1)
    !---------------------------------------------------------------------------

    glPts1D(:)    = polynomial_genGaussLegendrePt( Nord )
    P1D_ori(:,:)    = Polynomial_GenLegendrePoly( Nord, glPts1D )   
    dP1D_ori(:,:) = polynomial_genDLegendrePoly( Nord, glPts1D, P1D_ori )

    int_weight_gl(:) = 2.0_RP / ( (1.0_RP - glPts1D(:)**2) * dP1D_ori(:,Nord+1)**2 )

    return
  end function Polynomial_GenGaussLegendrePtIntWeight

  !- private -------------------------------

  !> Calculate the N'th-order Gauss quadrature points and weights associated the Jacobi polynomial of type (alpha,beta).
!OCL SERIAL
  subroutine gen_JacobiGaussQuadraturePts( alpha, beta, N, &
      x )

    implicit none
    integer, intent(in) :: alpha
    integer, intent(in) :: beta
    integer, intent(in) :: N
    real(RP), intent(out) :: x(N+1)

    integer :: i
    real(DP) :: d(N+1), e(N)
    real(DP) :: work(2*(N+1)-2), z(N+1,N+1)
    real(DP) :: h1(N+1)
    integer :: info
    !--------------------------------------------------------------

    if (N==0) then
      x(1) = - dble(alpha - beta) / dble(alpha + beta + 2)
      return
    end if

    do i=0, N
      h1(i+1) = dble( 2*i + alpha + beta )
    end do

    do i=1, N+1
      ! Avoid 0/0 when alpha + beta = 0 and i = 1 (d(1) = 0 in this case, see below)
      if ( h1(i) /= 0D0 ) then
        d(i) = - dble(alpha**2 - beta**2) / (h1(i) * (h1(i) + 2D0))
      else
        d(i) = 0D0
      end if
    end do
    do i=1, N
      e(i) = 2D0 / (h1(i) + 2D0) &
           * sqrt( dble(i * (i + alpha + beta) * (i + alpha) * (i + beta)) &
                   / ((h1(i) + 1D0) * (h1(i) + 3D0))                       )
    end do
    if ( dble(alpha + beta) < 1D-16) d(1) = 0.0_RP
    
    call dstev( 'Vectors', N+1, d, e, z, N+1, work, info )
    x(:) = d(:) 

    return
  end subroutine gen_JacobiGaussQuadraturePts

end module scale_polynomial

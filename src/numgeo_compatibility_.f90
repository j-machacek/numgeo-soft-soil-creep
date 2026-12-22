!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! MODULE: numgeo_compatibility_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Standalone numgeo routines for stress transformations, the symmetric fourth-order identity
!> and linear systems. The stress vector uses the order [xx, yy, zz, xy, xz, yz] in three dimensions.
!
!>### History
!>* 22.12.2026, J. Machacek - Collect the numgeo utilities required by the Soft Soil Creep material model
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
module numgeo_compatibility_
  use precision_, only: rk, ik
  implicit none
  private
  public :: pi, cartesian_to_principal_stress, principal_to_cartesian_stress
  real(rk), parameter :: pi = acos(-1.0_rk)
  public :: Isym, simple_linear_solver
  real(rk), dimension(6,6), parameter :: Isym = reshape([&
    1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
    0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
    0.0_rk, 0.0_rk, 1.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
    0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.0_rk, 0.0_rk, &
    0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk, 0.0_rk, &
    0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.5_rk], &
    [6, 6])

contains

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.10.2024
  !
  !> Calculates principal stresses and directions from cartesian stress vector
  !> Based on the Eig_3 routine (Anura3D/Plaxis)
  !> Changes to the order of voigt vector notation:
  !> numgeo:         [xx, yy, zz, xy, xz, yz]
  !> Anura3D/Plaxis: [xx, yy, zz, xy, yz, xz]
  !
  !>### History
  !>* 24.10.2024, J. Machacek - Initial version
  !
  subroutine cartesian_to_principal_stress(ntens, stress, xN1, xN2, xN3, S1, S2, S3)
    implicit none
    integer, intent(in) :: ntens
    real(rk), intent(in), dimension(ntens) :: stress
    real(rk), intent(out), dimension(3) :: xN1
    real(rk), intent(out), dimension(3) :: xN2
    real(rk), intent(out), dimension(3) :: xN3
    real(rk), intent(out) :: S1
    real(rk), intent(out) :: S2
    real(rk), intent(out) :: S3

    real(rk) :: A(3, 3), V(3, 3), Tol, abs_max_s, tau, t, c, s
    real(rk) :: sign_tau, a1p, a2p, a3p, v1p, v2p, v3p, ap1, ap2, ap3
    integer :: it, itmax, i, j, k, ip, iq, is1, is2, is3, temp_it
    real(rk) :: temp_s

    ! Assign input stress tensor to 3x3 matrix A
    A = 0.0_rk
    A(1,1) = stress(1)     ! xx
    A(1,2) = stress(4)     ! xy = yx
    A(2,1) = A(1,2)        ! xy = yx
    A(2,2) = stress(2)     ! yy
    A(3,3) = stress(3)     ! zz
    if (ntens == 6) then
      A(2,3) = stress(6)   ! zy = yz
      A(3,2) = A(2,3)      ! zy = yz
      A(1,3) = stress(5)   ! zx = xz
      A(3,1) = A(1,3)      ! zx = xz
    end if

    ! Set V to identity matrix
    V = 0.0_rk
    V(1,1) = 1.0_rk
    V(2,2) = 1.0_rk
    V(3,3) = 1.0_rk

    ! Determine tolerance and initialize iteration variables
    abs_max_s = maxval(abs(A))
    Tol = 1.0d-20 * abs_max_s
    it = 0
    itmax = 50

    ! Jacobi iteration to find eigenvalues and eigenvectors
    do while (it < itmax .and. (abs(A(1,2)) + abs(A(2,3)) + abs(A(1,3))) > Tol)
      it = it + 1
      do k = 1, 3
        if (k == 1) then
          ip = 1
          iq = 2
        else if (k == 2) then
          ip = 2
          iq = 3
        else
          ip = 1
          iq = 3
        end if

        if (abs(A(ip, iq)) > 1.0d-50) then
          tau = (A(iq, iq) - A(ip, ip)) / (2.0_rk * A(ip, iq))
          sign_tau = merge(1.0_rk, -1.0_rk, tau >= 0.0_rk)
          t = sign_tau / (abs(tau) + sqrt(1.0_rk + tau * tau))
          c = 1.0_rk / sqrt(1.0_rk + t * t)
          s = t * c

          ! Update matrix A
          a1p = c * A(1,ip) - s * A(1,iq)
          a2p = c * A(2,ip) - s * A(2,iq)
          a3p = c * A(3,ip) - s * A(3,iq)
          A(1,iq) = s * A(1,ip) + c * A(1,iq)
          A(2,iq) = s * A(2,ip) + c * A(2,iq)
          A(3,iq) = s * A(3,ip) + c * A(3,iq)
          A(1,ip) = a1p
          A(2,ip) = a2p
          A(3,ip) = a3p

          ! Update matrix V
          v1p = c * V(1,ip) - s * V(1,iq)
          v2p = c * V(2,ip) - s * V(2,iq)
          v3p = c * V(3,ip) - s * V(3,iq)
          V(1,iq) = s * V(1,ip) + c * V(1,iq)
          V(2,iq) = s * V(2,ip) + c * V(2,iq)
          V(3,iq) = s * V(3,ip) + c * V(3,iq)
          V(1,ip) = v1p
          V(2,ip) = v2p
          V(3,ip) = v3p

          ! Update remaining elements of matrix A
          ap1 = c * A(ip,1) - s * A(iq,1)
          ap2 = c * A(ip,2) - s * A(iq,2)
          ap3 = c * A(ip,3) - s * A(iq,3)
          A(iq,1) = s * A(ip,1) + c * A(iq,1)
          A(iq,2) = s * A(ip,2) + c * A(iq,2)
          A(iq,3) = s * A(ip,3) + c * A(iq,3)
          A(ip,1) = ap1
          A(ip,2) = ap2
          A(ip,3) = ap3
        end if
      end do
    end do

    ! Principal values on diagonal of A
    S1 = A(1,1)
    S2 = A(2,2)
    S3 = A(3,3)

    ! Sort eigenvalues S1 <= S2 <= S3 and corresponding eigenvectors
    is1 = 1
    is2 = 2
    is3 = 3

    if (S1 > S2) then
      temp_s = S2
      S2 = S1
      S1 = temp_s
      temp_it = is2
      is2 = is1
      is1 = temp_it
    end if

    if (S2 > S3) then
      temp_s = S3
      S3 = S2
      S2 = temp_s
      temp_it = is3
      is3 = is2
      is2 = temp_it
    end if

    if (S1 > S2) then
      temp_s = S2
      S2 = S1
      S1 = temp_s
      temp_it = is2
      is2 = is1
      is1 = temp_it
    end if

    do i = 1, 3
      xN1(i) = V(i,is1) ! first column
      xN2(i) = V(i,is2) ! second column
      xN3(i) = V(i,is3) ! third column
    end do

  end subroutine cartesian_to_principal_stress


  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 24.10.2024
  !
  !> Returns the Cartesian stresses using principal stress and principal direction
  !> Based on the CarSig routine (Anura3D/Plaxis)
  !> Changes to the order of voigt vector notation:
  !> numgeo:         [11, 22, 33, 12, 13, 23]
  !> Anura3D/Plaxis: [11, 22, 33, 12, 23, 13]
  !
  !>### History
  !>* 24.10.2024, J. Machacek - Initial version
  !
  subroutine principal_to_cartesian_stress(s1, s2, s3, xN1, xN2, xN3, ntens, stress)
    implicit none
    real(rk), intent(in) :: s1
    real(rk), intent(in) :: s2
    real(rk), intent(in) :: s3
    real(rk), intent(in), dimension(3) :: xN1
    real(rk), intent(in), dimension(3) :: xN2
    real(rk), intent(in), dimension(3) :: xN3
    integer, intent(in) :: ntens
    real(rk), intent(out), dimension(ntens) :: stress

    real(rk), dimension(3, 3) :: SM, T, TT, STT
    integer :: i

    T = 0.0_rk ; SM = 0.0_rk ; TT = 0.0_rk ; STT = 0.0_rk

    ! Fill transformation (rotation) matrix
    do i = 1, 3
      T(i,1) = xN1(i)
      T(i,2) = xN2(i)
      T(i,3) = xN3(i)
      TT(1, i) = T(i,1)
      TT(2, i) = T(i,2)
      TT(3, i) = T(i,3)
    end do

    ! Initialize stress matrix
    SM = 0.0
    SM(1,1) = S1
    SM(2,2) = S2
    SM(3,3) = S3

    ! SMnew = T * SM * TT
    STT = matmul(SM,TT)
    SM = matmul(T,STT)

    ! Extract cartesian stress vector from stress matrix
    stress(1) = SM(1,1)
    stress(2) = SM(2,2)
    stress(3) = SM(3,3)
    stress(4) = SM(2,1)
    if (ntens == 6) then
      stress(5) = SM(3,1)
      stress(6) = SM(3,2)
    end if

  end subroutine principal_to_cartesian_stress

    !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
    !
    !> author: Jan Machacek, jan-machacek@outlook.com
    !> date: 02.05.2023
    !
    !> This subroutine solves a linear system of equations of size NxN
    !> using the Gaussian elimination method with partial pivoting.
    !> A and b are spoiled!
    !
    !>### History
    !>* 02.05.2023, J. Machacek - Initial version
    !>* 20.12.2026, J. Machacek - Stop before dividing by a zero pivot when info is present
    !
    subroutine simple_linear_solver(A, b, x, N, info)
      implicit none

      integer(ik)              , intent(in)    :: N  !! size of the linear system.
      real(rk), dimension(N, N), intent(inout) :: A  !! array of shape (N,N) representing the matrix of the linear system.
      real(rk), dimension(N)   , intent(inout) :: b  !! array of length N representing the right-hand side of the linear system
      real(rk), dimension(N)   , intent(out)   :: x  !! array of length N where the solution will be stored.

      integer(ik), optional    , intent(out)   :: info !! zero on success, index of a zero pivot on failure (x undefined)

      ! Local variables
      integer(ik) :: i, j, k, max_index
      real(rk) :: max_val, tmp, factor

      !
      ! Gaussian elimination with partial pivoting
      !

      if (present(info)) info = 0_ik
      do k = 1, N - 1

        ! find the pivot row
        max_index = k
        max_val = abs(A(k, k))
        do i = k + 1, N
          if (abs(A(i, k)) > max_val) then
            max_val = abs(A(i, k))
            max_index = i
          end if
        end do

        if (present(info) .and. max_val == 0.0_rk) then
          info = k
          return
        end if

        ! swap the pivot row with the current row
        if (max_index /= k) then
          do j = k, N
            tmp = A(k, j)
            A(k, j) = A(max_index, j)
            A(max_index, j) = tmp
          end do
          tmp = b(k)
          b(k) = b(max_index)
          b(max_index) = tmp
        end if

        ! eliminate the lower triangular part
        do i = k + 1, N
          factor = A(i, k) / A(k, k)
          do j = k + 1, N
            A(i, j) = A(i, j) - factor * A(k, j)
          end do
          b(i) = b(i) - factor * b(k)
        end do

      end do

      !
      ! Backward substitution to solve for x
      !

      ! initializes the last element of the solution vector x before starting
      ! the loop that solves the rest of the unknowns in reverse order.
      ! This step is required since the backward substitution process works from
      ! the last row up to the first row

      if (present(info) .and. A(N,N) == 0.0_rk) then
        info = N
        return
      end if
      x(N) = b(N) / A(N, N)

      do i = N - 1, 1, -1
        x(i) = b(i)
        do j = i + 1, N
          x(i) = x(i) - A(i, j) * x(j)
        end do
        x(i) = x(i) / A(i, i)
      end do

    end subroutine simple_linear_solver

end module numgeo_compatibility_

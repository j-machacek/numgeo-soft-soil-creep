!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! PROGRAM: verify
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Verify the UMAT interface and the creep model at a material point. The interface checks cover the
!> input, a stiffness query, plane strain and rejected increments. The model checks compare creep at
!> constant stress, compression at a constant rate and relaxation with closed-form solutions.
!
!>### History
!>* 22.12.2026, J. Machacek - Add regression tests for the standalone Soft Soil Creep UMAT
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
program verify
  use point_driver_, only: point, rk
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  implicit none
  type(point) :: initial
  real(rk) :: de(6)
  character(40) :: option

  ! lambda* = 0.05, kappa* = 0.01 and mu* = 0.002 give the exponent beta = 20
  initial%props=[0.05_rk,0.01_rk,0.002_rk,0.15_rk,0._rk,25._rk,0._rk,0._rk,1._rk,1._rk]
  initial%stress(1:3)=-100.0_rk
  de=0.0_rk
  call get_command_argument(1,option)
  if (option=='--bad-state') initial%nstatv=initial%nstatv-1
  if (option=='--bad-props') initial%props(3)=0
  if (option/='') then
    call initial%advance(de)
    stop
  end if

  call check_interface()
  call check_plane_strain()
  call check_constant_stress()
  call check_steady_compression()
  call check_relaxation()
  call check_failure()
  call check_tangent()
  print '(a)', 'PASS Soft Soil Creep material-point checks'

contains
  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> A preprocessing call only requests a tangent. Without a time increment the response is elastic.
  !> Rejected increments leave stress and state unchanged and keep a smaller request of the solver.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check the stiffness query, the elastic response and the cutback
  !
  subroutine check_interface()
    type(point) :: pt,saved
    real(rk) :: g
    integer :: i

    pt=initial
    pt%inc=0
    pt%dtime=1
    de=0
    call pt%advance(de)
    if (any(pt%state/=0) .or. any(pt%stress/=initial%stress)) error stop 'KINC=0 wrote history'

    pt=initial
    g=3*(1-2*pt%props(4))*100/(pt%props(2)*2*(1+pt%props(4)))
    call pt%advance(de)
    call near(pt%tangent(4,4),g,1.e-7_rk*g,'elastic tangent')
    de(1:3)=-0.001_rk
    call pt%advance(de)
    call near(pt%state(2),100*exp(0.003_rk/pt%props(2)),1.e-9_rk,'compression without time')
    call near(pt%state(1),100._rk,1.e-12_rk,'preconsolidation without time')

    saved=pt
    do i=1,3
      pt=saved
      de=0
      pt%dtime=1
      if (i==1) de(4)=ieee_value(0.0_rk,ieee_quiet_nan)
      if (i==2) de=1
      if (i==3) pt%dtime=ieee_value(0.0_rk,ieee_quiet_nan)
      call pt%advance(de)
      if (pt%pnewdt/=0.25_rk .or. any(pt%state/=saved%state) .or. any(pt%stress/=saved%stress)) error stop 'cutback'
      pt%pnewdt=0.1_rk
      call pt%advance(de)
      if (pt%pnewdt/=0.1_rk) error stop 'solver cutback overwritten'
    end do
  end subroutine check_interface

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Four and six stress components must give the same result for an in-plane strain path.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Compare plane strain and three-dimensional calls
  !
  subroutine check_plane_strain()
    type(point) :: pt,other
    integer :: i

    pt=initial
    pt%dtime=0.05_rk
    other=pt
    other%ntens=4
    de=[0._rk,-2.e-4_rk,0._rk,1.e-4_rk,0._rk,0._rk]
    do i=1,100
      call pt%advance(de)
      call other%advance(de)
      if (pt%pnewdt<1 .or. other%pnewdt<1) error stop 'plane strain cutback'
      call near(maxval(abs(pt%stress(1:4)-other%stress(1:4))),0._rk,1.e-6_rk,'plane strain')
      call near(maxval(abs(pt%state([1,2,3,4,6])-other%state([1,2,3,4,6]))),0._rk,1.e-6_rk,'plane strain history')
    end do
  end subroutine check_plane_strain

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Prescribe the closed-form creep strain mu* ln(1 + t/tau OCR**(-beta)). The stress must remain
  !> constant for one and ten increments, with cohesion and with the second as unit of time.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check creep at constant stress
  !
  subroutine check_constant_stress()
    type(point) :: pt
    real(rk) :: shift,rate,strain,previous
    integer :: i,k,n

    do k=0,1
      do n=1,10,9
        pt=initial
        pt%props(5)=5*k
        pt%props(10)=merge(1._rk,86400._rk,k==0)
        pt%state(1)=120
        pt%dtime=1000*pt%props(10)/n
        shift=pt%props(5)/tan(pt%props(6)*acos(-1._rk)/180)
        rate=((100+shift)/(120+shift))**20
        previous=0
        do i=1,n
          strain=pt%props(3)*log(1+rate*1000*i/n)
          de=0
          de(1:3)=-(strain-previous)/3
          previous=strain
          call pt%advance(de)
        end do
        call near(maxval(abs(pt%stress(1:3)+100)),0._rk,1.e-9_rk,'creep at constant stress')
        call near(-pt%state(6),strain,1.e-12_rk,'creep strain')
        call near(pt%state(1),(120+shift)*exp(strain/(pt%props(1)-pt%props(2)))-shift,1.e-8_rk,'preconsolidation')
      end do
    end do
  end subroutine check_constant_stress

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> In steady isotropic compression p/pp = (beta tau rate/lambda*)**(1/beta), and the stress
  !> increases by exp(ev/lambda*).
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check the influence of the strain rate
  !
  subroutine check_steady_compression()
    type(point) :: pt
    real(rk) :: rate,before
    integer :: i,k

    de=0
    de(1:3)=-1.e-4_rk
    do k=-2,4,2
      rate=0.01_rk*10._rk**k
      pt=initial
      pt%dtime=3.e-4_rk/rate
      do i=1,400
        before=pt%state(2)
        call pt%advance(de)
      end do
      call near(pt%state(2)/pt%state(1)/(20*rate/pt%props(1))**0.05_rk,1._rk,1.e-5_rk,'steady compression')
      call near(pt%state(2)/before/exp(3.e-4_rk/pt%props(1)),1._rk,1.e-6_rk,'slope of the compression line')
    end do
  end subroutine check_steady_compression

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> At constant strain creep and elastic expansion cancel and the isotropic stress has a closed-form
  !> solution. The time increments double from one to the next.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check stress relaxation
  !
  subroutine check_relaxation()
    type(point) :: pt
    real(rk) :: exponent,ratio
    integer :: i

    pt=initial
    de=0
    pt%dtime=1.e-3_rk
    do i=1,25
      call pt%advance(de)
      pt%dtime=2*pt%dtime
    end do
    exponent=20*pt%props(3)*(1/pt%props(2)+1/(pt%props(1)-pt%props(2)))
    ratio=(1+exponent*pt%time)**(-0.05_rk)
    call near(pt%state(2)/pt%state(1)/ratio,1._rk,2.e-3_rk,'relaxation')
    call near(pt%state(2)/(100*ratio**0.8_rk),1._rk,2.e-3_rk,'stress after relaxation')
  end subroutine check_relaxation

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Shear at constant volume reaches the Mohr-Coulomb surface. The strength increases with the rate.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check the failure surface and the influence of the rate on the strength
  !
  subroutine check_failure()
    type(point) :: pt
    real(rk) :: strength(2),s
    integer :: i,k

    s=sin(initial%props(6)*acos(-1._rk)/180)
    de=0
    de(1:3)=[0.5_rk,-1._rk,0.5_rk]*2.e-4_rk
    strength=0
    do k=1,2
      pt=initial
      pt%dtime=2.e-4_rk*100._rk**(2-k)
      do i=1,500
        call pt%advance(de)
        if (pt%pnewdt<1) error stop 'cutback during shearing'
        if (-pt%stress(2)*(1-s)+pt%stress(1)*(1+s)>1.e-6_rk) error stop 'outside the Mohr-Coulomb surface'
        strength(k)=max(strength(k),pt%state(3))
      end do
      call near(-pt%stress(2)*(1-s)+pt%stress(1)*(1+s),0._rk,1.e-6_rk,'failure')
      if (pt%state(7)<=0) error stop 'shear mechanism inactive'
    end do
    if (strength(2)<=1.02_rk*strength(1)) error stop 'influence of the rate on the strength'
  end subroutine check_failure

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Compare the tangent with the stress change of a small additional strain in all six components.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check the tangent during creep with rotated principal directions
  !
  subroutine check_tangent()
    type(point) :: pt,other
    real(rk) :: change(6)

    pt=initial
    pt%stress=[-60._rk,-100._rk,-70._rk,12._rk,5._rk,-8._rk]
    pt%dtime=0.5_rk
    other=pt
    de=[1._rk,-4._rk,-0.5_rk,1._rk,-2._rk,0.5_rk]*1.e-4_rk
    change=[1._rk,-0.5_rk,0.3_rk,-0.7_rk,0.4_rk,0.9_rk]*1.e-8_rk
    call pt%advance(de)
    call other%advance(de+change)
    if (pt%state(6)>=0) error stop 'no creep in the tangent check'
    call near(maxval(abs(other%stress-pt%stress-matmul(pt%tangent,change)))/maxval(abs(other%stress-pt%stress)), &
              0._rk,1.e-3_rk,'tangent')
  end subroutine check_tangent

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Check that a numerical result is finite and agrees with its reference value.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Check absolute tolerances for the reference paths
  !
  subroutine near(actual,target,tol,label)
    real(rk), intent(in) :: actual,target,tol
    character(*), intent(in) :: label

    if (.not.ieee_is_finite(actual) .or. abs(actual-target)>tol) then
      print *,label,actual,' expected ',target
      error stop 1
    end if
  end subroutine near
end program verify

!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! MODULE: point_driver_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Store stress, strain, history and tangent for one material point.
!> The advance procedure passes a strain and time increment to the same UMAT used by the solvers.
!
!>### History
!>* 22.12.2026, J. Machacek - Add the material point driver
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
module point_driver_
  use precision_, only: rk
  implicit none
  type point
    character(80) :: name='SOFT-SOIL-CREEP'
    integer :: ntens=6, nprops=10, nstatv=9, step=1, inc=1
    real(rk) :: props(10)=0, stress(6)=0, state(9)=0, strain(6)=0
    real(rk) :: tangent(6,6)=0, pnewdt=10, dtime=0, time=0
  contains
    procedure :: advance
  end type point
contains

  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Pass separate work arrays and the actual host dimensions to UMAT.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Implement a single material point increment
  !
  subroutine advance(pt,de)
    class(point), intent(inout) :: pt
    real(rk), intent(in) :: de(6)
    integer :: n,jstep(4),i
    real(rk) :: d(pt%ntens,pt%ntens),thermal(6),rate(6),sse,spd,scd,rpl,drdt
    real(rk) :: identity(3,3),t(2),field(1),coords(3)
    external :: umat
    n=pt%ntens
    if (n/=4 .and. n/=6) error stop 'Point driver requires 4 or 6 stress components'
    if (pt%nstatv<1 .or. pt%nstatv>size(pt%state)) error stop 'Point driver state size'
    if (pt%nprops<1 .or. pt%nprops>size(pt%props)) error stop 'Point driver property count'
    jstep=[pt%step,1,0,0]
    t=pt%time
    sse=0
    spd=0
    scd=0
    coords=0
    field=0
    identity=0
    do i=1,3
      identity(i,i)=1
    end do
    call umat(pt%stress,pt%state,d,sse,spd,scd,rpl,thermal,rate,drdt, &
              pt%strain,de,t,pt%dtime,0.0_rk,0.0_rk,field,field,pt%name,3,n-3,n,pt%nstatv, &
              pt%props,pt%nprops,coords,identity,pt%pnewdt,1.0_rk,identity,identity,1,1,1,1,jstep,pt%inc)
    pt%tangent(1:n,1:n)=d
    if (pt%pnewdt<1 .or. pt%inc==0) return
    pt%strain(1:n)=pt%strain(1:n)+de(1:n)
    pt%time=pt%time+pt%dtime
    pt%inc=pt%inc+1
  end subroutine advance
end module point_driver_

!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! PROGRAM: triaxial
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Triaxial compression after isotropic consolidation, drained at constant radial effective pressure
!> or undrained at constant volume. Read the material name, dimensions, properties, consolidation
!> pressure, final axial compression, duration, increment count and drainage from standard input.
!> Write the stress path and the preconsolidation pressure as comma-separated values.
!
!>### History
!>* 22.12.2026, J. Machacek - Add the drained and undrained triaxial compression test with a prescribed duration
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
program triaxial
  use point_driver_, only: point, rk
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(point) :: pt,trial
  real(rk) :: p0,axial,duration,de(6),slope,residual
  integer :: count,i,it
  character(9) :: drainage
  read(*,'(a)') pt%name
  read(*,*) pt%nprops,pt%nstatv
  if (pt%nprops<1 .or. pt%nprops>size(pt%props)) error stop 'Check the number of constants'
  read(*,*) pt%props(1:pt%nprops)
  read(*,*) p0,axial,duration,count,drainage
  if (p0<=0 .or. axial<=0 .or. duration<=0 .or. count<=0) error stop 'Use positive pressure, compression, duration and count'
  if (drainage/='drained' .and. drainage/='undrained') error stop 'Use drained or undrained'
  pt%ntens=4
  pt%stress(1:3)=-p0
  pt%dtime=duration/count
  de=0
  de(2)=-axial/count
  write(*,'(a)') 'time,axial_compression,volume_compression,p,q,precon'
  do i=1,count
    if (drainage=='undrained') then
      ! Constant volume. The change of the total stress is carried by the pore pressure.
      de(1:3)=[0.5_rk,-1.0_rk,0.5_rk]*axial/count
      call pt%advance(de)
      if (pt%pnewdt<1) error stop 'UMAT requested a cutback. Increase the increment count.'
      call output()
      cycle
    end if
    ! Re-evaluate the entire trial from the last accepted state on each Newton iteration.
    do it=1,60
      trial=pt
      de(3)=de(1)
      call trial%advance(de)
      if (trial%pnewdt<1) error stop 'UMAT requested a cutback. Increase the increment count.'
      residual=trial%stress(1)+p0
      if (abs(residual)<1.e-9_rk*p0) exit
      slope=trial%tangent(1,1)+trial%tangent(1,3)
      if (.not.ieee_is_finite(slope) .or. abs(slope)<epsilon(p0)) error stop 'Singular radial tangent'
      de(1)=de(1)-residual/slope
    end do
    if (it>60) error stop 'Confinement iteration did not converge'
    if (abs(trial%stress(3)+p0)>1.e-7_rk*p0) error stop 'Hoop pressure drift'
    pt=trial
    call output()
  end do

contains
  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Write one line of the results.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Write time, strains, invariants and preconsolidation pressure
  !
  subroutine output()
    write(*,'(5(es20.11,","),es20.11)') pt%time,-pt%strain(2),-sum(pt%strain(1:3)),pt%state(2),pt%state(3),pt%state(1)
  end subroutine output
end program triaxial

!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! SUBROUTINE: umat
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Small-strain effective stress update for Abaqus/Standard and CalculiX. Tensile stresses
!> are positive. DSTRAN contains engineering shear strains. A rejected trial leaves the
!> stress and the state variables unchanged and requests a reduction in the time increment.
!> Creep acts in every step with a time increment, also in the first equilibrium step.
!
!>### History
!>* 22.12.2026, J. Machacek - Connect the numgeo Soft Soil Creep model to the UMAT interface
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
subroutine umat(stress,statev,ddsdde,sse,spd,scd,rpl,ddsddt,drplde,drpldt, &
                stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname, &
                ndi,nshr,ntens,nstatv,props,nprops,coords,drot,pnewdt, &
                celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,jstep,kinc)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_, only: rk
  use umat_host_, only: fatal
  use material_soft_soil_creep_, only: soft_soil_creep, validate_soft_soil_creep, nprops_soft_soil_creep, &
                                      soft_soil_creep_state_indices
  implicit none
  character(80), intent(in) :: cmname
  integer, intent(in) :: ndi,nshr,ntens,nstatv,nprops,noel,npt,layer,kspt,jstep(*),kinc
  real(rk), intent(in) :: stran(ntens),dstran(ntens),time(2),dtime,temp,dtemp,predef(*),dpred(*)
  real(rk), intent(in) :: props(nprops),coords(3),drot(3,3),celent,dfgrd0(3,3),dfgrd1(3,3)
  real(rk), intent(inout) :: stress(ntens),statev(nstatv),sse,spd,scd,pnewdt
  real(rk), intent(out) :: ddsdde(ntens,ntens),rpl,ddsddt(ntens),drplde(ntens),drpldt
  character(80) :: name
  integer :: i,ns
  logical :: retry
  real(rk) :: trial(ntens),history(9)
  character(200) :: message

  ! No thermal coupling. Energies supplied by the caller are left unchanged.
  rpl=0.0_rk
  ddsddt=0.0_rk
  drplde=0.0_rk
  drpldt=0.0_rk
  ddsdde=0.0_rk
  name=adjustl(cmname)
  do i=1,len_trim(name)
    if (name(i:i)>='a' .and. name(i:i)<='z') name(i:i)=achar(iachar(name(i:i))-32)
  end do
  if (ndi/=3 .or. (ntens/=4 .and. ntens/=6) .or. nshr/=ntens-3) &
    call fatal('Use plane strain, axisymmetric or 3D solids (NDI=3, NTENS=4 or 6).',name,noel,npt)

  ns=size(soft_soil_creep_state_indices)
  if (name/='SOFT-SOIL-CREEP') call fatal('Expected SOFT-SOIL-CREEP.',name,noel,npt)
  if (nprops/=nprops_soft_soil_creep) call fatal('Expected 10 constants.',name,noel,npt)
  if (nstatv<ns) call fatal('Allocate at least 9 state variables with *DEPVAR.',name,noel,npt)
  call validate_soft_soil_creep(props,message)
  if (len_trim(message)>0) call fatal(message,name,noel,npt)
  if (statev(1)<0.0_rk) call fatal('SDV1 (preconsolidation pressure) must be nonnegative.',name,noel,npt)

  if (.not.all(ieee_is_finite(statev(1:ns)))) call fatal('Nonfinite state.',name,noel,npt)
  trial=stress
  history(1:ns)=statev(1:ns)
  retry=.not.all(ieee_is_finite(stress)) .or. .not.all(ieee_is_finite(dstran)) .or. .not.ieee_is_finite(dtime)
  if (.not.retry) then
    ! DTIME drives the creep strain. Its unit must be that of the reference time PROPS(10).
    call soft_soil_creep(trial,history,ddsdde,dstran,dtime,ntens,props,retry)
  end if
  if (.not.retry) retry=.not.all(ieee_is_finite(trial)) .or. .not.all(ieee_is_finite(history(1:ns))) &
                        .or. .not.all(ieee_is_finite(ddsdde))
  if (retry) then
    ! CalculiX can pass a negative sentinel. Keep a smaller positive host request.
    ddsdde=0.0_rk
    if (pnewdt<=0.0_rk .or. pnewdt>0.25_rk) pnewdt=0.25_rk
  else if (kinc>0) then
    ! KINC=0 is a stiffness query, never a history update.
    stress=trial
    statev(1:ns)=history(1:ns)
  end if
end subroutine umat

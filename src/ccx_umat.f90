!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! MODULE: umat_host_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Error handling for CalculiX. The include files below assemble the Soft Soil Creep UMAT
!> in dependency order for compilation as one free-form source file.
!
!>### History
!>* 22.12.2026, J. Machacek - Provide the CalculiX entry point for the numgeo Soft Soil Creep model
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
module umat_host_
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none
contains
  !=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Write the integration point diagnostic to the error stream and stop the calculation.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Report invalid material input to CalculiX
  !
  subroutine fatal(message,model,noel,npt)
    character(*), intent(in) :: message,model
    integer, intent(in) :: noel,npt
    write(error_unit,'(3a,i0,a,i0,2a)') 'numgeo UMAT [',trim(model),'] element ',noel,', point ',npt,': ',trim(message)
    error stop 1
  end subroutine fatal
end module umat_host_

include 'precision_.f90'
include 'numgeo_compatibility_.f90'
include 'material_soft_soil_creep_.f90'
include 'umat.f90'

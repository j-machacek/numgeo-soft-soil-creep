!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!                                          numgeo
!                Copyright (C) 2018-2026 Jan Machacek, Patrick Staubach
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
!
! MODULE: material_soft_soil_creep_
!
!> author: Jan Machacek, jan-machacek@outlook.com
!> date: 22.12.2026
!
! DESCRIPTION:
!> Rate-dependent Soft Soil Creep model for effective stresses in plane strain, axisymmetry and three
!> dimensions. Pressure-dependent isotropic elasticity, volumetric creep controlled by the distance to
!> the preconsolidation surface and non-associated Mohr-Coulomb shear with a tensile cut-off.
!> Stress and normal strain are tension positive at the material interface. The local return uses positive
!> compression in principal axes. All pressures, cohesion and elastic moduli use the same stress unit.
!> The reference time carries the time unit of the analysis.
!>
!> References: Vermeer and Neher (1999), Stolle, Vermeer and Bonnier (1999) and
!> PLAXIS 3D 2026.1 Material Models Manual, chapter 11, Soft Soil Creep model.
!
!>### History
!>* 22.12.2026, J. Machacek - Implement the creep model with a closed-form time integration of the creep strain
!>                          - Provide the material update through the UMAT interface
!
!=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~=~
module material_soft_soil_creep_
  use precision_, only: ik, rk
  use numgeo_compatibility_, only: pi, Isym, cartesian_to_principal_stress, principal_to_cartesian_stress, &
                                   simple_linear_solver
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: soft_soil_creep, validate_soft_soil_creep, nprops_soft_soil_creep, soft_soil_creep_state_indices

  ! Material parameters and state variables follow the native numgeo order.
  integer(ik), parameter :: nprops_soft_soil_creep = 10_ik
  integer(ik), parameter :: i_precon = 1_ik, i_p = 2_ik, i_q = 3_ik, i_peq = 4_ik, i_ocr = 5_ik
  integer(ik), parameter :: i_vol_cr = 6_ik, i_dev_pl = 7_ik, i_eur = 8_ik, i_rate = 9_ik
  integer(ik), parameter :: soft_soil_creep_state_indices(*) = [i_precon, i_p, i_q, i_peq, i_ocr, i_vol_cr, &
                                                               i_dev_pl, i_eur, i_rate]
  integer(ik), parameter :: nstate = size(soft_soil_creep_state_indices,kind=ik)

  type material_properties_ty_
    real(rk) :: lambda_star    ! modified compression index
    real(rk) :: kappa_star     ! modified swelling index
    real(rk) :: mu_star        ! modified creep index
    real(rk) :: nu             ! unloading and reloading Poisson ratio
    real(rk) :: shift          ! cohesion times cotangent of the friction angle
    real(rk) :: p_min          ! minimum pressure for the elastic stiffness
    real(rk) :: tau            ! reference time of the creep rate
    real(rk) :: beta           ! exponent (lambda*-kappa*)/mu* of the creep rate
    real(rk) :: m2             ! squared aspect ratio of the equivalent pressure ellipse
    real(rk) :: strength       ! shear intercept in the principal stress plane
    real(rk) :: normal(3)      ! gradient of the shear yield function
    real(rk) :: flow(3)        ! gradient of the plastic potential
  contains
    procedure :: collect => material_collect_properties
  end type material_properties_ty_

  ! Integration controls. Strain lengths and the perturbation scale with kappa*.
  real(rk), parameter :: max_strain_ratio = 16.0_rk, substep_ratio = 1.0_rk, perturbation = 1.0e-6_rk
  real(rk), parameter :: tolerance = 2.0e-12_rk, negligible_creep = 1.0e-13_rk
  integer(ik), parameter :: refinement_limit = 512_ik, max_iterations = 40_ik, max_backtracks = 10_ik
  integer(ik), parameter :: max_stalls = 4_ik
  integer(ik), parameter :: shear = 1_ik, tension = 2_ik

  contains

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Check the input parameters and the denominator of the normally consolidated stress relation.
  !> K0nc = 0 requests the normally consolidated earth pressure coefficient after Jaky.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Validate the indices, strength, ellipse geometry and reference time
  !
  subroutine validate_soft_soil_creep(props,message)
    implicit none

    real(rk), intent(in) :: props(nprops_soft_soil_creep)
    character(*), intent(out) :: message

    type(material_properties_ty_) :: mat

    message = ""
    if (.not. all(ieee_is_finite(props)) .or. props(1) <= props(2) .or. props(2) <= 0.0_rk .or. &
        props(3) <= 0.0_rk .or. props(4) < 0.0_rk .or. props(4) >= 0.5_rk .or. props(5) < 0.0_rk .or. &
        props(6) <= 0.0_rk .or. props(6) >= 90.0_rk .or. props(7) < 0.0_rk .or. props(7) > props(6) .or. &
        props(8) < 0.0_rk .or. props(8) >= 1.0_rk .or. props(9) <= 0.0_rk .or. props(10) <= 0.0_rk) then
      message = 'Soft-Soil-Creep requires lambda* > kappa* > 0, mu* > 0, 0 <= nu_ur < 0.5, c >= 0, ' // &
                       '0 < phi < 90, 0 <= psi <= phi (degrees), 0 <= K0nc < 1, p_min > 0 and tau > 0.'
      return
    end if
    call mat%collect(props)
    if (mat%m2 <= 0.0_rk .or. .not. ieee_is_finite(mat%m2)) then
      message = 'Soft-Soil-Creep: K0nc, nu_ur and lambda*/kappa* give an inadmissible aspect ratio M.'
      return
    end if
  end subroutine validate_soft_soil_creep

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Collect the ten input values. Angles enter in degrees. The cohesion shift has stress units.
  !> The normals refer to ordered, compression-positive principal axes.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Derive the aspect ratio, the creep exponent and the shear surface and potential
  !
  subroutine material_collect_properties(mat,props)
    implicit none

    real(rk), parameter :: rad = pi/180.0_rk
    real(rk), intent(in) :: props(nprops_soft_soil_creep)
    class(material_properties_ty_), intent(out) :: mat
    real(rk) :: sp, sd, k, ratio, den, nu

    mat%lambda_star = props(1)
    mat%kappa_star = props(2)
    mat%mu_star = props(3)
    nu = props(4)
    mat%nu = nu
    sp = sin(rad*props(6))
    sd = sin(rad*props(7))
    k = props(8)
    if (k == 0.0_rk) k = 1.0_rk-sp
    mat%p_min = props(9)
    mat%tau = props(10)
    mat%beta = (mat%lambda_star-mat%kappa_star)/mat%mu_star
    mat%shift = props(5)/tan(rad*props(6))
    mat%strength = 2.0_rk*props(5)*cos(rad*props(6))
    mat%normal = [1.0_rk-sp,0.0_rk,-1.0_rk-sp]
    mat%flow = [1.0_rk-sd,0.0_rk,-1.0_rk-sd]
    ratio = mat%lambda_star/mat%kappa_star
    den = (1.0_rk+2.0_rk*k)*(1.0_rk-2.0_rk*nu)*ratio-(1.0_rk-k)*(1.0_rk+nu)
    mat%m2 = -1.0_rk
    if (den > 0.0_rk) mat%m2 = 9.0_rk*(((1.0_rk-k)/(1.0_rk+2.0_rk*k))**2 + &
                           (1.0_rk-k)*(1.0_rk-2.0_rk*nu)*(ratio-1.0_rk)/den)
  end subroutine material_collect_properties

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Equivalent pressure p + q**2/(M**2 (p + c cot(phi))) of the current stress with the von Mises
  !> deviatoric stress q. Its contours are ellipsoids about the hydrostatic axis. The Soft Soil model uses
  !> a deviatoric stress with the shape of the friction angle instead. The lower bound regularises the
  !> divisor at the apex of the cohesionless surface. It does not limit the returned stress.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Evaluate the equivalent pressure
  !
  pure real(rk) function equivalent_pressure(mat,s) result(pe)
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: s(3)
    real(rk) :: p

    p = sum(s)/3.0_rk
    pe = p + 1.5_rk*sum((s-p)**2)/(mat%m2*max(p+mat%shift,epsilon(1.0_rk)*mat%p_min))
  end function equivalent_pressure

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Volumetric creep strain of a time increment. The growth of the preconsolidation pressure is
  !> integrated in closed form: ev = mu* ln(1 + dt/tau Rm). Rm is the time average of the overstress
  !> ratio R = (pe/pc)**beta with pc at the start. It is the logarithmic mean of the start and end
  !> values for increasing stress, exact for exponential growth, and the harmonic mean for decreasing
  !> stress, which keeps relaxation stable for any time increment. Constant stress is exact.
  !> All pressures include c cot(phi). The factor returns d(ev)/d(ln pe) / (mu* beta).
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Integrate the creep rate in closed form without overflow at large overstress
  !>                          - Average the overstress ratio over the time increment
  !
  pure subroutine creep_strain(mat,pe0,pe,pc,relative_time,ev,factor)
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: pe0, pe     !! equivalent pressure at the start and at the end
    real(rk), intent(in) :: pc          !! preconsolidation pressure at the start
    real(rk), intent(in) :: relative_time
    real(rk), intent(out) :: ev, factor
    real(rk) :: w, x, slope

    ev = 0.0_rk
    factor = 0.0_rk
    if (pe <= tiny(1.0_rk)/epsilon(1.0_rk) .or. relative_time <= 0.0_rk) return
    w = log(relative_time) + mat%beta*log(pe/pc)
    ! Add ln(Rm/R) with x = ln(R/R0). The slope is its derivative with respect to x.
    x = mat%beta*log(pe/max(pe0,1.0e-3_rk*mat%p_min))
    if (x < 0.0_rk) then
      slope = exp(max(x,-700.0_rk))
      w = w + log(2.0_rk/(1.0_rk+slope))
      slope = -slope/(1.0_rk+slope)
    else if (x < 1.0e-2_rk) then
      w = w - x*(0.5_rk-x*(1.0_rk/24.0_rk-x*x/2880.0_rk))
      slope = -0.5_rk+x*(1.0_rk/12.0_rk-x*x/720.0_rk)
    else
      w = w + log((1.0_rk-exp(-x))/x)
      slope = exp(-x)/(1.0_rk-exp(-x))-1.0_rk/x
    end if
    if (w > 0.0_rk) then
      factor = 1.0_rk/(1.0_rk+exp(-w))
      ev = mat%mu_star*(w+log(1.0_rk+exp(-w)))
    else
      factor = exp(max(w,-700.0_rk))
      ev = factor
      ! ln(1+x) loses its leading digits for small x.
      if (ev > 1.0e-5_rk) then
        ev = log(1.0_rk+ev)
      else
        ev = ev*(1.0_rk-ev*(0.5_rk-ev/3.0_rk))
      end if
      ev = mat%mu_star*ev
      factor = factor/(1.0_rk+factor)
    end if
    factor = factor*(1.0_rk+slope)
  end subroutine creep_strain

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Secant bulk modulus between two mean stresses y = p + c cot(phi). It integrates the logarithmic
  !> elastic compression exactly and contains the constant modulus below the minimum pressure.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Provide the secant bulk modulus of the stress increment
  !
  pure real(rk) function secant_bulk(mat,y0,y1) result(bulk)
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: y0, y1
    real(rk) :: a, b, x

    if (min(y0,y1) >= mat%p_min) then
      x = (y1-y0)/(y1+y0)
      if (abs(x) < 1.0e-3_rk) then
        ! (y1-y0)/ln(y1/y0) = (y1+y0)/2 * x/artanh(x)
        bulk = 0.5_rk*(y1+y0)/(1.0_rk+x*x*(1.0_rk/3.0_rk+x*x*(0.2_rk+x*x/7.0_rk)))
      else
        bulk = (y1-y0)/log(y1/y0)
      end if
    else if (max(y0,y1) <= mat%p_min) then
      bulk = mat%p_min
    else
      a = min(y0,y1)/mat%p_min
      b = max(y0,y1)/mat%p_min
      bulk = mat%p_min*(b-a)/(log(b)+1.0_rk-a)
    end if
    bulk = bulk/mat%kappa_star
  end function secant_bulk

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Update effective stresses and state variables in Voigt order. The caller supplies engineering shear strains.
  !> The first call encloses the initial stress in the preconsolidation surface. A prescribed larger
  !> preconsolidation pressure is retained. dtime = 0 gives the response without creep.
  !> On a cutback, stress and statev keep their input values. The caller discards the trial tangent.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Integrate the increment and commit the state only after the tangent succeeds
  !
  subroutine soft_soil_creep(stress,statev,dds_dde,dstrain,dtime,ntens,props,request_cutback)
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(inout) :: stress(ntens)               !! effective stress at the integration point
    real(rk), intent(inout) :: statev(:)                   !! preconsolidation, invariants, strains, modulus, rate
    real(rk), intent(out) :: dds_dde(ntens,ntens)         !! stress derivative with respect to the engineering strain
    real(rk), intent(in) :: dstrain(ntens)                !! strain increment in Voigt order
    real(rk), intent(in) :: dtime                         !! time increment in the unit of the reference time
    real(rk), intent(in) :: props(nprops_soft_soil_creep) !! lambda*, kappa*, mu*, nu_ur, c, phi, psi, K0nc, p_min, tau
    logical, intent(out) :: request_cutback               !! repeat with a smaller increment if the local path failed

    type(material_properties_ty_) :: mat
    real(rk) :: sig(ntens), start(nstate), sv(nstate), sp(ntens), sm(ntens), dv(ntens), tmp(nstate)
    real(rk) :: principal(3), v(3,3), eps, length, relative_time
    integer(ik) :: nsub, i
    logical :: ok, dummy, edge

    request_cutback = .true.
    if (ntens /= 4_ik .and. ntens /= 6_ik) then
      return
    end if
    if (size(statev,kind=ik) < nstate) then
      return
    end if
    call mat%collect(props)
    start = statev(1:nstate)
    if (start(i_precon) < 0.0_rk .or. .not. ieee_is_finite(start(i_precon))) then
      return
    end if
    if (.not. all(ieee_is_finite(stress)) .or. .not. all(ieee_is_finite(dstrain)) .or. &
        .not. ieee_is_finite(dtime)) return
    if (start(i_eur) == 0.0_rk) then
      call cartesian_to_principal_stress(ntens,stress,v(:,1),v(:,2),v(:,3),principal(1),principal(2),principal(3))
      start(i_precon) = max(start(i_precon),equivalent_pressure(mat,-principal),mat%p_min)
    end if
    relative_time = max(dtime,0.0_rk)/mat%tau
    length = sqrt(sum(dstrain(1:3)**2)+0.5_rk*sum(dstrain(4:)**2))
    if (.not. ieee_is_finite(length) .or. length > max_strain_ratio*mat%kappa_star) return
    nsub = max(1_ik,ceiling(length/(substep_ratio*mat%kappa_star),kind=ik))
    eps = perturbation*mat%kappa_star
    do
      call integrate_increment(mat,ntens,stress,start,dstrain,relative_time,nsub,sig,sv,edge,ok)
      ! Central differences include rotation of the principal directions, pressure-dependent stiffness
      ! and creep on the complete substep path. Do not perturb the initial state or subdivision.
      do i = 1_ik, ntens
        if (.not. ok) exit
        dv = dstrain
        dv(i) = dstrain(i)+eps
        call integrate_increment(mat,ntens,stress,start,dv,relative_time,nsub,sp,tmp,dummy,ok)
        if (.not. ok) exit
        dv(i) = dstrain(i)-eps
        call integrate_increment(mat,ntens,stress,start,dv,relative_time,nsub,sm,tmp,dummy,ok)
        dds_dde(:,i) = (sp-sm)/(2.0_rk*eps)
      end do
      if (ok) exit
      if (nsub >= refinement_limit) return
      nsub = 2_ik*nsub
    end do
    ! At a repeated principal stress the return may remove both in-plane deviatoric modes.
    ! Restore stiffness only in these null modes for the global equilibrium iteration.
    if (edge) call edge_tangent(sig,ntens,dds_dde,sv(i_eur)/(2.0_rk*(1.0_rk+mat%nu)))
    if (.not. all(ieee_is_finite(dds_dde))) return
    stress = sig
    statev(1:nstate) = sv
    request_cutback = .false.
  end subroutine soft_soil_creep

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> An exact edge return has zero tangent in the two in-plane deviatoric modes of the repeated principal
  !> subspace. Under traction control this would make the global operator singular. Use the elastic
  !> stiffness only in those null modes. This changes neither stress nor preconsolidation.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Apply the local edge correction of the Soft Soil tangent
  !
  subroutine edge_tangent(stress,ntens,D,G)
    implicit none

    integer(ik), intent(in) :: ntens
    real(rk), intent(in) :: stress(ntens), G
    real(rk), intent(inout) :: D(ntens,ntens)
    real(rk) :: v(3,3), s(3), a(3), b(3), mode(6,2), e(ntens), y(ntens), scale
    integer(ik) :: edge, i, j

    call cartesian_to_principal_stress(ntens,stress,v(:,1),v(:,2),v(:,3),s(1),s(2),s(3))
    edge = merge(1_ik,2_ik,s(2)-s(1) < s(3)-s(2))
    scale = max(maxval(abs(s)),tiny(1.0_rk))
    if (s(edge+1)-s(edge) > 1.0e-9_rk*scale) return
    a = v(:,edge)
    b = v(:,edge+1)
    mode(1:3,1) = a*a-b*b
    mode(4:6,1) = a([1,1,2])*a([2,3,3])-b([1,1,2])*b([2,3,3])
    mode(1:3,2) = 2.0_rk*a*b
    mode(4:6,2) = a([1,1,2])*b([2,3,3])+b([1,1,2])*a([2,3,3])
    do i = 1_ik, 2_ik
      e = mode(1:ntens,i)
      e(4:) = 2.0_rk*e(4:)
      y = matmul(D,e)
      if (abs(dot_product(e,y)) > 1.0e-5_rk*G) cycle
      do j = 1_ik, ntens
        D(:,j) = D(:,j) + G*mode(1:ntens,i)*mode(j,i)
      end do
    end do
  end subroutine edge_tangent

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Integrate a prescribed number of equal strain and time increments from the same starting state.
  !> Each increment uses the secant bulk modulus of its own stress change. The scalar secant iteration
  !> on this modulus encloses the implicit correction for creep and shear failure in principal axes.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Accumulate creep compaction and plastic shear strain along the substeps
  !
  subroutine integrate_increment(mat,ntens,s0,sv0,dstrain,relative_time,nsub,sig,sv,edge,ok)
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    integer(ik), intent(in) :: ntens, nsub
    real(rk), intent(in) :: s0(ntens), sv0(nstate), dstrain(ntens), relative_time
    real(rk), intent(out) :: sig(ntens), sv(nstate)
    logical, intent(out) :: edge, ok
    real(rk) :: unit(ntens), trial(ntens), v(3,3), tr(3), s(3), pc, epsv, gamma
    real(rk) :: dt, ratio, y0, pe0, bulk, bulk_old, gap, gap_old, slope, target
    integer(ik) :: j, it
    logical :: corrected, pooled

    sig = s0
    sv = sv0
    edge = .false.
    ok = .false.
    dt = relative_time/real(nsub,rk)
    ! Two times the shear modulus over the bulk modulus for a constant Poisson ratio.
    ratio = 3.0_rk*(1.0_rk-2.0_rk*mat%nu)/(1.0_rk+mat%nu)
    ! Stress increment of an elastic step per unit bulk modulus. Isym contains one half in the shear rows.
    unit = ratio*matmul(Isym(1:ntens,1:ntens),dstrain)
    unit(1:3) = unit(1:3) + (1.0_rk-ratio/3.0_rk)*sum(dstrain(1:3))
    unit = unit/real(nsub,rk)
    do j = 1_ik, nsub
      y0 = -sum(sig(1:3))/3.0_rk + mat%shift
      call cartesian_to_principal_stress(ntens,sig,v(:,1),v(:,2),v(:,3),tr(1),tr(2),tr(3))
      pe0 = equivalent_pressure(mat,-tr)
      bulk = secant_bulk(mat,y0,y0)
      bulk_old = 0.0_rk
      gap_old = 0.0_rk
      do it = 1_ik, max_iterations
        trial = sig + bulk*unit
        if (.not. all(ieee_is_finite(trial))) return
        call cartesian_to_principal_stress(ntens,trial,v(:,1),v(:,2),v(:,3),tr(1),tr(2),tr(3))
        tr = -tr
        call corrector(mat,bulk,ratio*bulk,tr,pe0,sv(i_precon),dt,s,pc,epsv,gamma,corrected,pooled,ok)
        if (.not. ok) return
        ok = .false.
        target = secant_bulk(mat,y0,sum(s)/3.0_rk+mat%shift)
        gap = target-bulk
        if (abs(gap) <= 1.0e-13_rk*bulk) exit
        if (it == max_iterations) return
        slope = -1.0_rk
        if (it > 1_ik .and. bulk /= bulk_old) slope = (gap-gap_old)/(bulk-bulk_old)
        ! The gap decreases with the modulus. Use the fixed-point step otherwise.
        if (slope > -0.1_rk) slope = -1.0_rk
        bulk_old = bulk
        gap_old = gap
        bulk = max(bulk-gap/slope,0.05_rk*bulk)
        if (bulk == bulk_old) exit
      end do
      sig = trial
      if (corrected) call principal_to_cartesian_stress(-s(1),-s(2),-s(3),v(:,1),v(:,2),v(:,3),ntens,sig)
      edge = edge .or. pooled
      sv(i_precon) = pc
      sv(i_vol_cr) = sv(i_vol_cr)-epsv
      sv(i_dev_pl) = sv(i_dev_pl)+gamma
    end do
    sv(i_p) = sum(s)/3.0_rk
    sv(i_q) = sqrt(1.5_rk*sum((s-sv(i_p))**2))
    sv(i_peq) = equivalent_pressure(mat,s)
    sv(i_ocr) = pc/max(sv(i_peq),mat%p_min*epsilon(1.0_rk))
    sv(i_eur) = 3.0_rk*(1.0_rk-2.0_rk*mat%nu)*max(sv(i_p)+mat%shift,mat%p_min)/mat%kappa_star
    sv(i_rate) = 0.0_rk
    y0 = sv(i_peq)+mat%shift
    if (y0 > 0.0_rk) sv(i_rate) = mat%mu_star/mat%tau*exp(min(mat%beta*log(y0/(pc+mat%shift)),700.0_rk))
    ok = all(ieee_is_finite(sig)) .and. all(ieee_is_finite(sv))
  end subroutine integrate_increment

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Implicit correction of the elastic trial stress for creep, Mohr-Coulomb failure and tensile cut-off.
  !> Creep acts at every stress. The shear plane and the cut-off form the active set. The four
  !> stress-like unknowns are p, the creep multiplier times K, and the shear and cut-off multipliers
  !> times 2G. A singular local system rejects the current active set.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Solve the creep equation and the active consistency conditions
  !
  subroutine corrector(mat,bulk,g2,tr,pe0,pc0,relative_time,s,pc,epsv,gamma,corrected,pooled,ok)
    implicit none

    type(material_properties_ty_), intent(in) :: mat
    real(rk), intent(in) :: bulk, g2, tr(3), pe0, pc0, relative_time
    real(rk), intent(out) :: s(3), pc, epsv, gamma
    logical, intent(out) :: corrected, pooled, ok
    integer(ik), parameter :: n = 4_ik
    real(rk) :: tol, y(n), r(n), jac(n,n), delta(n), trial(n), r1(n), rhs(n), step, mag, f(2), ev, factor
    integer(ik) :: pass, branch, mode, first, it, ls, info
    logical :: accepted, active(2), creeping

    tol = tolerance*max(mat%p_min,maxval(abs(tr)),mat%shift)
    corrected = .true.
    f = [dot_product(mat%normal,tr)-mat%strength, -tr(3)]
    first = sum(merge([shear,tension],0_ik,f>tol))

    ! The first pass leaves creep out. Its result stands if the creep strain at the returned stress is
    ! negligible. This covers dt = 0, heavily overconsolidated states and stresses close to the apex.
    do pass = 1_ik, 2_ik
      creeping = pass == 2_ik
      do branch = -1_ik, shear+tension
        mode = branch
        if (branch == -1_ik) mode = first
        if (branch == first) cycle
        active = btest(mode,[0_ik,1_ik])
        if (.not. creeping .and. mode == 0_ik) then
          if (first /= 0_ik) cycle
          s = tr
          y = 0.0_rk
          pooled = .false.
          accepted = .true.
        else
          call solve(accepted)
        end if
        if (.not. accepted) cycle
        gamma = 2.0_rk*max(y(3),0.0_rk)/g2
        if (creeping) then
          ok = .true.
          return
        end if
        call creep_strain(mat,pe0+mat%shift,equivalent_pressure(mat,s)+mat%shift,pc0+mat%shift,relative_time, &
                          ev,factor)
        if (ev > negligible_creep*mat%kappa_star) exit
        epsv = 0.0_rk
        pc = pc0
        corrected = mode /= 0_ik
        ok = .true.
        return
      end do
    end do
    ok = .false.

  contains

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Damped Newton iteration for one active set. The volumetric creep rate is compressive only inside the
  !> critical state line q = M (p + c cot(phi)). The first creep multiplier relaxes the trial stress into
  !> this range. The residual has kinks where a principal stress edge becomes active. If the line search
  !> stalls there, a few full steps are accepted. The converged stress must satisfy both failure conditions.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Solve the local equations for one active set
  !
    subroutine solve(found)
      implicit none

      logical, intent(out) :: found
      logical :: valid
      real(rk) :: u, q
      integer(ik) :: stalled

      found = .false.
      stalled = 0_ik
      y = 0.0_rk
      y(1) = max(0.0_rk,sum(tr)/3.0_rk)
      if (creeping) then
        u = max(y(1)+mat%shift,epsilon(1.0_rk)*mat%p_min)
        q = sqrt(1.5_rk*sum((tr-sum(tr)/3.0_rk)**2))
        call creep_strain(mat,pe0+mat%shift,u,pc0+mat%shift,relative_time,ev,factor)
        y(2) = max(0.0_rk,q/(0.95_rk*sqrt(mat%m2)*u)-1.0_rk)*u*mat%m2*bulk/(3.0_rk*g2) + &
               min(bulk*ev,0.5_rk*u)
      end if
      call residual(y,r,jac,valid)
      if (.not. valid) return
      do it = 1_ik, max_iterations
        mag = maxval(abs(r))
        if (mag <= tol) then
          if (minval(y(2:)) < -tol .or. maxval(f) > 4.0_rk*tol) return
          found = .true.
          return
        end if
        rhs = -r
        call simple_linear_solver(jac,rhs,delta,n,info)
        if (info /= 0_ik) return
        if (.not. all(ieee_is_finite(delta))) return
        step = 1.0_rk
        do ls = 1_ik, max_backtracks
          trial = y + step*delta
          call residual(trial,r1,jac,valid)
          if (valid .and. maxval(abs(r1)) < mag) exit
          step = 0.5_rk*step
        end do
        if (ls > max_backtracks) then
          stalled = stalled+1_ik
          if (stalled > max_stalls) return
          trial = y + delta
          call residual(trial,r1,jac,valid)
          if (.not. valid) return
        end if
        y = trial
        r = r1
      end do
    end subroutine solve

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Evaluate stress, creep strain and failure conditions at the candidate multipliers. The creep flow is
  !> radial in the deviatoric plane: it divides the deviatoric stress left by the shear and cut-off flow by
  !> theta. Differentiate the principal stresses with respect to the four unknowns. Inactive rows fix a
  !> multiplier at zero.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Form the residual and its Jacobian for one active set
  !
    subroutine residual(x,res,j,good)
      implicit none

      real(rk), intent(in) :: x(n)
      real(rk), intent(out) :: res(n), j(n,n)
      logical, intent(out) :: good
      real(rk) :: ratio, u, c, theta, qw, q, z, b, h, mean, pe
      real(rk) :: dw(3,n), dev(3), dmean(n), dtheta(n), dq(n), db(n), ds(3,n), flow(3)
      integer(ik) :: i

      good = .false.
      pooled = .false.
      res = huge(1.0_rk)
      ratio = g2/bulk
      u = max(x(1)+mat%shift,epsilon(1.0_rk)*mat%p_min)
      if (creeping .and. x(1)+mat%shift <= 0.0_rk) return

      ! Stress after the shear and cut-off flow, before creep. Projection onto S1 >= S2 >= S3 pools
      ! adjacent violated eigenvalues and their derivatives. The pooled flow lies in the normal cone at a
      ! triaxial edge. Both flows close a gap between neighbours, so equal values count as violated: the
      ! first Newton step at zero multipliers then has the derivative of the pooled state.
      flow = mat%flow+(1.0_rk/ratio-1.0_rk/3.0_rk)*sum(mat%flow)
      dw(:,1:2) = 0.0_rk
      dw(:,3) = -flow
      dw(:,4) = 1.0_rk/ratio-1.0_rk/3.0_rk
      dw(3,4) = dw(3,4)+1.0_rk
      s = tr+matmul(dw(:,3:4),x(3:4))
      if (any(active)) then
        if (s(1) <= s(2)+tol) then
          call project_edge(1_ik,2_ik,dw)
          if (s(2) <= s(3)+tol) call project_edge(1_ik,3_ik,dw)
        else if (s(2) <= s(3)+tol) then
          call project_edge(2_ik,3_ik,dw)
          if (s(1) <= s(2)+tol) call project_edge(1_ik,3_ik,dw)
        end if
      end if
      mean = sum(s)/3.0_rk
      dmean = sum(dw,dim=1)/3.0_rk
      dev = s-mean
      do i = 1_ik, 3_ik
        dw(i,:) = dw(i,:)-dmean
      end do
      qw = sqrt(1.5_rk*sum(dev**2))

      ! Radial relaxation by creep.
      theta = 1.0_rk
      dtheta = 0.0_rk
      b = 1.0_rk
      db = 0.0_rk
      h = 0.0_rk
      q = qw
      dq = 0.0_rk
      if (creeping) then
        c = 3.0_rk*ratio/mat%m2
        theta = 1.0_rk+c*x(2)/u
        if (theta <= 0.0_rk) return
        dtheta(1:2) = c*[-x(2)/u,1.0_rk]/u
        q = qw/theta
        if (qw > 0.0_rk) dq = 1.5_rk*matmul(dev,dw)/(qw*theta)
        dq = dq-q*dtheta/theta
        z = q/u
        h = 2.0_rk*z/mat%m2
        b = 1.0_rk-z*z/mat%m2
        if (b <= 0.0_rk) return
        db = -h*dq/u
        db(1) = db(1)+h*z/u
      end if
      s = dev/theta+x(1)
      do i = 1_ik, n
        ds(:,i) = dw(:,i)/theta-dev*dtheta(i)/theta**2
      end do
      ds(:,1) = ds(:,1)+1.0_rk
      epsv = x(2)*b/bulk
      pc = (pc0+mat%shift)*exp(min(epsv/(mat%lambda_star-mat%kappa_star),300.0_rk))-mat%shift
      f = [dot_product(mat%normal,s)-mat%strength,-s(3)]

      res(1) = x(1)-mean+x(2)*b
      j(1,:) = -dmean+x(2)*db
      j(1,1) = j(1,1)+1.0_rk
      j(1,2) = j(1,2)+b
      if (creeping) then
        pe = u+q*z/mat%m2
        call creep_strain(mat,pe0+mat%shift,pe,pc0+mat%shift,relative_time,ev,factor)
        res(2) = x(2)*b-bulk*ev
        factor = bulk*mat%mu_star*mat%beta*factor/max(pe,tiny(1.0_rk)/epsilon(1.0_rk))
        j(2,:) = x(2)*db-factor*h*dq
        j(2,1) = j(2,1)-factor*b
        j(2,2) = j(2,2)+b
      else
        res(2) = x(2)
        j(2,:) = 0.0_rk
        j(2,2) = 1.0_rk
      end if
      res(3:4) = f
      j(3,:) = matmul(mat%normal,ds)
      j(4,:) = -ds(3,:)
      do i = 3_ik, 4_ik
        if (active(i-2)) cycle
        res(i) = x(i)
        j(i,:) = 0.0_rk
        j(i,i) = 1.0_rk
      end do
      good = all(ieee_is_finite(res)) .and. all(ieee_is_finite(j))
    end subroutine residual

  !=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~~=~
  !
  !> author: Jan Machacek, jan-machacek@outlook.com
  !> date: 22.12.2026
  !
  !> Project an unordered principal stress pair or triple onto its common value. The same projection
  !> is applied to the stress derivatives so the Newton matrix follows the active edge.
  !
  !>### History
  !>* 22.12.2026, J. Machacek - Enforce principal stress order at an edge or the apex
  !
    subroutine project_edge(lo,hi,dw)
      implicit none

      integer(ik), intent(in) :: lo,hi
      real(rk), intent(inout) :: dw(3,n)
      integer(ik) :: k
      real(rk) :: row(n)

      pooled = .true.
      s(lo:hi) = sum(s(lo:hi))/real(hi-lo+1_ik,rk)
      row = sum(dw(lo:hi,:),dim=1)/real(hi-lo+1_ik,rk)
      do k = lo, hi
        dw(k,:) = row
      end do
    end subroutine project_edge

  end subroutine corrector

end module material_soft_soil_creep_

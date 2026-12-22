# Material parameters

## Abaqus material card

```text
*Material, name=SOFT-SOIL-CREEP
*Depvar
9
*User Material, constants=10, unsymm
0.05, 0.01, 0.002, 0.15, 1., 25., 0., 0.,
1., 1.
```

The entries use kPa and days. The name of the material must be `SOFT-SOIL-CREEP`.

| Position | Symbol | Input |
|---:|:---|:---|
| 1 | $\lambda^*$ | Modified compression index, greater than $\kappa^*$ |
| 2 | $\kappa^*$ | Modified swelling index, positive |
| 3 | $\mu^*$ | Modified creep index, positive |
| 4 | $\nu_{ur}$ | Poisson's ratio for unloading and reloading, from 0 to below 0.5 |
| 5 | $c$ | Effective cohesion, not negative |
| 6 | $\varphi$ | Effective friction angle in degrees, between 0 and 90 |
| 7 | $\psi$ | Dilatancy angle in degrees, from 0 to $\varphi$ |
| 8 | $K_0^{nc}$ | Earth pressure coefficient of the normally consolidated soil, below 1. Zero selects $1-\sin\varphi$ |
| 9 | $p_{min}$ | Lower bound of the mean stress in the stiffness and of the initial preconsolidation pressure, positive |
| 10 | $\tau$ | Reference time: **one day in the time unit of the analysis**, positive |

!!! warning "Unit of time"
    The UMAT uses the time increment of the solver. Enter `1.` for an analysis in days and `86400.` for an analysis in seconds. With `1.` in an analysis in seconds, creep is 86400 times too fast.

!!! note "Creep index"
    With the secondary compression index $C_\alpha$ (change of the void ratio per decade of time) $\mu^* = C_\alpha / (2.3\,(1+e))$. The exponent $\beta = (\lambda^*-\kappa^*)/\mu^*$ is usually between 10 and 30.

## Every step takes time

Creep acts in every step with a time increment. The step time of a `*Static` step is a real duration. For a first equilibrium step choose a short duration, e.g. `1.e-6` days.

## Initial state

The initial stresses and the preconsolidation pressure $p_p$ are prescribed before the first step.

```text
*Initial Conditions, type=STRESS
SOIL, -57.738, -57.738, -100., 0., 0., 0.
*Initial Conditions, type=SOLUTION
SOIL, 110.4, 0., 0., 0., 0., 0., 0.
0., 0.
```

$p_p$ is the first state variable. Leave the other values at zero. If $p_p$ is smaller than the equivalent pressure of the initial stress, or not given, the model uses the equivalent pressure. For a vertical preconsolidation stress $\sigma_p$ it is

$$
p_p = p + \frac{q^2}{M^2\,(p+c\cot\varphi)}, \qquad p = \frac{1+2K_0^{nc}}{3}\,\sigma_p, \qquad q = (1-K_0^{nc})\,\sigma_p .
$$

$$
M^2 = 9\left[\left(\frac{1-K_0^{nc}}{1+2K_0^{nc}}\right)^2 + \frac{(1-K_0^{nc})(1-2\nu_{ur})(\lambda^*/\kappa^*-1)}{(1+2K_0^{nc})(1-2\nu_{ur})\lambda^*/\kappa^*-(1-K_0^{nc})(1+\nu_{ur})}\right]
$$

!!! tip "Initial overconsolidation"
    A normally consolidated soil creeps with the rate $\mu^*/\tau$ from the beginning, also without load. In natural deposits creep has gone on for a long time. An overconsolidation ratio of 1.2 to 1.4 avoids unrealistic initial settlements.

## State variables

| SDV | Meaning |
|---:|---|
| 1 | Preconsolidation pressure $p_p$ |
| 2 | Mean effective stress $p$, positive in compression |
| 3 | Deviatoric stress $q = \sqrt{3J_2}$ |
| 4 | Equivalent pressure $p_{eq}$ |
| 5 | Overconsolidation ratio $p_p/p_{eq}$, below 1 during fast loading |
| 6 | Volumetric creep strain, negative in compression |
| 7 | Plastic shear strain at failure |
| 8 | Stiffness for unloading and reloading $E_{ur} = 3K(1-2\nu_{ur})$ |
| 9 | Volumetric creep rate at the end of the increment |

[Theory](theory.md) · [Fortran source](https://github.com/j-machacek/numgeo-soft-soil-creep/blob/main/src/material_soft_soil_creep_.f90)

# Soft Soil Creep theory

The model describes soft soils whose deformation depends on time. The strain rate has three parts: elastic strains follow every change of the effective stress, creep strains develop at any stress, and plastic strains occur at failure. Compression has no yield surface. Stresses are effective stresses and, on this page, positive in compression.

<figure class="ng-system">
<a href="benchmarks/theory-concept.svg" title="Open the figure"><img src="benchmarks/theory-concept.svg" alt="Compression in one load step with creep, and compression lines for different durations of loading"></a>
<figcaption>Left: compression in one oedometer step with consolidation and creep. Right: longer loading gives a lower compression line. Creep at constant stress increases the preconsolidation stress.</figcaption>
</figure>

## Elasticity

$$
K = \frac{\max(p + c\cot\varphi,\ p_{min})}{\kappa^*}, \qquad G = \frac{3\,(1-2\nu_{ur})}{2\,(1+\nu_{ur})}\,K
$$

## Equivalent pressure

The mean stress $p$ and the deviatoric stress $q = \sqrt{3J_2}$ are combined in the equivalent pressure

$$
p_{eq} = p + \frac{q^2}{M^2\,(p + c\cot\varphi)} .
$$

Lines of constant $p_{eq}$ are ellipses. Their aspect ratio $M$ follows from $K_0^{nc}$, $\nu_{ur}$ and $\lambda^*/\kappa^*$, so that primary oedometric compression proceeds with $\sigma_h/\sigma_v \approx K_0^{nc}$. The preconsolidation pressure $p_p$ is the size of the ellipse that belongs to the stress history.

<figure class="ng-system">
<a href="benchmarks/theory-surfaces.svg" title="Open the figure"><img src="benchmarks/theory-surfaces.svg" alt="Ellipses of the equivalent pressure and of the preconsolidation pressure with the Mohr–Coulomb line, and sections in the deviatoric plane"></a>
<figcaption>Left: current stress, equivalent pressure and preconsolidation pressure. Right: sections in the deviatoric plane.</figcaption>
</figure>

## Creep rate

$$
\dot\varepsilon_v^c = \frac{\mu^*}{\tau} \left(\frac{p_{eq} + c\cot\varphi}{p_p + c\cot\varphi}\right)^\beta , \qquad \beta = \frac{\lambda^*-\kappa^*}{\mu^*}
$$

The direction of the creep strain is perpendicular to the ellipse through the current stress. Creep increases the preconsolidation pressure,

$$
p_p + c\cot\varphi = (p_{p0} + c\cot\varphi)\,\exp\left(\frac{\varepsilon_v^c}{\lambda^*-\kappa^*}\right),
$$

and therefore slows down with time. The reference time $\tau$ is one day, the duration of the load steps of a standard oedometer test.

<figure class="ng-system">
<a href="benchmarks/theory-rate.svg" title="Open the figure"><img src="benchmarks/theory-rate.svg" alt="Lines of equal creep rate in the p–q plane and dependence of the rate on the overconsolidation"></a>
<figcaption>For β = 20 the creep rate decreases to 2.6 % at an overconsolidation of 1.2 and to 0.1 % at 1.4.</figcaption>
</figure>

At constant stress the creep strain is

$$
\varepsilon_v^c = \mu^* \ln\left(1 + \frac{t}{\tau}\left(\frac{p_{eq} + c\cot\varphi}{p_{p0} + c\cot\varphi}\right)^\beta\right).
$$

<figure class="ng-system">
<a href="benchmarks/theory-constant-stress.svg" title="Open the figure"><img src="benchmarks/theory-constant-stress.svg" alt="Creep strain and overconsolidation over time for four initial overconsolidation ratios"></a>
<figcaption>Creep at constant stress. Lines: closed-form solution, circles: numgeo.</figcaption>
</figure>

In compression with a constant rate, a tenfold rate gives a higher stress at the same strain.

<figure class="ng-system">
<a href="benchmarks/theory-strain-rates.svg" title="Open the figure"><img src="benchmarks/theory-strain-rates.svg" alt="Compression curves for different strain rates"></a>
<figcaption>Compression with constant rate of strain.</figcaption>
</figure>

## Failure

Failure is described by the Mohr–Coulomb surface with $c$, $\varphi$ and the dilatancy angle $\psi$, and by a cut-off at zero tensile stress. Both are perfectly plastic. Creep continues at failure.

## Time integration

The increase of $p_p$ within an increment is integrated in closed form with an average of the creep rate,

$$
\Delta\varepsilon_v^c = \mu^* \ln\left(1 + \frac{\Delta t}{\tau}\,\bar R\right) .
$$

Creep at constant stress is therefore exact for any size of the increment. The return to the failure surfaces is solved simultaneously. Large strain increments are divided. The tangent is computed by central differences of the complete update and is not symmetric.

## Literature

- P. A. Vermeer, H. P. Neher (1999). *A soft soil model that accounts for creep.* Beyond 2000 in Computational Geotechnics, Balkema, 249–261.
- D. F. E. Stolle, P. A. Vermeer, P. G. Bonnier (1999). *A consolidation model for a creeping clay.* Canadian Geotechnical Journal 36(4), 754–759.
- *PLAXIS 3D 2026.1 Material Models Manual*. Seequent, 2026.

[Material parameters and state variables](material.md) · [Fortran source](https://github.com/j-machacek/numgeo-soft-soil-creep/blob/main/src/material_soft_soil_creep_.f90) · [numgeo documentation](https://j-machacek.github.io/numgeo/dev/)

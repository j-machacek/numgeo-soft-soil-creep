# PLAXIS SoilTest

The model in numgeo was compared with the Soft Soil Creep model of PLAXIS 2026.1 in 24 laboratory tests with 25 700 increments. The largest difference of a stress component is **5.5 kPa or 0.88 %** of the largest stress of the test. It decreases in proportion to the size of the increments in PLAXIS. The UMAT uses the same source code; [eight of the tests](verification.md) were repeated with it.

## Creep and relaxation

<figure class="ng-system">
<a href="benchmarks/oedometer.svg" title="Open the figure"><img src="benchmarks/oedometer.svg" alt="Load steps with creep, load step for three overconsolidation ratios and relaxation"></a>
<figcaption>Clay in the oedometer. Left: load steps with creep. Centre: load step from 100 to 120 kPa for three overconsolidation ratios. Right: relaxation at constant strain.</figcaption>
</figure>

## Influence of the strain rate

<figure class="ng-system">
<a href="benchmarks/rates.svg" title="Open the figure"><img src="benchmarks/rates.svg" alt="Oedometric compression at three rates, simple shear and relaxation"></a>
<figcaption>Clay. Left: compression within 100 days, 1 day and 0.01 days. Centre: simple shear. Right: relaxation at constant shear strain.</figcaption>
</figure>

## Undrained triaxial tests on Haney clay

The rates are those of the tests of Vaid & Campanella (1977), the parameters those of the PLAXIS verification manual.

<figure class="ng-system">
<a href="benchmarks/undrained.svg" title="Open the figure"><img src="benchmarks/undrained.svg" alt="Undrained triaxial tests on Haney clay at three rates in compression and extension, and undrained creep"></a>
<figcaption>Consolidation at 500 kPa, rates of 0.00094, 0.15 and 1.10 % per minute. Right: undrained creep at q = 250 kPa.</figcaption>
</figure>

| Rate (%/min) | Compression, numgeo (kPa) | Compression, PLAXIS (kPa) | Extension, numgeo (kPa) | Extension, PLAXIS (kPa) |
|---:|---:|---:|---:|---:|
| 0.00094 | 343.4 | 344.3 | 327.3 | 327.5 |
| 0.15 | 416.5 | 417.5 | 396.9 | 397.3 |
| 1.10 | 449.4 | 450.4 | 427.9 | 428.5 |

## Drained triaxial tests and rotation of the principal stresses

<figure class="ng-system">
<a href="benchmarks/other.svg" title="Open the figure"><img src="benchmarks/other.svg" alt="Drained triaxial tests and a test with rotation of the principal stresses"></a>
<figcaption>Material 4 with cohesion and dilatancy. Right: compression, shearing and horizontal compression with reversed shear strain.</figcaption>
</figure>

## Size of the increments in PLAXIS

Largest stress difference in per cent of the largest stress:

| Test | 250 increments | 1000 increments | 4000 increments |
|---|---:|---:|---:|
| Haney clay, undrained extension, 0.15 % per minute | 3.66 | 0.87 | 0.16 |
| Clay, simple shear at constant vertical stress | 1.76 | 0.44 | 0.11 |
| Clay, oedometric compression in one day | 0.39 | 0.10 | 0.03 |

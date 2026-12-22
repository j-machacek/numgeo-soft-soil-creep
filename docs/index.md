---
hide:
  - navigation
  - toc
---

<div class="ng-intro">
<div>
<div class="eyebrow">numgeo · Constitutive models</div>
<h1>Soft Soil Creep</h1>
<p class="lead">Fortran UMAT for Abaqus/Standard and CalculiX. Secondary compression, influence of the strain rate and stress relaxation of clay, silt and peat.</p>
<div class="links">
<a class="md-button md-button--primary" href="material.html">Material parameters</a>
<a class="md-button" href="abaqus.html">Abaqus</a>
<a class="md-button" href="calculix.html">CalculiX</a>
</div>
</div>
<figure class="ng-hero">
<a href="theory.html"><img src="benchmarks/theory-concept.svg" alt="Compression of one load step over time and compression lines for different durations of loading"></a>
<figcaption>Creep under constant stress and the increase of the preconsolidation stress it causes.</figcaption>
</figure>
</div>

## Verification and validation

<div class="ng-cards">
<a href="verification.html"><span>CalculiX, numgeo and PLAXIS</span><strong>8 UMAT tests</strong></a>
<a href="validation.html"><span>PLAXIS SoilTest</span><strong>24 stress paths</strong></a>
<a href="problems.html#one-dimensional-compression-test"><span>PLAXIS 2D</span><strong>Compression test</strong></a>
<a href="problems.html#embankment-on-soft-clay"><span>PLAXIS 2D</span><strong>Embankment</strong></a>
</div>

The model without creep is available in the repository [numgeo-soft-soil](https://j-machacek.github.io/numgeo-soft-soil/).

[Source code](https://github.com/j-machacek/numgeo-soft-soil-creep) · [Theory](theory.md) · [Reproduce the results](reproduce.md) · [BSD 3-Clause license](https://github.com/j-machacek/numgeo-soft-soil-creep/blob/main/LICENSE)

[Jan Machaček](mailto:jan-machacek@outlook.com) · [numgeo](https://www.numgeo.de/) · Provided without warranty.

# Boundary value problems

These problems were calculated with **native numgeo**, which contains the same model as this UMAT, and with PLAXIS 2D 2026.1. They were not repeated in Abaqus or CalculiX. The input files are in the [data archive](benchmarks/data.zip).

## One-dimensional compression test

The load on a sample of 1 cm height is doubled every day from 10 to 640 kPa and then kept constant for 100 days. In variant A each load is applied within one day, in variant B at once, followed by consolidation. The example is taken from the verification manual of PLAXIS.

<figure class="ng-system">
<a href="benchmarks/compression.svg" title="Open the figure"><img src="benchmarks/compression.svg" alt="Compression test with load steps of one day and creep"></a>
<figcaption>Left: first seven days. Centre: compression at the end of the load steps. Right: creep at 640 kPa.</figcaption>
</figure>

| Compression after 107 days (%) | numgeo | PLAXIS |
|---|---:|---:|
| Variant A | 33.46 | 33.54 |
| Variant B | 33.45 | 34.26 (element size factor 0.2), 33.87 (0.08) |

## Settlement of a clay layer

A clay layer of 10 m thickness is loaded by 50 kPa within 30 days. The settlement is calculated for 11 000 days.

<figure class="ng-system">
<a href="benchmarks/layer.svg" title="Open the figure"><img src="benchmarks/layer.svg" alt="Settlement and excess pore water pressure of the clay layer"></a>
<figcaption>After the end of loading creep increases the excess pore water pressure at the base further.</figcaption>
</figure>

## Embankment on soft clay

A load of 40 kPa acts on a crust of 1.5 m and 8 m of soft clay. The calculation is repeated with Soft Soil to show the influence of creep.

<figure class="ng-system">
<a href="benchmarks/embankment.svg" title="Open the figure"><img src="benchmarks/embankment.svg" alt="Settlement, excess pore water pressure and horizontal displacement with Soft Soil Creep and Soft Soil"></a>
<figcaption>After 30 years the settlement with creep is twice as large as without.</figcaption>
</figure>

| After 11 000 days | Model | numgeo | PLAXIS |
|---|---|---:|---:|
| Settlement, centre (m) | Soft Soil Creep | 0.689 (0.670) | 0.671 |
| Settlement, toe (m) | Soft Soil Creep | 0.213 (0.206) | 0.206 |
| Largest horizontal displacement below the toe (mm) | Soft Soil Creep | 63.8 (61.0) | 61.1 |
| Settlement, centre (m) | Soft Soil | 0.323 (0.312) | 0.312 |

## Self-weight in numgeo

The settlements of layer and embankment are 3 to 4 % larger in numgeo than in PLAXIS. This is not caused by the soil model: in a geometrically linear analysis numgeo computes the density from the current porosity but integrates over the initial volume, so that the weight of the soil increases when it is compressed. PLAXIS keeps the unit weight constant. The dashed lines and the values in brackets were calculated with a test version of numgeo with constant density.

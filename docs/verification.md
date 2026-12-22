# CalculiX, numgeo and PLAXIS

Eight laboratory tests were calculated with the UMAT in CalculiX 2.24 (two C3D8 elements), with native numgeo (one element) and with PLAXIS SoilTest 2026.1, with the same strain, stress and time increments. The increments of the UMAT and of numgeo are identical, so that the results must agree to the printed digits.

<figure class="ng-system">
<a href="benchmarks/calculix.svg" title="Open the figure"><img src="benchmarks/calculix.svg" alt="Eight laboratory tests with numgeo, CalculiX and PLAXIS"></a>
<figcaption>Lines: numgeo, crosses: CalculiX with the UMAT, circles: PLAXIS SoilTest. Not all increments are shown.</figcaption>
</figure>

| Test | Path | Difference CalculiX – numgeo (kPa) | Difference CalculiX – PLAXIS (kPa) | Related to the largest stress (%) |
|---|---|---:|---:|---:|
| `clay_steps` | oedometer, 100 → 200 → 100 → 300 kPa with creep, 211 days | 0.0005 | 0.087 | 0.03 |
| `clay_ocr_130` | oedometer, 100 → 120 kPa at OCR = 1.3, 1000 days | 0.0001 | 0.002 | 0.00 |
| `clay_crs_day` | oedometric compression by 8 % in one day | 0.0005 | 0.57 | 0.10 |
| `clay_relax` | compression by 4 %, relaxation for 1111 days | 0.0005 | 1.23 | 0.41 |
| `clay_dss_cu` | shearing by 15 % at constant volume, relaxation for 10 days | 0.0001 | 0.82 | 0.82 |
| `haney_cu_mid` | undrained compression by 12 % in 80 minutes | 1.21 | 1.90 | 0.26 |
| `stiff_cd` | drained triaxial compression by 10 % in one day | 0.0005 | 0.22 | 0.07 |
| `stiff_rotate` | compression, shearing and reversal with rotation of the principal stresses | 0.0005 | 0.41 | 0.18 |

The table lists the largest difference of any stress component at any printed increment. In the test `haney_cu_mid` the UMAT is loaded at constant volume, while numgeo and PLAXIS use a slightly compressible pore water.

Parameters: clay $\lambda^*=0.05$, $\kappa^*=0.01$, $\mu^*=0.002$, $\nu_{ur}=0.15$, $c=1$ kPa, $\varphi=25°$, $\psi=0$; Haney clay 0.105, 0.016, 0.004, 0.15, 0, 32°, 0, $K_0^{nc}=0.61$; Material 4 0.085, 0.018, 0.004, 0.2, 10 kPa, 30°, 5°, $K_0^{nc}=0.55$.

## Material point tests

`tests/run.py` compiles both entry points and compares the UMAT with closed-form solutions:

- creep strain and preconsolidation pressure at constant stress, with and without cohesion, in days and in seconds,
- compression with constant rate over six orders of magnitude of the rate,
- relaxation over $3\cdot10^4$ days,
- shearing to failure and influence of the rate on the strength,
- agreement of plane strain and three-dimensional calls,
- consistency of the tangent,
- unchanged stress and state after a rejected increment.

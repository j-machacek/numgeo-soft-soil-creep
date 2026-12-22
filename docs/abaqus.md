# Abaqus/Standard

The batch file runs two tests and checks the results against numgeo. **Both jobs still await a run with a licensed Abaqus installation.** The Abaqus entry point has been compiled with GNU Fortran and passes the material point tests; the same model passes the finite element tests in [CalculiX](calculix.md).

| Job | Model | Test |
|---|---|---|
| `ssc_oedometer` | two C3D8 elements | load step from 100 to 200 kPa in one day, creep until day 100 |
| `ssc_triaxial` | one CAX4 element | drained compression by 5 % in half a day at 100 kPa lateral pressure |

## Run both tests

Use a Windows command prompt in which Abaqus finds a supported Intel Fortran compiler. The setup can be checked with `abaqus verify -user_std`.

```bat
run_abaqus_tests.bat
```

For a certain version use e.g. `run_abaqus_tests.bat abq2024`. The results are written to `runs`. Look for **PASS** beside each job and `Failed jobs: 0` at the end. In case of an error see `*-launch.log`, `.msg`, `.dat` and `*-check.log`.

## Run one job

```bat
mkdir work
abaqus python tools\bundle.py work\user.for
copy examples\abaqus\ssc_oedometer.inp work
cd work
abaqus job=ssc_oedometer user=user.for interactive
abaqus python ..\tests\check_results.py ssc_oedometer.odb
```

`user.for` contains all source files and begins with the Intel directive `!DIR$ FREEFORM`. For compilers that ignore it, select free-form compilation (`/free` on Windows, `-free` with Intel Fortran on Linux).

## Own models

1. Copy the [material card](material.md) and keep the material name. Use solid elements with three normal stresses: plane strain, axisymmetric or three-dimensional.
2. Choose $\tau$ in the time unit of the model.
3. Start from effective stresses in equilibrium and prescribe the preconsolidation pressure.
4. Use `NLGEOM=NO`, `UNSYMM` on the material and `UNSYMM=YES` on the step. Allow automatic time increments: if the local iteration fails, the UMAT keeps stress and state and requests a smaller increment.
5. Limit the time increment during loading. Increments can grow strongly while the load is constant.

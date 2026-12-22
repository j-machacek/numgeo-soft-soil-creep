# CalculiX

The UMAT uses the Abaqus interface of CalculiX for small strains and is linked with the solver. The examples and [eight further tests](verification.md) were run with **CalculiX 2.24** and GNU Fortran.

## Link the UMAT

Use the source code of [CalculiX 2.24](https://github.com/Dhondtguido/CalculiX/tree/v2.24/src) with the Makefile configured for your system. Run the following commands in the `src` directory of CalculiX.

```sh
repo=/path/to/numgeo-soft-soil-creep
gfortran -O2 -frecursive -fopenmp -c "$repo/src/ccx_umat.f90" -o umat.o
make
```

`umat.o` replaces the object of the supplied file `umat.f`. If the Makefile compiles `umat.f` again, replace its rule by the command above.

## Run the examples

```sh
python tests/run.py --ccx /path/to/CalculiX
```

The script runs the material point tests and both examples and checks the results. It needs Python 3.9 or later and GNU Fortran. Single jobs:

```sh
cd examples/calculix
ccx -i ssc_oedometer
python ../../tests/check_results.py ssc_oedometer.dat
```

## Material definition

CalculiX selects the interface with the prefix `ABAQUS` and removes it before the call of the UMAT. Use the complete name in `*Material` and `*Solid Section`.

```text
*Material, name=ABAQUSSOFT-SOIL-CREEP
*Depvar
9
*User Material, constants=10
0.05, 0.01, 0.002, 0.15, 1., 25., 0., 0.,
1., 1., 0.
```

The last number of the second line is the temperature. The initial stresses are given for every integration point:

```text
*Initial Conditions, type=STRESS
1, 1, -57.738, -57.738, -100., 0., 0., 0.
```

CalculiX uses the symmetric part of the tangent. Close to failure this can require more iterations.

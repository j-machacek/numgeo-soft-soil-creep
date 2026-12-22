# Reproduce the results

[Source code](https://github.com/j-machacek/numgeo-soft-soil-creep/archive/refs/heads/main.zip) · [Results and input files](benchmarks/data.zip)

## UMAT tests

```sh
python tests/run.py
python tests/run.py --ccx /path/to/ccx
```

The first command needs GNU Fortran. The second also runs both examples with a [CalculiX build that contains the UMAT](calculix.md).

## Comparison with numgeo and PLAXIS

```sh
python -m pip install numpy matplotlib
python benchmarks/evaluate.py --plots
python benchmarks/evaluate.py --ccx /path/to/ccx --numgeo /path/to/numgeo
```

The first call checks the archived results and draws the figures in `runs/benchmarks`. The switches repeat the eight CalculiX tests and the 24 numgeo tests in temporary directories. numgeo must contain the model `Soft-Soil-Creep`. The CalculiX input files are written by `benchmarks/decks.py`.

## Abaqus

```bat
run_abaqus_tests.bat
```

See [Abaqus/Standard](abaqus.md).

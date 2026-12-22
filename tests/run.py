#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Compile and test both UMAT entry points without an Abaqus installation
"""Run with Python 3.9+ from any directory. Requires GNU Fortran on PATH."""
import argparse
import csv
import io
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FLAGS = ['gfortran', '-std=f2008', '-O2', '-frecursive', '-fcheck=all',
         '-ffpe-trap=invalid,zero,overflow', '-ffree-form']
TRIAXIAL_Q = {'triaxial': 380.455234}


def run(cmd, **kwargs):
    return subprocess.run(cmd, check=True, text=True, **kwargs)


def test_points():
    # The XIT stub is used only here. Never link it into a solver.
    run([sys.executable, ROOT / 'tools/bundle.py', 'user.for'])
    point = ROOT / 'tools/point_driver_.f90'
    for host in ('abaqus', 'calculix'):
        sources = ['user.for', ROOT / 'tests/xit.f90'] if host == 'abaqus' else [ROOT / 'src/ccx_umat.f90']
        exe = Path.cwd() / (host + '.exe')
        run(FLAGS + sources + [point, ROOT / 'tests/verify.f90', '-o', exe])
        run([exe])
        if host == 'calculix':
            for option in ('--bad-state', '--bad-props'):
                failure = subprocess.run([exe, option], text=True, capture_output=True)
                if failure.returncode == 0 or 'numgeo UMAT' not in failure.stderr:
                    raise RuntimeError('No diagnostic for ' + option)
    run(FLAGS + [ROOT / 'src/ccx_umat.f90', point, ROOT / 'tools/triaxial.f90', '-o', 'triaxial.exe'])
    for name, reference in TRIAXIAL_Q.items():
        data = (ROOT / 'examples' / (name + '.txt')).read_text()
        result = run([Path.cwd() / 'triaxial.exe'], input=data, stdout=subprocess.PIPE)
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        if len(rows) != 1000 or not math.isclose(float(rows[-1]['q']), reference, abs_tol=0.0001):
            raise RuntimeError('Unexpected triaxial result for ' + name)
        print('PASS %s, final q = %.6f kPa' % (name, float(rows[-1]['q'])))


def test_solver(ccx):
    for deck in sorted((ROOT / 'examples/calculix').glob('*.inp')):
        shutil.copyfile(deck, deck.name)
        result = run([ccx, '-i', deck.stem], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if 'Job finished' not in result.stdout or '*ERROR' in result.stdout:
            raise RuntimeError(result.stdout[-2000:])
        run([sys.executable, ROOT / 'tests/check_results.py', deck.stem + '.dat'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ccx', type=Path, help='Also test a CalculiX executable linked with this UMAT')
    args = parser.parse_args()
    ccx = args.ccx.resolve(strict=True) if args.ccx else None
    previous = Path.cwd()
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            test_points()
            if ccx:
                test_solver(ccx)
        finally:
            os.chdir(previous)

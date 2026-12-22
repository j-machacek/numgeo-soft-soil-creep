# author: Jan Machacek, jan-machacek@outlook.com
# 22.12.2026, J. Machacek - Check the archived results, optionally repeat the solver runs
"""Check the results in docs/benchmarks/data.zip. The switches repeat the finite element runs.

    python benchmarks/evaluate.py [--ccx CCX] [--numgeo NUMGEO] [--plots] [--out FOLDER]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import zipfile

import numpy as np

import decks

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/'docs/benchmarks/data.zip'
COMPONENTS = ('sxx', 'syy', 'szz', 'sxy')


def check(ok, label):
    if not ok:
        raise ValueError(label)


def table(path):
    data = np.genfromtxt(path, delimiter=',', names=True)
    check(all(np.isfinite(data[n]).all() for n in data.dtype.names), path)
    return data


def solve(executable, deck, folder, ccx):
    """Run in a new directory, so that old output cannot pass a check."""
    binary = shutil.which(str(executable))
    check(binary, f'{executable} not found')
    folder.mkdir(parents=True)
    shutil.copyfile(deck, folder/'a.inp')
    args = ['-i', 'a'] if ccx else ['inp=a', 'out=a', 'ncpus=1']
    run = subprocess.run([str(Path(binary).resolve()), *args], cwd=folder, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=600)
    log = run.stdout.decode(errors='replace')
    if ccx:
        check(run.returncode == 0 and 'Job finished' in log, f'{deck}\n{log[-1000:]}')
        return folder/'a.dat'
    check(re.search('suc+essfully terminated', (folder/'a.sta').read_text(errors='replace'), re.I), f'{deck}\n{log[-1000:]}')
    return folder/'a-print-out'


def read_ccx(path):
    """Time, mean of stress, strain and state over the 16 points, largest deviation of a stress from the mean."""
    text = path.read_text(errors='replace')
    pattern = r'(?m)^ *(stresses|strains|internal state variables) \(elem,.*?and time\s+(\S+) *$'
    blocks = list(re.finditer(pattern, text))
    data, times = {}, {}
    for i, block in enumerate(blocks):
        name, time = block.groups()
        words = text[block.end():blocks[i+1].start() if i+1 < len(blocks) else len(text)].split()
        width = 11 if name.startswith('internal') else 8
        # The heading of the next increment may follow the 16 records.
        a = np.array(words[:16*width], dtype=float).reshape(16, width)
        check(np.array_equal(a[:, :2], [[e, g] for e in (1, 2) for g in range(1, 9)]), f'{path}: integration points')
        data.setdefault(name, []).append(a[:, 2:])
        times.setdefault(name, []).append(float(time))
    check(len(times) == 3 and all(t == times['stresses'] for t in times.values()), str(path))
    s, e, v = (np.array(data[n]) for n in ('stresses', 'strains', 'internal state variables'))
    return np.array(times['stresses']), s.mean(1), e.mean(1), v.mean(1), np.abs(s-s.mean(1)[:, None]).max()


def archive_ccx(path, target):
    """Store a CalculiX result with one line per printed increment."""
    t, s, e, v, spread = read_ccx(path)
    check(spread < 0.01, f'{path}: stresses are not uniform')
    names = ('day', 'sxx', 'syy', 'szz', 'sxy', 'exx', 'eyy', 'ezz', 'gxy', 'precon', 'ev_creep')
    # CalculiX prints tensorial shear strains.
    a = np.c_[t, s[:, :4], e[:, :3], 2*e[:, 3], v[:, 0], v[:, 5]]
    np.savetxt(target, a, delimiter=',', fmt='%.9g', comments='', header=','.join(names))


def at(data, name, days):
    """Value at given times. The step starts are contained in the tables of numgeo and PLAXIS."""
    return np.interp(days, data['day'], data[name])


def element_tests(root):
    rows = []
    for path in sorted((root/'elements').glob('*.csv')):
        d = table(path)
        diff = np.array([d['numgeo_'+c]-d['plaxis_'+c] for c in COMPONENTS])
        peak, scale = np.abs(diff).max(), max(np.abs(d['plaxis_'+c]).max() for c in COMPONENTS)
        check(peak < 0.01*scale, path.stem)
        rows.append(dict(test=path.stem, increments=len(d), difference_kPa=round(float(peak), 4), percent=round(float(100*peak/scale), 4)))
    check(len(rows) == 24, 'number of element tests')
    return rows


def ccx_tests(root):
    rows = []
    for name in decks.TESTS:
        c, d = table(root/'calculix'/f'{name}.csv'), table(root/'elements'/f'{name}.csv')
        inside = c['day'] >= d['day'][0]
        c = c[inside]
        scale = max(np.abs(d['plaxis_'+k]).max() for k in COMPONENTS)
        row = dict(test=name, printed=len(c))
        for other in ('numgeo', 'plaxis'):
            peak = max(np.abs(c[k]-at(d, f'{other}_{k}', c['day'])).max() for k in COMPONENTS)
            row[other+'_kPa'], row[other+'_percent'] = round(float(peak), 4), round(float(100*peak/scale), 4)
        rows.append(row)
    return rows


def save(path, rows):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ccx', type=Path, help='CalculiX executable linked with the UMAT')
    parser.add_argument('--numgeo', type=Path, help='numgeo executable with Soft-Soil-Creep')
    parser.add_argument('--plots', action='store_true', help='draw the figures')
    parser.add_argument('--out', type=Path, default=HERE.parent/'runs/benchmarks')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)/'data'
        with zipfile.ZipFile(DATA) as archive:
            archive.extractall(root)
        with ThreadPoolExecutor(4) as pool:
            if args.ccx:
                jobs = {n: pool.submit(solve, args.ccx, HERE/'calculix'/f'{n}.inp', Path(work)/'ccx'/n, True) for n in decks.TESTS}
                for n, job in jobs.items():
                    archive_ccx(job.result(), root/'calculix'/f'{n}.csv')
            if args.numgeo:
                jobs = {p.stem: pool.submit(solve, args.numgeo, p, Path(work)/'numgeo'/p.stem, False)
                        for p in sorted((root/'elements').glob('*.inp'))}
                for n, job in jobs.items():
                    a = np.loadtxt(job.result()/'SOIL_ip_1.dat', skiprows=2)
                    d = table(root/'elements'/f'{n}.csv')
                    points = 1 if n.startswith('haney') else 8
                    s = a[:, 1:].reshape(len(a), points, -1)[:, :, 3:7]
                    check(len(a) == len(d) and max(np.abs(s[:, :, i]-d['numgeo_'+c][:, None]).max()
                                                   for i, c in enumerate(COMPONENTS)) < 0.01, f'{n}: numgeo differs from the archive')
                print(f'numgeo: {len(jobs)} element tests agree with the archive')
        rows, paired = element_tests(root), ccx_tests(root)
        save(args.out/'elements.csv', rows)
        save(args.out/'calculix.csv', paired)
        worst = max(rows, key=lambda r: r['percent'])
        print(f"numgeo and PLAXIS: {len(rows)} tests, {sum(r['increments'] for r in rows)} increments, "
              f"largest difference {worst['difference_kPa']} kPa or {worst['percent']} % ({worst['test']})")
        for r in paired:
            print('CalculiX %-14s %4d states, difference to numgeo %.4f kPa (%.4f %%), to PLAXIS %.4f kPa (%.3f %%)'
                  % (r['test'], r['printed'], r['numgeo_kPa'], r['numgeo_percent'], r['plaxis_kPa'], r['plaxis_percent']))
            check(r['numgeo_percent'] < 0.2 and r['plaxis_percent'] < 1, r['test'])
        if args.plots:
            import figures
            figures.draw(root, args.out)
    print('PASS')


if __name__ == '__main__':
    main()

# author: Jan Machacek, jan-machacek@outlook.com
# 22.12.2026, J. Machacek - Write the CalculiX input files of the laboratory tests
"""Write the laboratory tests as CalculiX input files: python benchmarks/decks.py [FOLDER]."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
# lambda*, kappa*, mu*, nu_ur, c, phi, psi, K0nc, p_min, tau. Stress in kPa, time in days.
SOIL = {'clay': (0.05, 0.01, 0.002, 0.15, 1., 25., 0., 0., 1., 1.),
        'haney': (0.105, 0.016, 0.004, 0.15, 0., 32., 0., 0.61, 1., 1.),
        'stiff': (0.085, 0.018, 0.004, 0.2, 10., 30., 5., 0.55, 1., 1.)}
K = 100*0.57738173825930047        # initial horizontal stress with K0 = 1 - sin(25 deg)
# Preconsolidation pressure p_p for a vertical preconsolidation stress of 130 kPa in clay
OCR130 = 110.40280913829736
# name: (soil, initial xx yy zz, p_p, stress-controlled axes, output frequency, [(increments, days, {component: increment})])
# Stresses in kPa, strains without unit, tension positive, y vertical. gxy is the engineering shear strain.
HOLD = [(200, 9., {}), (200, 90., {})]
TESTS = {
    'clay_steps': ('clay', (-K, -100., -K), 0., 'yy', 5,
                   [(400, 1., {'yy': -100.})]+HOLD+[(200, 1., {'yy': 100.}), (200, 10., {}), (400, 1., {'yy': -200.})]+HOLD),
    'clay_ocr_130': ('clay', (-K, -100., -K), OCR130, 'yy', 5, [(400, 1., {'yy': -20.})]+HOLD+[(200, 900., {})]),
    'clay_crs_day': ('clay', (-K, -100., -K), 0., '', 5, [(1000, 1., {'yy': -0.08})]),
    'clay_relax': ('clay', (-K, -100., -K), 0., '', 5,
                   [(500, 0.01, {'yy': -0.04})]+[(100, 10.**i, {}) for i in range(-2, 4)]),
    'clay_dss_cu': ('clay', (-K, -100., -K), 0., '', 5, [(1000, 0.1, {'xy': 0.15}), (200, 10., {})]),
    'haney_cu_mid': ('haney', (-500.,)*3, 0., '', 5, [(1000, 0.0556, {'xx': 0.06, 'yy': -0.12, 'zz': 0.06})]),
    'stiff_cd': ('stiff', (-100.,)*3, 0., 'xx zz', 5, [(1000, 1., {'yy': -0.1})]),
    'stiff_rotate': ('stiff', (-100., -150., -100.), 0., '', 5,
                     [(300, 0.1, {'yy': -0.015}), (400, 0.1, {'xy': 0.03}),
                      (400, 1., {'xx': -0.015, 'yy': 0.01, 'xy': -0.03})]),
}
NODES = [(x, y, z) for z in (0., 0.5, 1.) for x, y in ((0., 0.), (1., 0.), (1., 1.), (0., 1.))]
FACE = {'xx': 'P4', 'yy': 'P5'}    # faces x = 1 and y = 1. The face z = 1 belongs to element 2 only.


def number(value):
    return f'{value:.12g}'


def deck(name):
    soil, start, precon, control, frequency, phases = TESTS[name]
    out = ['*Heading', f'numgeo | Soft Soil Creep | {name} | kPa, m, days',
           '** Author: Jan Machacek, jan-machacek@outlook.com', '*Node']
    out += [f'{i}, {x:g}, {y:g}, {z:g}' for i, (x, y, z) in enumerate(NODES, 1)]
    out += ['*Element, type=C3D8, elset=SOIL', '1, 1,2,3,4,5,6,7,8', '2, 5,6,7,8,9,10,11,12', '*Elset, elset=UPPER', '2']
    out += ['*Solid Section, elset=SOIL, material=ABAQUSSOFT-SOIL-CREEP', ',', '*Material, name=ABAQUSSOFT-SOIL-CREEP',
            '*Depvar', '9', '*User Material, constants=10',
            '** Final field is the temperature in CalculiX. It is not a UMAT constant.',
            ', '.join(number(v) for v in SOIL[soil][:8]), ', '.join(number(v) for v in SOIL[soil][8:])+', 0.']
    out.append('*Initial Conditions, type=STRESS')
    out += [f'{e}, {p}, '+', '.join(number(v) for v in start)+', 0., 0., 0.' for e in (1, 2) for p in range(1, 9)]
    if precon:
        out.append('*Initial Conditions, type=SOLUTION')
        out += [f'{e}, {p}, {number(precon)}, 0., 0., 0., 0.\n0., 0., 0., 0.' for e in (1, 2) for p in range(1, 9)]
    stress = dict(zip(('xx', 'yy', 'zz'), start))
    strain = dict.fromkeys(('xx', 'yy', 'zz', 'xy'), 0.)
    steps = []
    for k, (n, days, change) in enumerate(phases, 1):
        steps += [f'*Step, inc={10*n}', '*Static', ', '.join(number(v) for v in (days/n, days, days/n*1e-3, days/n))]
        loads = []
        for c in ('xx', 'yy', 'zz'):
            if c in control:
                old, stress[c] = stress[c], stress[c]+change.get(c, 0.)
                out += [f'*Amplitude, name=S{k}{c.upper()}', f'0., {number(-old)}, {number(days)}, {number(-stress[c])}']
                loads += [f'*Dload, op=NEW, amplitude=S{k}{c.upper()}' if not loads else f'*Dload, amplitude=S{k}{c.upper()}',
                          'UPPER, P2, 1.' if c == 'zz' else f'SOIL, {FACE[c]}, 1.']
            else:
                strain[c] += change.get(c, 0.)
        strain['xy'] += change.get('xy', 0.)
        steps.append('*Boundary')
        for i, (x, y, z) in enumerate(NODES, 1):
            for j, (c, r) in enumerate((('xx', x), ('yy', y), ('zz', z)), 1):
                if r and c in control:
                    continue
                u = strain[c]*r+(strain['xy']*y if j == 1 else 0.)
                steps.append(f'{i}, {j}, {j}, {number(u)}')
        steps += loads+[f'*El Print, elset=SOIL, frequency={frequency}', 'S, E, SDV', '*End Step']
    return '\n'.join(out+steps)+'\n'


if __name__ == '__main__':
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE/'calculix'
    folder.mkdir(parents=True, exist_ok=True)
    for test in TESTS:
        (folder/f'{test}.inp').write_text(deck(test), encoding='utf-8', newline='\n')
        print(test)

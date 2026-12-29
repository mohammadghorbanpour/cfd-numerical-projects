"""Benchmark ladder: every solver on both problems, vs the verified GS
references.  Saves results/bench_ladder.txt."""
import numpy as np
import time
import port_p2 as P2
import port_adv as PA

case = P2.build_case()
C = case
ref = np.load('results/fields.npz')
levels = PA.build_levels(case)
active1, wallsets = PA.build_pressure_sets(case)
S = P2.pressure_source(ref['psi'], case['solid'], case['iW'], case['jW'],
                       case['ax'], case['bx'], case['cx'], case['ay'], case['by'], case['cy'],
                       case['dxm'], case['dxp'], case['dym'], case['dyp'], case['X'], case['Y'])

rows = []

def bench_psi_zeta(tag, method, omega=1.0, rho_cycle=None, extra=''):
    t0 = time.perf_counter()
    r = PA.solve_psi_zeta_adv(case, method, omega, rho_cycle=rho_cycle,
                              levels=levels, maxiter=60000, tol=1e-6, quiet=True)
    t = time.perf_counter() - t0
    dp = np.abs(r['psi'] - ref['psi']).max()
    dz = np.abs(r['zeta'] - ref['zeta']).max()
    rows.append(('psi-zeta', tag + extra, r['iters'], t, dp, dz, r['err']))
    print(f"psi-zeta {tag+extra:24s}: {r['iters']:6d} iters {t:6.1f}s  "
          f"max|dpsi|={dp:.2e} max|dzeta|={dz:.2e} err={r['err']:.1e}")

def bench_pressure(tag, method, omega=1.0, rho_cycle=None, extra=''):
    t0 = time.perf_counter()
    r = PA.solve_pressure_adv(case, S, method, omega, rho_cycle=rho_cycle,
                              levels=levels, active1=active1, wallsets=wallsets,
                              maxiter=60000, tol=1e-6, quiet=True)
    t = time.perf_counter() - t0
    dp = np.abs(r['p'] - ref['p']).max()
    rows.append(('pressure', tag + extra, r['iters'], t, dp, float('nan'), r['err']))
    print(f"pressure {tag+extra:24s}: {r['iters']:6d} iters {t:6.1f}s  "
          f"max|dp|={dp:.2e} err={r['err']:.1e}")

print("=" * 78)
print("psi-zeta outer loop (reference: point GS, 28206 outer iters)")
print("=" * 78)
bench_psi_zeta('point GS (w=1)', 'point', 1.0)
bench_psi_zeta('SLOR-xy', 'slor-xy', 1.0, extra=' w=1.0')
bench_psi_zeta('SLOR-xy', 'slor-xy', 1.7, extra=' w=1.7')
bench_psi_zeta('SLOR-xy', 'slor-xy', 1.9, extra=' w=1.9')
bench_psi_zeta('ADI', 'adi', 1.0, np.array([1e7]), extra=' rho=1e7+clean')
bench_psi_zeta('MG', 'mg', 1.0, extra=' V(2,2)/outer')

print()
print("=" * 78)
print("pressure Poisson (reference: point GS, 29006 iters)")
print("=" * 78)
bench_pressure('point GS (w=1)', 'point', 1.0)
bench_pressure('point SOR', 'point', 1.6, extra=' w=1.6')
bench_pressure('SLOR-x', 'slor-x', 1.0, extra=' w=1.0')
bench_pressure('SLOR-x', 'slor-x', 1.7, extra=' w=1.7')
bench_pressure('SLOR-x', 'slor-x', 1.9, extra=' w=1.9')
bench_pressure('ADI', 'adi', 0, PA.adi_params(case, C['solid'], m=6, rhomin=1e4),
               extra=' m=6 rhomin=1e4')
bench_pressure('MG', 'mg', 0, extra=' V(2,2)')

with open('results/bench_ladder.txt', 'w') as fh:
    fh.write(f"{'problem':10s} {'solver':28s} {'iters':>7s} {'time_s':>8s} "
             f"{'max|dpsi/dp|':>13s} {'max|dzeta|':>11s} {'final err':>10s}\n")
    for prob, tag, it, t, d1, d2, err in rows:
        fh.write(f"{prob:10s} {tag:28s} {it:7d} {t:8.1f} {d1:13.2e} "
                 f"{d2:11.2e} {err:10.1e}\n")
print("\nsaved results/bench_ladder.txt")

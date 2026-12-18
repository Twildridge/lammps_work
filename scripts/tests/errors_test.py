"""lib/errors.py on series with a known answer (2026-12-18); the counterpart of Allen and Tildesley's Code 8.5
(error_calc.f90), which also generates a stochastic series with a prescribed correlation time.

A first-order autoregressive series x(i+1) = a x(i) + noise, a = exp(-1/t_c), has c(tau) = a^tau and the statistical
inefficiency s = (1 + a) / (1 - a) exactly.  Asserted:
  1. the FFT correlation function equals the direct sum of eq. (8.5) (A&T: 'these equations are exact');
  2. s from block averages returns the known s, and agrees with the integrated correlation function;
  3. the interval of the run average contains the true mean in about 95 % of the runs;
  4. the fluctuation error of eq. (8.26) matches the scatter of <dA^2> over many runs;
  5. a window of a few correlation times is flagged as short.

Run:  python scripts/tests/errors_test.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lib'))
import errors as er  # noqa: E402


def ar1(n, tc, seed):
    r = np.random.default_rng(seed)
    a = np.exp(-1.0 / tc)
    e = r.normal(size=n) * np.sqrt(1 - a * a)
    x = np.empty(n)
    x[0] = r.normal()
    for i in range(1, n):
        x[i] = a * x[i - 1] + e[i]
    return x


def main():
    ok = True

    def check(name, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"  {'ok  ' if cond else 'FAIL'} {name}: {detail}")

    # 1. FFT against the direct sum
    x = ar1(400, 5.0, 0)
    d = x - x.mean()
    direct = np.array([np.sum(d[:len(d) - k] * d[k:]) / (len(d) - k) for k in range(60)])
    c = er.tcf(x)
    check('FFT = direct correlation function', np.allclose(c[:60], direct / direct[0], atol=1e-10),
          f'max difference {np.max(np.abs(c[:60] - direct / direct[0])):.1e}')

    # 2-3. known s and coverage
    for n, tc in ((5000, 5.0), (1000, 2.0)):
        a = np.exp(-1.0 / tc)
        s_true = (1 + a) / (1 - a)
        R = [er.run_average(ar1(n, tc, k)) for k in range(200)]
        s = np.array([r['s'] for r in R])
        st = np.array([r['s_tcf'] for r in R])
        cov = np.mean([abs(r['mean']) < r['half'] for r in R])
        check(f's, {n} samples, t_c = {tc:g}', abs(np.mean(s) / s_true - 1) < 0.08 and abs(np.mean(st) / s_true - 1) < 0.10,
              f'true {s_true:.2f}, block averages {np.mean(s):.2f} (scatter {np.std(s):.2f}), correlation function {np.mean(st):.2f}')
        check('  coverage of the 95 % interval', 0.90 <= cov <= 0.98, f'{cov:.3f}')
        check('  runs converged', np.mean([r['converged'] for r in R]) > 0.95, f"{np.mean([r['converged'] for r in R]):.2f}")

    # 4. fluctuations, eq. (8.26)
    n, tc = 4000, 5.0
    a = np.exp(-1.0 / tc)
    F = [er.fluctuation(ar1(n, tc, 500 + k)) for k in range(200)]
    scatter, pred = np.std([f['var'] for f in F]), np.mean([f['sem'] for f in F])
    check('fluctuation error, eq. (8.26)', abs(pred / scatter - 1) < 0.2, f'predicted {pred:.4f}, scatter over runs {scatter:.4f}')

    # 5. short window
    R = [er.run_average(ar1(120, 15.0, 900 + k)) for k in range(50)]
    check('short window flagged', np.mean([r['short'] for r in R]) > 0.9, f"{np.mean([r['short'] for r in R]):.2f} of the runs")

    print('errors_test:', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())

"""Tests of CNO in Python. Run:  python tests/test_cno.py   (or pytest)
The comparisons with MATLAB read f23_values_matlab.csv, eng_values_matlab.csv and cec_values_matlab.csv, which test_kit.m
writes."""
import math, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); PY = os.path.join(os.path.dirname(HERE), 'Python')
sys.path[:0] = [PY, HERE]
from cno import CNO
import cno_v1                          # cno.py of version 1.0.2, the code of the paper
from functions_details import get_functions_details
from engineering_details import get_engineering_details, NAMES
from cec_details import get_cec_details, _load


def vec(b, dim): return np.full(dim, b, dtype=float) if np.ndim(b) == 0 else np.asarray(b, dtype=float)


def run_v1(f, lb, ub, dim, N, T, seed):
    """Run of version 1.0.2 with the same budget, and its convergence curve."""
    curve = np.zeros(T); state = {'n': 0, 'best': np.inf}
    def counted(x):
        v = float(f(x)); state['n'] += 1
        if v < state['best']: state['best'] = v
        if state['n'] % N == 0: curve[state['n'] // N - 1] = state['best']
        return v
    x0, f0, _ = cno_v1.cno(counted, vec(lb, dim), vec(ub, dim), N * T, seed=seed)
    return f0, x0, curve


def test_same_runs_as_v1():
    """SearchAgents_no = 10 * dim gives exactly the runs of version 1.0.2: best value, best position and curve."""
    for name in ['F1', 'F5', 'F7', 'F8', 'F9', 'F10', 'F12', 'F14', 'F15', 'F17', 'F19', 'F21', 'F23']:
        lb, ub, dim, f = get_functions_details(name)
        for seed in (1, 2, 3):
            for T in (20, 7):
                N = 10 * dim
                np.random.seed(seed); s, p, c = CNO(N, T, lb, ub, dim, f, seed=seed)
                np.random.seed(seed); f0, x0, c0 = run_v1(f, lb, ub, dim, N, T, seed)
                assert s == f0 and np.array_equal(p, x0) and np.array_equal(c, c0), (name, seed, T)


def test_count_curve_bounds():
    for name, N, T in (('F1', 30, 100), ('F8', 13, 50), ('F17', 20, 40), ('F23', 30, 30)):
        lb, ub, dim, f = get_functions_details(name); vals, xs = [], []
        def logged(x): v = f(x); vals.append(v); xs.append(np.array(x)); return v
        s, p, c = CNO(N, T, lb, ub, dim, logged, seed=4)
        lbv, ubv = vec(lb, dim), vec(ub, dim); run_min = np.minimum.accumulate(vals)
        assert len(vals) == N * T and len(c) == T
        assert np.array_equal(c, run_min[N - 1::N]) and np.all(np.diff(c) <= 0) and s == min(vals)
        assert all(np.all((x >= lbv) & (x <= ubv)) for x in xs) and np.all((p >= lbv) & (p <= ubv))


def test_bounds_and_small_budgets():
    f = lambda x: float(np.sum((x - 1) ** 2))
    s1, p1, _ = CNO(10, 20, -5, 5, 4, f, seed=5); s2, p2, _ = CNO(10, 20, [-5] * 4, [5] * 4, 4, f, seed=5)
    assert s1 == s2 and np.array_equal(p1, p2)
    s, p, c = CNO(2, 1, -5, 5, 30, f, seed=1)                       # budget smaller than the population
    assert len(c) == 1 and np.isfinite(s) and len(p) == 30
    s, p, c = CNO(3, 50, -5, 5, 1, lambda x: float((x[0] - 2) ** 2), seed=1)
    assert abs(p[0] - 2) < 1e-3 and len(c) == 50


def test_functions_match_matlab():
    rows = np.loadtxt(os.path.join(HERE, 'f23_values_matlab.csv'), delimiter=',')
    for row in rows:
        k = int(row[0]); lb, ub, dim, f = get_functions_details(f'F{k}'); x = row[3:3 + dim]
        if k == 7:                                    # F7 adds a random number in [0, 1)
            det = float(np.sum(np.arange(1, dim + 1) * x ** 4)); assert 0 <= row[2] - det < 1
            continue
        assert abs(f(x) - row[2]) / max(1.0, abs(row[2])) < 1e-12, (k, f(x), row[2])


def test_engineering_match_matlab():
    """Same cost, constraint values and fobj value as MATLAB (to rounding). At a design on the edge of the feasible
    region the last digit of a constraint value can decide feasibility; this is allowed only within 1e-9."""
    rows = np.loadtxt(os.path.join(HERE, 'eng_values_matlab.csv'), delimiter=',')
    rel = lambda a, b: abs(a - b) / max(1.0, abs(b))
    for row in rows:
        k = int(row[0]); lb, ub, dim, fobj, details, best = get_engineering_details(NAMES[k - 1])
        x = row[1:1 + dim]; F, f, g, design, feasible = details(x); gm = row[10:10 + len(g)]
        if not np.any(np.isnan(x)) and np.isfinite(f):
            assert rel(f, row[9]) < 1e-12, (k, x, f, row[9])
            ok = np.isfinite(g) & np.isfinite(gm)
            assert np.all(np.abs(g[ok] - gm[ok]) <= 1e-12 * np.maximum(1.0, np.abs(gm[ok]))), (k, x)
        if feasible != (row[8] < [1e2, 1e6, 1e2, 1e4, 1e3, 1e2][k - 1]):
            assert np.all((x >= lb) & (x <= ub)) and max(np.max(g), np.max(gm)) <= 1e-9, (k, x, g, gm)
            continue
        assert rel(F, row[8]) < 1e-12, (k, x, F, row[8])


def test_engineering_cno():
    """Settings of the paper (10 * dim agents, about 30,000 evaluations): every run is feasible and reaches the
    best-known cost (6 decimals). Pressure vessel: the best of 10 runs is not above 6090.526202, the median of the
    30 runs in the paper."""
    for name in NAMES:
        lb, ub, dim, fobj, details, best = get_engineering_details(name)
        N = 10 * dim; T = math.ceil(30000 / N); costs = []
        for r in range(10 if name == 'pressure_vessel' else 5):
            s, p, c = CNO(N, T, lb, ub, dim, fobj, seed=200 + r)
            F, f, g, design, feasible = details(p)
            assert feasible and F == s and len(c) == T, (name, r)
            costs.append(f)
        if name == 'pressure_vessel':
            assert min(costs) <= 6090.526202 + 1e-6, costs
        else:
            assert max(abs(v - best) for v in costs) <= 1e-6, (name, costs)


def test_cec_optimum():
    """Every CEC function takes its optimum value at its optimum, the first shift vector (F9 of CEC 2017: where
    M (x - o) = 1), for every dim. The first call downloads the data files."""
    for suite, funcs, dims in (('CEC2017', [1] + list(range(3, 31)), (10, 30, 50, 100)),
                               ('CEC2022', list(range(1, 13)), (10, 20))):
        for D in dims:
            for F in funcs:
                lb, ub, f, f_opt, max_FEs = get_cec_details(suite, F, D)
                o, M, S = _load(suite, F, D)
                x = o[0] if o.ndim == 2 else o
                if suite == 'CEC2017' and F == 9:
                    x = x + np.linalg.solve(M[0], np.ones(D))
                assert abs(f(x) - f_opt) <= 1e-8, (suite, F, D, f(x) - f_opt)


def test_cec_match_matlab():
    rows = np.loadtxt(os.path.join(HERE, 'cec_values_matlab.csv'), delimiter=',')
    for row in rows:
        suite, F, D = f'CEC{int(row[0])}', int(row[1]), int(row[2])
        lb, ub, f, f_opt, max_FEs = get_cec_details(suite, F, D)
        x = row[4:4 + D]
        assert abs(f(x) - row[3]) / max(1.0, abs(row[3])) < 1e-12, (suite, F, D, f(x), row[3])


def test_examples_run():
    env = dict(os.environ, MPLBACKEND='Agg')
    for script in ('main.py', 'your_problem.py', 'engineering.py', 'cec.py'):
        r = subprocess.run([sys.executable, script], cwd=PY, env=env, capture_output=True, text=True, timeout=600)
        assert r.returncode == 0 and 'found by CNO is' in r.stdout, (script, r.stderr[-500:])


if __name__ == '__main__':
    tests = [test_same_runs_as_v1, test_count_curve_bounds, test_bounds_and_small_budgets, test_functions_match_matlab,
             test_engineering_match_matlab, test_engineering_cno, test_cec_optimum, test_cec_match_matlab, test_examples_run]
    failed = 0
    for t in tests:
        try:
            t(); print('PASS ', t.__name__)
        except Exception as e:
            failed += 1; print('FAIL ', t.__name__, repr(e)[:300])
    print(f'passed {len(tests) - failed}, failed {failed}')
    sys.exit(1 if failed else 0)

"""Tests of the GWO-style CNO package (Python). Run from any folder:  python tests/test_cno.py   (or pytest)
Needs NumPy. The comparisons with MATLAB read tests/f23_values_matlab.csv and tests/eng_values_matlab.csv, written by the
MATLAB test (test_kit.m)."""
import math, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); PY = os.path.join(os.path.dirname(HERE), 'Python')
sys.path[:0] = [PY, HERE]
import cno as pkg                      # Python/cno.py of the package
import cno_v1                          # the published cno.py, version 1.0.2
from functions_details import get_functions_details
from engineering_details import get_engineering_details, NAMES

def vec(b, dim): return np.full(dim, b, dtype=float) if np.ndim(b) == 0 else np.asarray(b, dtype=float)


def test_paper_code_unchanged():
    new = open(pkg.__file__, encoding='utf-8').read(); old = open(cno_v1.__file__, encoding='utf-8').read()
    changes = [('def cno(f, lb, ub, max_evals, seed=None, rng=None, aux=None, current=True, cue=True):',
                'def cno(f, lb, ub, max_evals, seed=None, rng=None, aux=None, current=True, cue=True, n0=None):'),
               ('    D = len(lb); N0 = max(N_MIN, int(round(N0_PER_D * D))); N = N0',
                '    D = len(lb); N0 = max(N_MIN, int(round(N0_PER_D * D if n0 is None else n0))); N = N0   # n0: first population')]
    for a, b in changes:                       # the only changes: the first population can be given
        assert old.count(a) == 1; old = old.replace(a, b)
    a = new[new.index('import numpy as np'):new.index('\n\ndef CNO(')]
    b = old[old.index('import numpy as np'):old.index('\nif __name__ == "__main__":')]
    assert a == b.rstrip('\n') or a == b, 'code of cno() differs from version 1.0.2'
    assert new[new.index('\nif __name__ == "__main__":'):] == old[old.index('\nif __name__ == "__main__":'):]
    assert open(os.path.join(os.path.dirname(HERE), 'cno.py'), encoding='utf-8').read() == open(pkg.__file__, encoding='utf-8').read(), \
        'cno.py of the top level differs from Python/cno.py'


def test_bit_identical_to_v1():
    for name in ['F1', 'F5', 'F7', 'F8', 'F9', 'F10', 'F12', 'F14', 'F15', 'F17', 'F19', 'F21', 'F23']:
        lb, ub, dim, f = get_functions_details(name)
        for seed in (1, 2, 3):
            for T in (20, 7):                      # SearchAgents_no = 10 * dim: the algorithm of the paper
                np.random.seed(seed); s, p, c = pkg.CNO(10 * dim, T, lb, ub, dim, f, seed=seed)
                np.random.seed(seed); x0, f0, _ = cno_v1.cno(f, vec(lb, dim), vec(ub, dim), 10 * dim * T, seed=seed)
                assert s == f0 and np.array_equal(p, x0) and c[-1] == s, (name, seed, T)


def test_count_curve_bounds():
    for name, N, T in (('F1', 30, 100), ('F8', 13, 50), ('F17', 20, 40), ('F23', 30, 30)):
        lb, ub, dim, f = get_functions_details(name); vals, xs = [], []
        def logged(x): v = f(x); vals.append(v); xs.append(np.array(x)); return v
        s, p, c = pkg.CNO(N, T, lb, ub, dim, logged, seed=4)
        lbv, ubv = vec(lb, dim), vec(ub, dim); run_min = np.minimum.accumulate(vals)
        assert len(vals) == N * T and len(c) == T
        assert np.array_equal(c, run_min[N - 1::N]) and np.all(np.diff(c) <= 0) and s == min(vals)
        assert all(np.all((x >= lbv) & (x <= ubv)) for x in xs) and np.all((p >= lbv) & (p <= ubv))


def test_bounds_forms_small_budgets_errors():
    f = lambda x: float(np.sum((x - 1) ** 2))
    s1, p1, _ = pkg.CNO(10, 20, -5, 5, 4, f, seed=5); s2, p2, _ = pkg.CNO(10, 20, [-5] * 4, [5] * 4, 4, f, seed=5)
    assert s1 == s2 and np.array_equal(p1, p2)
    s, p, c = pkg.CNO(2, 1, -5, 5, 30, f, seed=1)                   # 2 evaluations < first population (at least 4)
    assert len(c) == 1 and np.isfinite(s) and len(p) == 30
    s, p, c = pkg.CNO(3, 50, -5, 5, 1, lambda x: float((x[0] - 2) ** 2), seed=1)
    assert abs(p[0] - 2) < 1e-3 and len(c) == 50
    try:
        pkg.CNO(10, 10, [0, 0], [1, 1], 3, f); raise AssertionError('no error for wrong bounds')
    except ValueError:
        pass


def test_functions_match_matlab():
    path = os.path.join(HERE, 'f23_values_matlab.csv')
    rows = np.loadtxt(path, delimiter=',')
    worst = 0.0
    for row in rows:
        k = int(row[0]); lb, ub, dim, f = get_functions_details(f'F{k}'); x = row[3:3 + dim]
        if k == 7:                                    # F7 adds a random number in [0, 1)
            det = float(np.sum(np.arange(1, dim + 1) * x ** 4)); assert 0 <= row[2] - det < 1
            continue
        v = f(x); err = abs(v - row[2]) / max(1.0, abs(row[2])); worst = max(worst, err)
        assert err < 1e-12, (k, v, row[2])
    print(f'      largest relative difference to MATLAB: {worst:.1e}')


def test_engineering_match_matlab():
    """Same cost f, constraint values g and value F as MATLAB (relative 1e-12). A design found by CNO lies on the edge of
    the feasible region (active constraints near 0); there the last bit of a constraint value can decide feasibility,
    so the two versions may disagree on it only if every constraint is met to within 1e-9 on both sides."""
    rows = np.loadtxt(os.path.join(HERE, 'eng_values_matlab.csv'), delimiter=',')
    worst = 0.0; edge = 0; rel = lambda a, b: abs(a - b) / max(1.0, abs(b))
    for row in rows:
        k = int(row[0]); lb, ub, dim, fobj, details, best = get_engineering_details(NAMES[k - 1])
        x = row[1:1 + dim]; F, f, g, design, feasible = details(x); gm = row[10:10 + len(g)]
        if not np.any(np.isnan(x)) and np.isfinite(f):
            assert rel(f, row[9]) < 1e-12, (k, x, f, row[9])
            ok = np.isfinite(g) & np.isfinite(gm)
            assert np.all(np.abs(g[ok] - gm[ok]) <= 1e-12 * np.maximum(1.0, np.abs(gm[ok]))), (k, x)
        if feasible != (row[8] < [1e2, 1e6, 1e2, 1e4, 1e3, 1e2][k - 1]):
            assert np.all((x >= lb) & (x <= ub)) and max(np.max(g), np.max(gm)) <= 1e-9, (k, x, g, gm)
            edge += 1; continue
        e = rel(F, row[8]); assert e < 1e-12, (k, x, F, row[8]); worst = max(worst, e)
    print(f'      {len(rows)} points ({edge} on the edge of the feasible region); '
          f'largest relative difference of F to MATLAB: {worst:.1e}')


def test_engineering_cno():
    """Settings of the paper (10 * dim agents, about 30,000 evaluations): every run feasible and at the best-known cost
    (6 decimals); pressure vessel, where CNO also ends in other discrete designs (paper: 10 of 30 runs at the best-known
    cost, median 6090.526202): best of 10 runs not above that median."""
    for name in NAMES:
        lb, ub, dim, fobj, details, best = get_engineering_details(name)
        N = 10 * dim; T = math.ceil(30000 / N); costs = []
        for r in range(10 if name == 'pressure_vessel' else 5):
            s, p, c = pkg.CNO(N, T, lb, ub, dim, fobj, seed=200 + r)
            F, f, g, design, feasible = details(p)
            assert feasible and F == s and len(c) == T, (name, r)
            costs.append(f)
        if name == 'pressure_vessel':
            assert min(costs) <= 6090.526202 + 1e-6, costs
        else:
            assert max(abs(v - best) for v in costs) <= 1e-6, (name, costs)


def test_examples_run():
    env = dict(os.environ, MPLBACKEND='Agg')
    for script in ('main.py', 'your_problem.py', 'engineering.py'):
        r = subprocess.run([sys.executable, script], cwd=PY, env=env, capture_output=True, text=True, timeout=600)
        assert r.returncode == 0 and 'found by CNO is' in r.stdout, (script, r.stderr[-500:])


def table_23_functions():
    print('      function  median of 5 runs  best of 5 runs   (30 agents, 500 iterations)')
    for k in range(1, 24):
        lb, ub, dim, f = get_functions_details(f'F{k}'); v = []
        for r in range(5):
            np.random.seed(100 * k + r); v.append(pkg.CNO(30, 500, lb, ub, dim, f, seed=100 * k + r)[0])
        print(f'      F{k:<8d} {np.median(v):16.6g} {min(v):15.6g}')


if __name__ == '__main__':
    tests = [test_paper_code_unchanged, test_bit_identical_to_v1, test_count_curve_bounds,
             test_bounds_forms_small_budgets_errors, test_functions_match_matlab, test_engineering_match_matlab,
             test_engineering_cno, test_examples_run]
    failed = 0
    for t in tests:
        try:
            t(); print('PASS ', t.__name__)
        except Exception as e:
            failed += 1; print('FAIL ', t.__name__, repr(e)[:300])
    if '--table' in sys.argv: table_23_functions()
    print(f'passed {len(tests) - failed}, failed {failed}')
    sys.exit(1 if failed else 0)

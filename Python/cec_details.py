"""The CEC 2017 and CEC 2022 test suites (single objective, bound constrained):

    lb, ub, fobj, f_opt, max_FEs = get_cec_details('CEC2017', 5, 10)

CEC2017: F = 1 and 3 to 30 (F2 was removed from the suite), dim = 10, 30, 50 or 100; 10,000 * dim evaluations.
CEC2022: F = 1 to 12, dim = 10 or 20; 200,000 (dim = 10) or 1,000,000 (dim = 20) evaluations.
f_opt is the optimum value and max_FEs the number of evaluations the suite allows.

The functions are a Python version of the organisers' C code (cec17_test_func.cpp, cec22_test_func.cpp) and give the
same values. The first call downloads the organisers' data files (shift vectors, rotation matrices and permutations)
into the folder cec2017_data or cec2022_data next to this file.
N. H. Awad et al., CEC 2017 technical report, 2016; A. Kumar et al., CEC 2022 technical report, 2021.
"""
import io
import math
import os
import shutil
import urllib.request
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# The organisers' GitHub repositories at fixed commits, and the folder of the data files in the zip file
SOURCES = {
    'CEC2017': ('https://raw.githubusercontent.com/P-N-Suganthan/CEC2017-BoundContrained/'
                '2c54cad22f015e803edb09ea86d4c961f5bab644/CEC17_fast_pow-C%2B%2B.zip', 'CEC17_fast_pow/input_data/'),
    'CEC2022': ('https://raw.githubusercontent.com/P-N-Suganthan/2022-SO-BO/'
                'de20505283b76ec6bf17a2e8fc6052e655830691/CEC2022.zip', 'CEC2022/C-Code/input_data/'),
}


def get_cec_details(suite, F, dim):
    suite = suite.upper()
    if suite == 'CEC2017':
        if F not in [1] + list(range(3, 31)):
            raise ValueError('CEC2017 has the functions 1 and 3 to 30 (F2 was removed from the suite)')
        if dim not in (10, 30, 50, 100):
            raise ValueError('CEC2017 is defined for dim = 10, 30, 50 and 100')
        f_opt, max_FEs, value = 100.0 * F, 10000 * dim, _cec2017
    elif suite == 'CEC2022':
        if F not in range(1, 13):
            raise ValueError('CEC2022 has the functions 1 to 12')
        if dim not in (10, 20):
            raise ValueError('CEC2022 is defined for dim = 10 and 20')
        optima = [300, 400, 600, 800, 900, 1800, 2000, 2200, 2300, 2400, 2600, 2700]
        f_opt, max_FEs, value = float(optima[F - 1]), (200000 if dim == 10 else 1000000), _cec2022
    else:
        raise ValueError("suite must be 'CEC2017' or 'CEC2022'")
    o, M, S = _load(suite, F, dim)

    def fobj(x):
        return float(value(np.asarray(x, dtype=float).ravel(), F, o, M, S)) + f_opt

    return -100.0, 100.0, fobj, f_opt, max_FEs


# ---------------------------------------------------------------------------------------------------------------------
# The two suites

def _cec2017(x, F, o, M, S):
    if F == 1: return _sr('bent_cigar', x, o, M[0])
    if F == 3: return _sr('zakharov', x, o, M[0])
    if F == 4: return _sr('rosenbrock', x, o, M[0])
    if F == 5: return _sr('rastrigin', x, o, M[0])
    if F == 6: return schaffer_f7(x - o)                  # as in the C code, without the rotation
    if F == 7: return bi_rastrigin(x - o, o, M[0])
    if F == 8: return _sr('rastrigin', x, o, M[0])        # as in the C code, without the steps of the non-continuous version
    if F == 9: return levy(M[0] @ (x - o), 1.0)           # as in the C code, the optimum is where M (x - o) = 1
    if F == 10: return _sr('schwefel', x, o, M[0])
    if F <= 20: return _hybrid(x, o, M[0], S, *HYBRID_2017[F])
    if F <= 28: return _composition(x, o, M, *COMPOSITION_2017[F])
    parts = [15, 16, 17] if F == 29 else [15, 18, 19]     # F29 and F30 compose three hybrid functions
    fit = [_hybrid(x, o[i], M[i], S[i], *HYBRID_2017[parts[i]]) for i in range(3)]
    return _cf_cal(x, o, [10, 30, 50], [0, 100, 200], fit)


def _cec2022(x, F, o, M, S):
    if F == 1: return _sr('zakharov', x, o, M[0])
    if F == 2: return _sr('rosenbrock', x, o, M[0])
    if F == 3: return schaffer_f7(x - o)                  # as in the C code, without the rotation
    if F == 4: return _sr('rastrigin', x, o, M[0])        # as in the C code, without the steps of the non-continuous version
    if F == 5: return levy(M[0] @ (x - o), 0.0)
    if F <= 8: return _hybrid(x, o, M[0], S, *HYBRID_2022[F])
    return _composition(x, o, M, *COMPOSITION_2022[F])


HYBRID_2017 = {   # function: proportions of the parts, basic functions
    11: ([0.2, 0.4, 0.4], ['zakharov', 'rosenbrock', 'rastrigin']),
    12: ([0.3, 0.3, 0.4], ['ellips', 'schwefel', 'bent_cigar']),
    13: ([0.3, 0.3, 0.4], ['bent_cigar', 'rosenbrock', 'bi_rastrigin']),
    14: ([0.2, 0.2, 0.2, 0.4], ['ellips', 'ackley', 'schaffer_f7', 'rastrigin']),
    15: ([0.2, 0.2, 0.3, 0.3], ['bent_cigar', 'hgbat', 'rastrigin', 'rosenbrock']),
    16: ([0.2, 0.2, 0.3, 0.3], ['escaffer6', 'hgbat', 'rosenbrock', 'schwefel']),
    17: ([0.1, 0.2, 0.2, 0.2, 0.3], ['katsuura', 'ackley', 'grie_rosen', 'schwefel', 'rastrigin']),
    18: ([0.2, 0.2, 0.2, 0.2, 0.2], ['ellips', 'ackley', 'rastrigin', 'hgbat', 'discus']),
    19: ([0.2, 0.2, 0.2, 0.2, 0.2], ['bent_cigar', 'rastrigin', 'grie_rosen', 'weierstrass', 'escaffer6']),
    20: ([0.1, 0.1, 0.2, 0.2, 0.2, 0.2], ['hgbat', 'katsuura', 'ackley', 'rastrigin', 'schwefel', 'schaffer_f7']),
}
HYBRID_2022 = {
    6: ([0.4, 0.4, 0.2], ['bent_cigar', 'hgbat', 'rastrigin']),
    7: ([0.1, 0.2, 0.2, 0.2, 0.1, 0.2], ['hgbat', 'katsuura', 'ackley', 'rastrigin', 'schwefel', 'schaffer_f7']),
    8: ([0.3, 0.2, 0.2, 0.1, 0.2], ['katsuura', 'happycat', 'grie_rosen', 'schwefel', 'ackley']),
}
COMPOSITION_2017 = {   # function: delta, bias, (basic function, c1, c2) with the value c1 * f / c2
    21: ([10, 20, 30], [0, 100, 200], [('rosenbrock', 1, 1), ('ellips', 1e4, 1e10), ('rastrigin', 1, 1)]),
    22: ([10, 20, 30], [0, 100, 200], [('rastrigin', 1, 1), ('griewank', 1000, 100), ('schwefel', 1, 1)]),
    23: ([10, 20, 30, 40], [0, 100, 200, 300],
         [('rosenbrock', 1, 1), ('ackley', 1000, 100), ('schwefel', 1, 1), ('rastrigin', 1, 1)]),
    24: ([10, 20, 30, 40], [0, 100, 200, 300],
         [('ackley', 1000, 100), ('ellips', 1e4, 1e10), ('griewank', 1000, 100), ('rastrigin', 1, 1)]),
    25: ([10, 20, 30, 40, 50], [0, 100, 200, 300, 400],
         [('rastrigin', 1e4, 1e3), ('happycat', 1000, 1e3), ('ackley', 1000, 100), ('discus', 1e4, 1e10),
          ('rosenbrock', 1, 1)]),
    26: ([10, 20, 20, 30, 40], [0, 100, 200, 300, 400],
         [('escaffer6', 1e4, 2e7), ('schwefel', 1, 1), ('griewank', 1000, 100), ('rosenbrock', 1, 1),
          ('rastrigin', 1e4, 1e3)]),
    27: ([10, 20, 30, 40, 50, 60], [0, 100, 200, 300, 400, 500],
         [('hgbat', 1e4, 1000), ('rastrigin', 1e4, 1e3), ('schwefel', 1e4, 4e3), ('bent_cigar', 1e4, 1e30),
          ('ellips', 1e4, 1e10), ('escaffer6', 1e4, 2e7)]),
    28: ([10, 20, 30, 40, 50, 60], [0, 100, 200, 300, 400, 500],
         [('ackley', 1000, 100), ('griewank', 1000, 100), ('discus', 1e4, 1e10), ('rosenbrock', 1, 1),
          ('happycat', 1000, 1e3), ('escaffer6', 1e4, 2e7)]),
}
COMPOSITION_2022 = {   # as above, and which parts are rotated
    9: ([10, 20, 30, 40, 50], [0, 200, 300, 100, 400],
        [('rosenbrock', 1e4, 1e4), ('ellips', 1e4, 1e10), ('bent_cigar', 1e4, 1e30), ('discus', 1e4, 1e10),
         ('ellips', 1e4, 1e10)], [1, 1, 1, 1, 0]),
    10: ([20, 10, 10], [0, 200, 100], [('schwefel', 1, 1), ('rastrigin', 1, 1), ('hgbat', 1, 1)], [0, 1, 1]),
    11: ([20, 20, 30, 30, 20], [0, 200, 300, 400, 200],
         [('escaffer6', 1e4, 2e7), ('schwefel', 1, 1), ('griewank', 1000, 100), ('rosenbrock', 1, 1),
          ('rastrigin', 1e4, 1e3)], [1, 1, 1, 1, 1]),
    12: ([10, 20, 30, 40, 50, 60], [0, 300, 500, 100, 400, 200],
         [('hgbat', 1e4, 1000), ('rastrigin', 1e4, 1e3), ('schwefel', 1e4, 4e3), ('bent_cigar', 1e4, 1e30),
          ('ellips', 1e4, 1e10), ('escaffer6', 1e4, 2e7)], [1, 1, 1, 1, 1, 1]),
}


def _sr(name, x, o, M):
    """Basic function at the shifted, scaled and rotated point."""
    return BASIC[name](M @ ((x - o) * RATE.get(name, 1.0)))


def _hybrid(x, o, M, S, Gp, parts):
    """Hybrid function: the shifted and rotated point is permuted and cut into parts, one per basic function."""
    n = len(x)
    y = (M @ (x - o))[S]
    G = [math.ceil(g * n) for g in Gp[:-1]]
    G.append(n - sum(G))
    f, start = 0.0, 0
    for name, size in zip(parts, G):
        part = y[start:start + size]
        if name == 'schaffer_f7':
            f += schaffer_f7(y[:size])                    # as in the C code, which reads the first values of y here
        elif name == 'bi_rastrigin':
            f += bi_rastrigin(part, o, None)
        else:
            f += BASIC[name](part * RATE.get(name, 1.0))
        start += size
    return f


def _composition(x, o, M, delta, bias, parts, rotated=None):
    """Composition function: weighted mean of basic functions, each with its own shift and rotation."""
    fit = []
    for i, (name, c1, c2) in enumerate(parts):
        z = (x - o[i]) * RATE.get(name, 1.0)
        if rotated is None or rotated[i]:
            z = M[i] @ z
        fit.append(c1 * BASIC[name](z) / c2)
    return _cf_cal(x, o, delta, bias, fit)


def _cf_cal(x, o, delta, bias, fit):
    n, k = len(x), len(fit)
    w = np.zeros(k)
    for i in range(k):
        d2 = float(np.sum((x - o[i]) ** 2))
        w[i] = (1.0 / d2) ** 0.5 * math.exp(-d2 / 2.0 / n / delta[i] ** 2) if d2 != 0 else 1e99
    if np.max(w) == 0:
        w[:] = 1.0
    return float(np.sum(w / np.sum(w) * (np.array(fit, dtype=float) + np.array(bias, dtype=float))))


# ---------------------------------------------------------------------------------------------------------------------
# Basic functions of the C code; z is the shifted, scaled and rotated point

RATE = {'rosenbrock': 2.048 / 100, 'rastrigin': 5.12 / 100, 'schwefel': 1000 / 100, 'weierstrass': 0.5 / 100,
        'griewank': 600 / 100, 'katsuura': 5 / 100, 'grie_rosen': 5 / 100, 'happycat': 5 / 100, 'hgbat': 5 / 100}


def bent_cigar(z): return z[0] * z[0] + np.sum(1e6 * z[1:] * z[1:])
def discus(z): return 1e6 * z[0] * z[0] + np.sum(z[1:] * z[1:])
def ellips(z): return np.sum(10.0 ** (6.0 * np.arange(len(z)) / (len(z) - 1)) * z * z)
def rastrigin(z): return np.sum(z * z - 10.0 * np.cos(2.0 * np.pi * z) + 10.0)
def griewank(z): return 1.0 + np.sum(z * z) / 4000.0 - np.prod(np.cos(z / np.sqrt(1.0 + np.arange(len(z)))))


def zakharov(z):
    s = np.sum(0.5 * np.arange(1, len(z) + 1) * z)
    return np.sum(z * z) + s ** 2 + s ** 4


def rosenbrock(z):
    z = z + 1.0
    t1 = z[:-1] * z[:-1] - z[1:]
    t2 = z[:-1] - 1.0
    return np.sum(100.0 * t1 * t1 + t2 * t2)


def ackley(z):
    n = len(z)
    return math.e - 20.0 * math.exp(-0.2 * math.sqrt(np.sum(z * z) / n)) - math.exp(np.sum(np.cos(2.0 * np.pi * z)) / n) + 20.0


def weierstrass(z):
    k = np.arange(21)
    a, c = 0.5 ** k, 2.0 * np.pi * 3.0 ** k
    return np.sum(a * np.cos(c * (z[:, None] + 0.5))) - len(z) * np.sum(a * np.cos(c * 0.5))


def schwefel(z):
    n = len(z)
    z = z + 4.209687462275036e+002
    hi, lo = z > 500, z < -500
    mid = ~(hi | lo)
    r_hi, r_lo = np.fmod(z[hi], 500), np.fmod(np.abs(z[lo]), 500)
    f = (-np.sum((500.0 - r_hi) * np.sin(np.sqrt(500.0 - r_hi))) + np.sum(((z[hi] - 500.0) / 100) ** 2 / n)
         - np.sum((-500.0 + r_lo) * np.sin(np.sqrt(500.0 - r_lo))) + np.sum(((z[lo] + 500.0) / 100) ** 2 / n)
         - np.sum(z[mid] * np.sin(np.sqrt(np.abs(z[mid])))))
    return f + 4.189828872724338e+002 * n


def katsuura(z):
    n = len(z)
    p = 2.0 ** np.arange(1, 33)
    t = z[:, None] * p
    temp = np.sum(np.abs(t - np.floor(t + 0.5)) / p, axis=1)
    f = np.prod((1.0 + np.arange(1, n + 1) * temp) ** (10.0 / n ** 1.2))
    return f * (10.0 / n / n) - 10.0 / n / n


def grie_rosen(z):
    z = z + 1.0
    zn = np.roll(z, -1)                                   # pairs (z1, z2), ..., (zn, z1)
    t1 = z * z - zn
    t2 = z - 1.0
    t = 100.0 * t1 * t1 + t2 * t2
    return np.sum(t * t / 4000.0 - np.cos(t) + 1.0)


def escaffer6(z):
    zn = np.roll(z, -1)
    s = z * z + zn * zn
    t1 = np.sin(np.sqrt(s)) ** 2
    t2 = 1.0 + 0.001 * s
    return np.sum(0.5 + (t1 - 0.5) / (t2 * t2))


def happycat(z):
    n = len(z)
    z = z - 1.0
    r2, s = np.sum(z * z), np.sum(z)
    return abs(r2 - n) ** 0.25 + (0.5 * r2 + s) / n + 0.5


def hgbat(z):
    n = len(z)
    z = z - 1.0
    r2, s = np.sum(z * z), np.sum(z)
    return abs(r2 ** 2 - s ** 2) ** 0.5 + (0.5 * r2 + s) / n + 0.5


def schaffer_f7(y):
    """As in the C code, y is the shifted point before the rotation (in F14 and F20 of CEC 2017, F7 of CEC 2022: the
    first values of the permuted point)."""
    n = len(y)
    s = np.sqrt(y[:-1] ** 2 + y[1:] ** 2)
    t = np.sin(50.0 * s ** 0.2)
    f = np.sum(np.sqrt(s) + np.sqrt(s) * t * t)
    return f * f / (n - 1) / (n - 1)


def bi_rastrigin(y, o, M):
    """Lunacek bi-Rastrigin function as in the C code: y is the shifted point (F7 of CEC 2017) or a part of the
    permuted point (F13, M = None: no rotation); the signs of the shift vector o flip the coordinates."""
    n = len(y)
    mu0, d = 2.5, 1.0
    s = 1.0 - 1.0 / (2.0 * math.sqrt(n + 20.0) - 8.2)
    mu1 = -math.sqrt((mu0 * mu0 - d) / s)
    z = 2.0 * (y * (10.0 / 100.0))
    z[o[:n] < 0.0] *= -1.0
    t = z + mu0
    tmp1 = np.sum((t - mu0) ** 2)
    tmp2 = np.sum((t - mu1) ** 2) * s + d * n
    if M is not None:
        z = M @ z
    return min(tmp1, tmp2) + 10.0 * (n - np.sum(np.cos(2.0 * np.pi * z)))


def levy(z, c):
    """Levy function; CEC 2017 uses c = 1 (as in its C code), CEC 2022 c = 0."""
    w = 1.0 + (z - c) / 4.0
    return (math.sin(math.pi * w[0]) ** 2
            + np.sum((w[:-1] - 1) ** 2 * (1 + 10 * np.sin(np.pi * w[:-1] + 1) ** 2))
            + (w[-1] - 1) ** 2 * (1 + math.sin(2 * math.pi * w[-1]) ** 2))


BASIC = {'bent_cigar': bent_cigar, 'discus': discus, 'ellips': ellips, 'rastrigin': rastrigin, 'griewank': griewank,
         'zakharov': zakharov, 'rosenbrock': rosenbrock, 'ackley': ackley, 'weierstrass': weierstrass,
         'schwefel': schwefel, 'katsuura': katsuura, 'grie_rosen': grie_rosen, 'escaffer6': escaffer6,
         'happycat': happycat, 'hgbat': hgbat}


# ---------------------------------------------------------------------------------------------------------------------
# Data files

def _numbers(path):
    with open(path) as fh:
        return np.array(fh.read().split(), dtype=float)


def _load(suite, F, D):
    folder = _data_folder(suite)
    composition = F >= (21 if suite == 'CEC2017' else 9)
    hybrid = (11 <= F <= 20) if suite == 'CEC2017' else (6 <= F <= 8)
    v = _numbers(os.path.join(folder, f'M_{F}_D{D}.txt'))
    M = v[:len(v) // (D * D) * D * D].reshape(-1, D, D)
    path = os.path.join(folder, f'shift_data_{F}.txt')
    if composition:                                       # one shift vector per line
        with open(path) as fh:
            o = np.array([line.split()[:D] for line in fh if line.strip()], dtype=float)
    else:
        o = _numbers(path)[:D]
    S = None
    if hybrid:
        S = _numbers(os.path.join(folder, f'shuffle_data_{F}_D{D}.txt'))[:D].astype(int) - 1
    elif suite == 'CEC2017' and F >= 29:
        S = _numbers(os.path.join(folder, f'shuffle_data_{F}_D{D}.txt'))[:10 * D].astype(int).reshape(10, D) - 1
    return o, M, S


def _data_folder(suite):
    """The organisers' data files: downloaded from their GitHub repository the first time, then read from here."""
    folder = os.path.join(HERE, suite.lower() + '_data')
    if not os.path.isdir(folder):
        url, inside = SOURCES[suite]
        print(f"Downloading the {suite} data files from the organisers' GitHub repository")
        part = folder + '_part'
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                data = r.read()
            os.makedirs(part, exist_ok=True)
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                for name in z.namelist():
                    if name.startswith(inside) and not name.endswith('/'):
                        with open(os.path.join(part, os.path.basename(name)), 'wb') as fh:
                            fh.write(z.read(name))
            os.rename(part, folder)
        except Exception as e:
            shutil.rmtree(part, ignore_errors=True)
            raise RuntimeError(f'Could not download {url} ({e}). Download it by hand, unzip it and copy its folder '
                               f'input_data to {folder}') from e
    return folder

"""Six engineering design problems with constraints:

    lb, ub, dim, fobj, details, best_known = get_engineering_details(name)

name: 'welded_beam', 'pressure_vessel', 'spring', 'speed_reducer', 'three_bar_truss' or 'cantilever_beam'.
fobj(x) is the cost f(x) when x meets every constraint g(x) <= 0 and lies within the bounds. Otherwise it is U plus the
total violation, where U is larger than any cost, so a feasible design always beats an infeasible one (Deb's rule).
details(x) returns (F, f, g, design, feasible); best_known is the best cost known for the problem.
"""
import numpy as np

VMAX = 1e12      # upper limit of the violation
STEP = 0.0625    # pressure vessel: plate thicknesses are multiples of 0.0625 inch


# Welded beam, x = [h, l, t, b] (inch); Coello Coello (2000), Computers in Industry 41, 113-127
def _welded(x):
    h, l, t, b = x
    P, L, E, G = 6000.0, 14.0, 30e6, 12e6
    t1 = P / (np.sqrt(2.0) * h * l)
    M = P * (L + l / 2.0)
    R = np.sqrt(l * l / 4.0 + ((h + t) / 2.0) ** 2)
    J = 2.0 * (np.sqrt(2.0) * h * l * (l * l / 12.0 + ((h + t) / 2.0) ** 2))
    t2 = M * R / J
    tau = np.sqrt(t1 * t1 + 2.0 * t1 * t2 * l / (2.0 * R) + t2 * t2)
    sigma = 6.0 * P * L / (b * t * t)
    delta = 4.0 * P * L ** 3 / (E * t ** 3 * b)
    Pc = 4.013 * E * np.sqrt(t * t * b ** 6 / 36.0) / (L * L) * (1.0 - t / (2.0 * L) * np.sqrt(E / (4.0 * G)))
    f = 1.10471 * h * h * l + 0.04811 * t * b * (14.0 + l)
    g = [tau - 13600.0, sigma - 30000.0, delta - 0.25, h - b, P - Pc, 0.125 - h,
         1.10471 * h * h + 0.04811 * t * b * (14.0 + l) - 5.0]
    return f, g


# Pressure vessel, x = [Ts, Th, R, L] (inch); Kannan & Kramer (1994), J. Mech. Des. 116, 405-411
# Ts and Th are rounded to the nearest multiple of 0.0625 inch (1 to 99 multiples)
def _vessel_design(x):
    x = np.array(x, dtype=float)
    x[:2] = np.clip(np.round(x[:2] / STEP), 1, 99) * STEP
    return x


def _vessel(x):
    ts, th, r, l = x
    f = 0.6224 * ts * r * l + 1.7781 * th * r * r + 3.1661 * ts * ts * l + 19.84 * ts * ts * r
    g = [-ts + 0.0193 * r, -th + 0.00954 * r, -np.pi * r * r * l - 4.0 / 3.0 * np.pi * r ** 3 + 1296000.0, l - 240.0]
    return f, g


# Tension/compression spring, x = [d, D, N]: wire diameter, coil diameter (inch), number of coils; Arora (1989)
def _spring(x):
    d, D, N = x
    f = (N + 2.0) * D * d * d
    g = [1.0 - D ** 3 * N / (71785.0 * d ** 4),
         (4.0 * D * D - d * D) / (12566.0 * (D * d ** 3 - d ** 4)) + 1.0 / (5108.0 * d * d) - 1.0,
         1.0 - 140.45 * d / (D * D * N),
         (d + D) / 1.5 - 1.0]
    return f, g


# Speed reducer, x = [b, m, z, l1, l2, d1, d2]; Golinski (1973), with 7.8 <= l2 <= 8.3 as in Gandomi et al. (2013)
# The number of teeth z is treated as a continuous variable
def _reducer(x):
    b, m, z, l1, l2, d1, d2 = x
    f = (0.7854 * b * m * m * (3.3333 * z * z + 14.9334 * z - 43.0934) - 1.508 * b * (d1 * d1 + d2 * d2)
         + 7.4777 * (d1 ** 3 + d2 ** 3) + 0.7854 * (l1 * d1 * d1 + l2 * d2 * d2))
    g = [27.0 / (b * m * m * z) - 1.0,
         397.5 / (b * m * m * z * z) - 1.0,
         1.93 * l1 ** 3 / (m * z * d1 ** 4) - 1.0,
         1.93 * l2 ** 3 / (m * z * d2 ** 4) - 1.0,
         np.sqrt((745.0 * l1 / (m * z)) ** 2 + 16.9e6) / (110.0 * d1 ** 3) - 1.0,
         np.sqrt((745.0 * l2 / (m * z)) ** 2 + 157.5e6) / (85.0 * d2 ** 3) - 1.0,
         m * z / 40.0 - 1.0,
         5.0 * m / b - 1.0,
         b / (12.0 * m) - 1.0,
         (1.5 * d1 + 1.9) / l1 - 1.0,
         (1.1 * d2 + 1.9) / l2 - 1.0]
    return f, g


# Three-bar truss, x = [A1, A2] (cm^2); Ray & Saini (2001); l = 100 cm, P = 2 kN/cm^2, sigma = 2 kN/cm^2
def _truss(x):
    a1, a2 = x
    P = S = 2.0
    den = np.sqrt(2.0) * a1 * a1 + 2.0 * a1 * a2
    f = (2.0 * np.sqrt(2.0) * a1 + a2) * 100.0
    g = [(np.sqrt(2.0) * a1 + a2) / den * P - S, a2 / den * P - S, 1.0 / (np.sqrt(2.0) * a2 + a1) * P - S]
    return f, g


# Cantilever beam of five hollow square blocks, x = [x1, ..., x5]; Chickermane & Gea (1996)
def _cantilever(x):
    f = 0.0624 * float(np.sum(x))
    c = np.array([61.0, 37.0, 19.0, 7.0, 1.0])
    g = [float(np.sum(c / np.asarray(x, dtype=float) ** 3)) - 1.0]
    return f, g


PROBLEMS = {
    'welded_beam': dict(fn=_welded, lb=[0.1, 0.1, 0.1, 0.1], ub=[2.0, 10.0, 10.0, 2.0], U=1e2),
    'pressure_vessel': dict(fn=_vessel, lb=[STEP, STEP, 10.0, 10.0], ub=[99 * STEP, 99 * STEP, 200.0, 200.0], U=1e6,
                            design=_vessel_design),
    'spring': dict(fn=_spring, lb=[0.05, 0.25, 2.0], ub=[2.0, 1.3, 15.0], U=1e2),
    'speed_reducer': dict(fn=_reducer, lb=[2.6, 0.7, 17.0, 7.3, 7.8, 2.9, 5.0], ub=[3.6, 0.8, 28.0, 8.3, 8.3, 3.9, 5.5], U=1e4),
    'three_bar_truss': dict(fn=_truss, lb=[0.0, 0.0], ub=[1.0, 1.0], U=1e3),
    'cantilever_beam': dict(fn=_cantilever, lb=[0.01] * 5, ub=[100.0] * 5, U=1e2),
}
BEST = {'welded_beam': 1.724852, 'pressure_vessel': 6059.714335, 'spring': 0.012665,     # best-known costs
        'speed_reducer': 2996.348165, 'three_bar_truss': 263.895843, 'cantilever_beam': 1.339956}
NAMES = list(PROBLEMS)


def _detail(p, x):
    lb, ub = np.array(p["lb"], dtype=float), np.array(p["ub"], dtype=float)
    xe = np.asarray(x, dtype=float)
    vb = np.inf if np.any(np.isnan(xe)) else float(np.sum(np.maximum(lb - xe, 0.0) + np.maximum(xe - ub, 0.0)))
    if vb > 0.0: xe = np.clip(xe, lb, ub)
    if "design" in p: xe = p["design"](xe)
    with np.errstate(all="ignore"):
        f, g = p["fn"](xe)
        g = np.asarray(g, dtype=float)
        if vb == 0.0 and np.all(g <= 0.0) and np.isfinite(f):
            return float(f), float(f), g, xe, True
        v = float(np.sum(np.maximum(g, 0.0))) + vb
    if not (v < VMAX): v = VMAX                       # NaN or inf: use the upper limit
    return p["U"] + v, float(f), g, xe, False


def get_engineering_details(name):
    if name not in PROBLEMS:
        raise ValueError("name must be one of " + ", ".join(NAMES))
    p = PROBLEMS[name]
    lb, ub = np.array(p["lb"], dtype=float), np.array(p["ub"], dtype=float)
    return lb, ub, len(lb), (lambda x: _detail(p, x)[0]), (lambda x: _detail(p, x)), BEST[name]

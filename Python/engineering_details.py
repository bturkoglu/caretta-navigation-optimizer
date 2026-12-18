"""Six constrained engineering design problems, as in the experiments of CNO, for the GWO-style call:

    lb, ub, dim, fobj, details, best_known = get_engineering_details(name)

name is one of 'welded_beam', 'pressure_vessel', 'spring', 'speed_reducer', 'three_bar_truss', 'cantilever_beam'.
fobj(x) is the value to minimise. It writes Deb's feasibility rule as one number:
    F(x) = f(x)                       if x lies within the variable ranges and every g_i(x) <= 0 (no tolerance),
    F(x) = U + sum_i max(0, g_i(x))   otherwise,
where f is the cost, g_i <= 0 are the constraints and U is a constant above every cost within the ranges. So a feasible
design always beats an infeasible one, feasible designs are compared by their cost and infeasible ones by their total
violation. A point outside the ranges is infeasible: g is taken at the point moved back into the ranges, and the distance
outside the ranges is added to the violation.
details(x) returns (F, f, g, design, feasible); design is the point that is evaluated (in the pressure vessel the two
thicknesses are rounded to multiples of 0.0625 inch). best_known is the best cost known for the problem; BEST gives the
design and a source. The MATLAB file Get_Engineering_details.m has the same formulas."""
import numpy as np

VMAX = 1e12                                    # cap of the violation (a formula can divide by zero at the edge of a range)
STEP = 0.0625                                  # pressure vessel: available plate thickness (inch)


# Welded beam. x = [h, l, t, b] (inch). Coello Coello (2000), Computers in Industry 41, 113-127; the same problem as in the
# GWO paper (Mirjalili et al. 2014). J uses l^2/12 and the deflection is 4 P L^3 / (E t^3 b), as in Coello Coello (2000).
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


# Pressure vessel. x = [Ts, Th, R, L] (inch). Kannan & Kramer (1994), J. Mech. Des. 116, 405-411; Coello Coello (2000).
# Ts and Th are multiples of 0.0625 inch (1 to 99 multiples): the evaluation rounds them to the nearest multiple.
def _vessel_design(x):
    x = np.array(x, dtype=float)
    x[:2] = np.clip(np.round(x[:2] / STEP), 1, 99) * STEP
    return x


def _vessel(x):
    ts, th, r, l = x
    f = 0.6224 * ts * r * l + 1.7781 * th * r * r + 3.1661 * ts * ts * l + 19.84 * ts * ts * r
    g = [-ts + 0.0193 * r, -th + 0.00954 * r, -np.pi * r * r * l - 4.0 / 3.0 * np.pi * r ** 3 + 1296000.0, l - 240.0]
    return f, g


# Tension/compression spring. x = [d, D, N]: wire diameter, mean coil diameter (inch), number of active coils.
# Arora (1989); Belegundu (1982); Coello Coello (2000).
def _spring(x):
    d, D, N = x
    f = (N + 2.0) * D * d * d
    g = [1.0 - D ** 3 * N / (71785.0 * d ** 4),
         (4.0 * D * D - d * D) / (12566.0 * (D * d ** 3 - d ** 4)) + 1.0 / (5108.0 * d * d) - 1.0,
         1.0 - 140.45 * d / (D * D * N),
         (d + D) / 1.5 - 1.0]
    return f, g


# Speed reducer. x = [b, m, z, l1, l2, d1, d2]. Golinski (1973); as printed in Gandomi, Yang & Alavi (2013), Engineering
# with Computers 29, 17-35, with 7.8 <= l2 <= 8.3. The number of teeth z is treated as continuous; the optimum has z = 17.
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


# Three-bar truss. x = [A1, A2] (cm^2). Ray & Saini (2001); as printed in the HHO paper (Heidari et al. 2019):
# l = 100 cm, P = 2 kN/cm^2, sigma = 2 kN/cm^2.
def _truss(x):
    a1, a2 = x
    P = S = 2.0
    den = np.sqrt(2.0) * a1 * a1 + 2.0 * a1 * a2
    f = (2.0 * np.sqrt(2.0) * a1 + a2) * 100.0
    g = [(np.sqrt(2.0) * a1 + a2) / den * P - S, a2 / den * P - S, 1.0 / (np.sqrt(2.0) * a2 + a1) * P - S]
    return f, g


# Cantilever beam of five hollow square blocks. x = [x1, ..., x5]. Chickermane & Gea (1996); as printed in Gandomi,
# Yang & Alavi (2013): f = 0.0624 * sum(x).
def _cantilever(x):
    f = 0.0624 * float(np.sum(x))
    c = np.array([61.0, 37.0, 19.0, 7.0, 1.0])
    g = [float(np.sum(c / np.asarray(x, dtype=float) ** 3)) - 1.0]
    return f, g


_c = np.array([61.0, 37.0, 19.0, 7.0, 1.0]) ** 0.25
_CANT_X = list(_c * np.sum(_c) ** (1.0 / 3.0))       # exact optimum: x_i = c_i^(1/4) (sum_j c_j^(1/4))^(1/3)

PROBLEMS = {
    'welded_beam': dict(fn=_welded, lb=[0.1, 0.1, 0.1, 0.1], ub=[2.0, 10.0, 10.0, 2.0], U=1e2),
    'pressure_vessel': dict(fn=_vessel, lb=[STEP, STEP, 10.0, 10.0], ub=[99 * STEP, 99 * STEP, 200.0, 200.0], U=1e6,
                            design=_vessel_design),
    'spring': dict(fn=_spring, lb=[0.05, 0.25, 2.0], ub=[2.0, 1.3, 15.0], U=1e2),
    'speed_reducer': dict(fn=_reducer, lb=[2.6, 0.7, 17.0, 7.3, 7.8, 2.9, 5.0], ub=[3.6, 0.8, 28.0, 8.3, 8.3, 3.9, 5.5], U=1e4),
    'three_bar_truss': dict(fn=_truss, lb=[0.0, 0.0], ub=[1.0, 1.0], U=1e3),
    'cantilever_beam': dict(fn=_cantilever, lb=[0.01] * 5, ub=[100.0] * 5, U=1e2),
}
# Best-known designs and costs, with the digits printed in the literature.
BEST = {
    'welded_beam': dict(x=[0.205730, 3.470489, 9.036624, 0.205730], f=1.724852,
                        src="e.g. Mezura-Montes & Coello Coello (2008); Akay & Karaboga (2012)"),
    'pressure_vessel': dict(x=[0.8125, 0.4375, 42.098446, 176.636596], f=6059.714335,
                            src="e.g. He & Wang (2007); Mezura-Montes & Coello Coello (2008)"),
    'spring': dict(x=[0.051689, 0.356718, 11.288966], f=0.012665,
                   src="e.g. He & Wang (2007); Mezura-Montes & Coello Coello (2008)"),
    'speed_reducer': dict(x=[3.5, 0.7, 17.0, 7.3, 7.8, 3.350215, 5.286683], f=2996.348165,
                          src="e.g. Mezura-Montes & Coello Coello (2005), version with 7.8 <= l2 <= 8.3"),
    'three_bar_truss': dict(x=[0.788675, 0.408248], f=263.895843, src="e.g. Ray & Liew (2003); Gandomi, Yang & Alavi (2013)"),
    'cantilever_beam': dict(x=_CANT_X, f=1.339956, src="exact optimum of the formulation (closed form)"),
}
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
    if not (v < VMAX): v = VMAX                       # NaN or inf (division by zero) -> the cap
    return p["U"] + v, float(f), g, xe, False


def get_engineering_details(name):
    """lb, ub, dim, fobj, details, best_known of one of the six problems (see the top of this file)."""
    if name not in PROBLEMS:
        raise ValueError("name must be one of " + ", ".join(NAMES))
    p = PROBLEMS[name]
    lb, ub = np.array(p["lb"], dtype=float), np.array(p["ub"], dtype=float)
    return lb, ub, len(lb), (lambda x: _detail(p, x)[0]), (lambda x: _detail(p, x)), BEST[name]["f"]

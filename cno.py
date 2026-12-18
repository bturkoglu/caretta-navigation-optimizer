"""Caretta Navigation Optimizer (CNO) — reference implementation in one file.

    Best_score, Best_pos, Convergence_curve = CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj)   (GWO-style call)
    x_best, f_best, history = cno(f, lb, ub, max_evals, seed=None)                                (call of version 1)

minimises f over the box lb <= x <= ub with max_evals evaluations of f. There is no parameter to tune.

One move of a point x (Section 2 of the paper):
  map      g  = a random point among the best 10 % of the population            (where to go)
  compass  U  = orthonormal basis of k random difference vectors of the population,
                k random in 1 .. ceil(D/2)                                       (which ways one can move)
  step     s  = 2 F U U^T (g - x) + F c                                         (the part of the pull along these ways,
                                                                                 plus the current c)
  mask     each coordinate of s is kept with probability CR, one always
  bounds   a coordinate outside the box is set halfway between x and the bound
  the new point replaces x if it is not worse.
Current c: the mean of the successful steps of the previous generation, each weighted by the improvement it brought.
Two ways to read the map: the compass reads all coordinates (project, then mask), or the turtle first picks the coordinates
to correct and the compass works on these coordinates only (mask, then project: the difference vectors and the pull are cut
to the kept coordinates). Each move takes the second way with probability p; p is learned from how often each way
succeeded in the last generations (rule of succession), in a memory of the same length as those of F and CR.
F and CR are drawn around values remembered from successful moves (the success-history memory of SHADE), and the
population shrinks linearly from 10 D to 4 points (as in L-SHADE).

current=False and cue=False give the first version of CNO (without the current, always "project, then mask").
The current and the choice of the way draw their random numbers from a second generator, `aux`, so that a run and the run
of the first version with the same `rng` share their main random stream. This file gives, bit for bit, the numbers of the
code used for the experiments of the paper."""
import numpy as np

H = 5            # length of the memories of F, CR and p
TOP = 0.1        # the guide is drawn from this share of the best points (at least 2)
N0_PER_D = 10    # first population: 10 points per variable
N_MIN = 4        # last population
TOL = 1e-12      # a difference vector that adds no new direction is dropped (see _basis)


def _basis(V):
    """Orthonormal basis of the columns of V (thin QR; columns that add no new direction are dropped)."""
    Q, R = np.linalg.qr(V)
    return Q[:, np.abs(np.diag(R)) > TOL * max(1.0, np.abs(R).max())]


def cno(f, lb, ub, max_evals, seed=None, rng=None, aux=None, current=True, cue=True, n0=None):
    if rng is None:
        rng = np.random.default_rng(seed)
        if aux is None: aux = np.random.default_rng(None if seed is None else [seed, 7])
    if aux is None: aux = np.random.default_rng(0)
    lb, ub = np.asarray(lb, dtype=float), np.asarray(ub, dtype=float)
    D = len(lb); N0 = max(N_MIN, int(round(N0_PER_D * D if n0 is None else n0))); N = N0   # n0: first population
    evals = 0; best = [np.inf, None]; history = []

    def value(x):                                  # one evaluation; keeps the best point; stops at the budget
        nonlocal evals
        if evals >= max_evals: raise StopIteration
        v = float(f(x)); evals += 1
        if v < best[0]: best[0], best[1] = v, np.array(x, dtype=float)
        return v

    try:
        P = rng.uniform(lb, ub, (N, D)); fit = np.array([value(x) for x in P])
        M_F = np.full(H, 0.5); M_CR = np.full(H, 0.5); M_P = np.full(H, 0.5); pos = 0
        c = np.zeros(D)                            # the current
        while True:
            order = fit.argsort(); S_F, S_CR, gain, steps = [], [], [], []
            tries = np.zeros(2); wins = np.zeros(2)                     # per way: 0 = project then mask, 1 = mask then project
            for i in range(N):
                others = np.delete(np.arange(N), i)
                # map: a guide among the best points
                top = order[:max(2, int(np.ceil(TOP * N)))]; top = top[top != i]
                g = P[rng.choice(top)]
                # compass: directions in which the population is spread
                k = min(int(rng.integers(1, int(np.ceil(D / 2)) + 1)), N - 1, D)
                V = np.empty((D, k))
                for m in range(k):
                    a, b = rng.choice(others, 2, replace=False); V[:, m] = P[a] - P[b]
                # step factor F and mask rate CR from the memories; the way of reading the map
                h = rng.integers(H)
                first_mask = bool(cue) and aux.uniform() < M_P[h]
                F = 0.0
                while F <= 0: F = M_F[h] + 0.1 * np.tan(np.pi * (rng.uniform() - 0.5))
                F = min(F, 1.0)
                if not first_mask:                 # project, then mask
                    U = _basis(V)
                    s = 2 * F * (U @ (U.T @ (g - P[i]))) if U.shape[1] else np.zeros(D)
                    if current: s = s + F * c
                rng.uniform()                      # unused draw: keeps the random stream equal to the code of the experiments
                CR = float(np.clip(rng.normal(M_CR[h], 0.1), 0, 1))
                keep = rng.random(D) < CR; keep[rng.integers(D)] = True
                if first_mask:                     # mask, then project: the compass works on the kept coordinates only
                    U = _basis(V[keep]); s = np.zeros(D)
                    if U.shape[1]: s[keep] = 2 * F * (U @ (U.T @ (g - P[i])[keep]))
                    if current: s = s + F * c
                s = np.where(keep, s, 0.0)
                # new point, bounds, selection
                y = P[i] + s
                y = np.where(y < lb, (P[i] + lb) / 2, y); y = np.where(y > ub, (P[i] + ub) / 2, y)
                fy = value(y)
                tries[int(first_mask)] += 1; wins[int(first_mask)] += fy < fit[i]
                if fy < fit[i]: S_F.append(F); S_CR.append(CR); gain.append(fit[i] - fy); steps.append(y - P[i])
                if fy <= fit[i]: P[i], fit[i] = y, fy
            history.append((evals, best[0]))
            # shrink the population
            n_new = max(N_MIN, int(round(N0 + (N_MIN - N0) * min(1.0, evals / max_evals))))
            if n_new < N:
                keep = fit.argsort()[:n_new]; P, fit, N = P[keep], fit[keep], n_new
            # the current of the next generation: improvement-weighted mean of this generation's successful steps
            if current:
                c = (np.array(gain)[:, None] * np.array(steps)).sum(0) / np.sum(gain) if gain else np.zeros(D)
            # remember what worked (weighted Lehmer means; rule of succession for the way of reading the map)
            if S_F:
                w = np.array(gain) / np.sum(gain); sf = np.array(S_F); scr = np.array(S_CR)
                M_F[pos] = np.sum(w * sf ** 2) / np.sum(w * sf)
                M_CR[pos] = np.sum(w * scr ** 2) / np.sum(w * scr) if np.sum(w * scr) > 0 else 0.0
                if cue:
                    r = (wins + 1) / (tries + 2); M_P[pos] = r[1] / r.sum()
                pos = (pos + 1) % H
    except StopIteration:
        history.append((evals, best[0]))
    return best[1], best[0], history



def CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj, seed=None):
    """GWO-style call, as in the codes of GWO, WOA and similar algorithms:

        Best_score, Best_pos, Convergence_curve = CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj)

    fobj takes a NumPy array of dim numbers and returns one number to minimise; lb and ub are single numbers (the same
    for every variable) or sequences of length dim; seed fixes the random numbers.
    CNO evaluates fobj SearchAgents_no * Max_iter times, as many times as GWO does with the same two numbers.
    SearchAgents_no is its first population, which shrinks to 4 points during the run (as in L-SHADE). With
    SearchAgents_no = 10 * dim it is exactly the algorithm of the paper, which has no parameter to tune.
    Convergence_curve[t - 1] is the best value found in the first t * SearchAgents_no evaluations.
    The run is the run of cno(fobj, lb, ub, SearchAgents_no * Max_iter, seed=seed, n0=SearchAgents_no) above."""
    lb = np.full(dim, lb, dtype=float) if np.ndim(lb) == 0 else np.asarray(lb, dtype=float)
    ub = np.full(dim, ub, dtype=float) if np.ndim(ub) == 0 else np.asarray(ub, dtype=float)
    if lb.shape != (dim,) or ub.shape != (dim,):
        raise ValueError("lb and ub must be single numbers or sequences of length dim")
    curve = np.full(Max_iter, np.inf); state = {"n": 0, "best": np.inf}

    def counted(x):                                # one evaluation of fobj; records the convergence curve
        v = float(fobj(x)); state["n"] += 1
        if v < state["best"]: state["best"] = v
        if state["n"] % SearchAgents_no == 0: curve[state["n"] // SearchAgents_no - 1] = state["best"]
        return v

    best_pos, best_score, _ = cno(counted, lb, ub, SearchAgents_no * Max_iter, seed=seed, n0=SearchAgents_no)
    return best_score, best_pos, curve

if __name__ == "__main__":
    # example: Rosenbrock's function with 10 variables
    def rosenbrock(x): return float(np.sum(100.0 * (x[1:] - x[:-1] ** 2) ** 2 + (1.0 - x[:-1]) ** 2))
    x, fx, hist = cno(rosenbrock, [-30.0] * 10, [30.0] * 10, 100_000, seed=1)
    print("best value", fx); print("best point", np.round(x, 6))

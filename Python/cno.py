# ___________________________________________________________________________
#  Caretta Navigation Optimizer (CNO) source codes version 2.2.0
#
#  Author and programmer: Bahaeddin Turkoglu
#
#       Homepage: github.com/bturkoglu/caretta-navigation-optimizer
#       DOI: 10.5281/zenodo.25089220
#
#   Main paper: under review (until it is published, please cite the DOI)
# ___________________________________________________________________________

import numpy as np


def CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj, seed=None):
    """Caretta Navigation Optimizer.

    Best_score, Best_pos, Convergence_curve = CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj, seed=None)

    fobj: function to minimise, dim: number of variables, lb and ub: lower and upper bounds
    SearchAgents_no: population size at the start (10 * dim in the paper); it decreases to 4 during the run
    Max_iter: number of iterations; fobj is evaluated SearchAgents_no * Max_iter times
    seed: fixes the random numbers
    """
    H = 5       # size of the memories of F, CR and p
    N_min = 4   # population size at the end of the run

    lb = np.full(dim, lb, dtype=float) if np.ndim(lb) == 0 else np.asarray(lb, dtype=float)
    ub = np.full(dim, ub, dtype=float) if np.ndim(ub) == 0 else np.asarray(ub, dtype=float)
    rng = np.random.default_rng(seed)                                  # random numbers of the moves
    rng2 = np.random.default_rng(None if seed is None else [seed, 7])  # random numbers of the choice of the way

    Max_evals = SearchAgents_no * Max_iter
    N0 = max(N_min, int(round(SearchAgents_no)))
    N = N0

    # Initialize the positions of search agents
    Positions = rng.uniform(lb, ub, (N, dim))
    Fitness = np.full(N, np.inf)
    Best_score = np.inf
    Best_pos = Positions[0].copy()
    Convergence_curve = np.zeros(Max_iter)
    evals = 0
    for i in range(N):
        if evals >= Max_evals: break
        Fitness[i] = fobj(Positions[i])
        evals += 1
        if Fitness[i] < Best_score: Best_score, Best_pos = Fitness[i], Positions[i].copy()
        if evals % SearchAgents_no == 0: Convergence_curve[evals // SearchAgents_no - 1] = Best_score

    # Memories of the F, CR and p values that worked, and the ocean current
    M_F = np.full(H, 0.5); M_CR = np.full(H, 0.5); M_p = np.full(H, 0.5); mem = 0
    current = np.zeros(dim)

    # Main loop
    while evals < Max_evals:
        order = Fitness.argsort()
        S_F, S_CR, gain, steps = [], [], [], []   # successful moves of this iteration
        tries = np.zeros(2); wins = np.zeros(2)   # moves and successes of the two ways
        for i in range(N):
            if evals >= Max_evals: break
            x = Positions[i].copy()
            others = np.delete(np.arange(N), i)

            # Map: the guide is a random agent among the best 10% (at least 2)
            top = order[:max(2, int(np.ceil(0.1 * N)))]
            top = top[top != i]
            guide = Positions[rng.choice(top)]

            # Compass: differences of k random pairs of agents
            k = min(int(rng.integers(1, int(np.ceil(dim / 2)) + 1)), N - 1, dim)
            V = np.empty((dim, k))
            for m in range(k):
                a, b = rng.choice(others, 2, replace=False)
                V[:, m] = Positions[a] - Positions[b]

            # F, CR and the way of reading the map, drawn from the memories
            h = rng.integers(H)
            way2 = rng2.uniform() < M_p[h]
            F = 0.0
            while F <= 0: F = M_F[h] + 0.1 * np.tan(np.pi * (rng.uniform() - 0.5))   # Cauchy distribution
            F = min(F, 1.0)
            rng.uniform()                                                            # not used (keeps the runs of the paper)
            CR = float(np.clip(rng.normal(M_CR[h], 0.1), 0, 1))                     # normal distribution
            keep = rng.random(dim) < CR                                              # the coordinates that move
            keep[rng.integers(dim)] = True

            # Step: the pull toward the guide, projected on the compass directions, plus the current
            pull = guide - x
            if not way2:   # way 1: project on all coordinates
                U = basis(V)
                step = 2 * F * (U @ (U.T @ pull)) if U.shape[1] else np.zeros(dim)
            else:          # way 2: project on the moving coordinates only
                U = basis(V[keep])
                step = np.zeros(dim)
                if U.shape[1]: step[keep] = 2 * F * (U @ (U.T @ pull[keep]))
            step = step + F * current
            step = np.where(keep, step, 0.0)

            # New position; a coordinate that leaves the bounds stops halfway to the bound
            y = x + step
            y = np.where(y < lb, (x + lb) / 2, y)
            y = np.where(y > ub, (x + ub) / 2, y)
            fy = float(fobj(y))
            evals += 1
            if fy < Best_score: Best_score, Best_pos = fy, y.copy()
            if evals % SearchAgents_no == 0: Convergence_curve[evals // SearchAgents_no - 1] = Best_score

            # Keep the new position if it is not worse
            tries[int(way2)] += 1
            wins[int(way2)] += fy < Fitness[i]
            if fy < Fitness[i]:
                S_F.append(F); S_CR.append(CR); gain.append(Fitness[i] - fy); steps.append(y - x)
            if fy <= Fitness[i]: Positions[i], Fitness[i] = y, fy

        # The population size decreases linearly from N0 to N_min
        N_new = max(N_min, int(round(N0 + (N_min - N0) * min(1.0, evals / Max_evals))))
        if N_new < N:
            idx = Fitness.argsort()[:N_new]
            Positions, Fitness, N = Positions[idx], Fitness[idx], N_new

        # The current of the next iteration: mean of the successful steps, weighted by their gains
        current = (np.array(gain)[:, None] * np.array(steps)).sum(0) / np.sum(gain) if gain else np.zeros(dim)

        # Update the memories with the values that worked
        if S_F:
            w = np.array(gain) / np.sum(gain); sf = np.array(S_F); scr = np.array(S_CR)
            M_F[mem] = np.sum(w * sf ** 2) / np.sum(w * sf)
            M_CR[mem] = np.sum(w * scr ** 2) / np.sum(w * scr) if np.sum(w * scr) > 0 else 0.0
            q = (wins + 1) / (tries + 2)
            M_p[mem] = q[1] / q.sum()
            mem = (mem + 1) % H

    return float(Best_score), Best_pos, Convergence_curve


def basis(V):
    """Orthonormal basis of the columns of V; columns that add no new direction are dropped."""
    Q, R = np.linalg.qr(V)
    return Q[:, np.abs(np.diag(R)) > 1e-12 * max(1.0, np.abs(R).max())]

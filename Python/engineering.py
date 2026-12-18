"""Runs CNO on one of six engineering design problems with constraints, as main.m of "CNO for engineering problems"
does in MATLAB. engineering_details.py gives their cost, constraints and variable ranges, and how the constraints are
handled. Needs NumPy; draws the convergence curve if Matplotlib is installed.

If you use CNO, please cite the software (the paper will be added when it is published):
B. Turkoglu, Caretta Navigation Optimizer (CNO), Zenodo, 2026, https://doi.org/10.5281/zenodo.25089220"""
import math

import numpy as np

from cno import CNO
from engineering_details import get_engineering_details

Problem_name = 'welded_beam'   # welded_beam, pressure_vessel, spring, speed_reducer, three_bar_truss or cantilever_beam
lb, ub, dim, fobj, details, best_known = get_engineering_details(Problem_name)

SearchAgents_no = 10 * dim                          # number of search agents: 10 * dim, as in the paper
Max_iteration = math.ceil(30000 / SearchAgents_no)  # number of iterations: about 30,000 evaluations, the budget of the paper
Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
F, cost, g, design, feasible = details(Best_pos)

print('The best design found by CNO is:', np.array2string(design, precision=8))
print(f'Its cost is: {cost:.10g}  (best known cost: {best_known:.10g})')
print('It meets every constraint.' if feasible else 'It violates a constraint or a variable range.')
print('Constraint values (each must be <= 0):', np.array2string(g, precision=4))

try:
    import matplotlib.pyplot as plt
except ImportError:
    plt = None
if plt is not None:
    plt.figure(figsize=(5, 3.5))
    plt.semilogy(np.arange(1, Max_iteration + 1), CNO_cg_curve, 'r')
    plt.title('Convergence curve of CNO: ' + Problem_name.replace('_', ' '))
    plt.xlabel('Iteration'); plt.ylabel('Best score obtained so far'); plt.legend(['CNO']); plt.grid(True)
    plt.tight_layout(); plt.show()

"""Runs CNO on one of six engineering design problems with constraints (see engineering_details.py)."""
import math

import matplotlib.pyplot as plt
import numpy as np

from cno import CNO
from engineering_details import get_engineering_details

Problem_name = 'welded_beam'  # welded_beam, pressure_vessel, spring, speed_reducer, three_bar_truss or cantilever_beam
lb, ub, dim, fobj, details, best_known = get_engineering_details(Problem_name)

SearchAgents_no = 10 * dim                          # number of search agents (10 * dim, as in the paper)
Max_iteration = math.ceil(30000 / SearchAgents_no)  # number of iterations: about 30,000 evaluations, as in the paper

Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
F, cost, g, design, feasible = details(Best_pos)

print('The best design found by CNO is:', np.array2string(design, precision=8))
print(f'Its cost is: {cost:.10g}  (best known cost: {best_known:.10g})')
print('It meets every constraint.' if feasible else 'It violates a constraint or a bound.')
print('Constraint values (each must be <= 0):', np.array2string(g, precision=4))

plt.figure(figsize=(5, 3.5))
plt.semilogy(CNO_cg_curve, 'r')
plt.title('Convergence curve: ' + Problem_name.replace('_', ' '))
plt.xlabel('Iteration')
plt.ylabel('Best score obtained so far')
plt.legend(['CNO'])
plt.grid(True)
plt.tight_layout()
plt.show()

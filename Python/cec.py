"""Runs CNO on one function of the CEC 2017 or CEC 2022 test suite, with the number of evaluations of the suite, and
draws the convergence curve. The first run downloads the data files of the suite (see cec_details.py)."""
import matplotlib.pyplot as plt
import numpy as np

from cno import CNO
from cec_details import get_cec_details

Suite = 'CEC2017'   # CEC2017 or CEC2022
F = 5               # function: 1 and 3 to 30 for CEC2017 (F2 was removed from the suite), 1 to 12 for CEC2022
dim = 10            # number of variables: 10, 30, 50 or 100 for CEC2017; 10 or 20 for CEC2022
lb, ub, fobj, f_opt, max_FEs = get_cec_details(Suite, F, dim)

SearchAgents_no = 10 * dim                  # number of search agents (10 * dim, as in the paper)
Max_iteration = max_FEs // SearchAgents_no  # number of iterations: the evaluations of the suite (10,000 * dim on CEC2017)

Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj, seed=1)
Error = Best_score - f_opt                  # the CEC rules count an error below 1e-8 as 0

print('The best solution found by CNO is:', np.array2string(Best_pos, precision=5))
print('The best value of the objective function found by CNO is:', Best_score)
print(f'Its error (best value minus the optimum {f_opt:g}) is: {Error:.6g}')

plt.figure(figsize=(5, 3.5))
plt.semilogy(np.maximum(CNO_cg_curve - f_opt, 1e-8), 'r')
plt.title(f'{Suite} F{F}, dim = {dim}')
plt.xlabel('Iteration')
plt.ylabel('Error of the best value so far')
plt.legend(['CNO'])
plt.grid(True)
plt.tight_layout()
plt.show()

"""Runs CNO on one of the 23 test functions F1 to F23 and draws the convergence curve."""
import matplotlib.pyplot as plt
import numpy as np

from cno import CNO
from functions_details import get_functions_details

Function_name = 'F10'       # name of the test function, from F1 to F23
lb, ub, dim, fobj = get_functions_details(Function_name)

SearchAgents_no = 10 * dim  # number of search agents (10 * dim, as in the paper)
Max_iteration = 1000        # maximum number of iterations

Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)

print('The best solution found by CNO is:', np.array2string(Best_pos, precision=5))
print('The best value of the objective function found by CNO is:', Best_score)

plt.figure(figsize=(5, 3.5))
if np.all(CNO_cg_curve > 0):   # log scale if all values are positive
    plt.semilogy(CNO_cg_curve, 'r')
else:
    plt.plot(CNO_cg_curve, 'r')
plt.title('Objective space: ' + Function_name)
plt.xlabel('Iteration')
plt.ylabel('Best score obtained so far')
plt.legend(['CNO'])
plt.grid(True)
plt.tight_layout()
plt.show()

"""Runs CNO on one of the 23 classical test functions (F1 to F23), as main.m does in MATLAB.
Needs NumPy; draws the convergence curve if Matplotlib is installed.

If you use CNO, please cite the software (the paper will be added when it is published):
B. Turkoglu, Caretta Navigation Optimizer (CNO), Zenodo, 2026, https://doi.org/10.5281/zenodo.25089220"""
import numpy as np

from cno import CNO
from functions_details import get_functions_details

Function_name = 'F10'      # name of the test function that can be from F1 to F23
lb, ub, dim, fobj = get_functions_details(Function_name)

SearchAgents_no = 10 * dim  # number of search agents: 10 * dim, as in the paper
Max_iteration = 1000        # number of iterations: 10000 * dim evaluations, the CEC 2017 budget of the paper
Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)

print('The best solution obtained by CNO is:', np.array2string(Best_pos, precision=5))
print('The best value of the objective function found by CNO is:', Best_score)

try:
    import matplotlib.pyplot as plt
except ImportError:
    plt = None
if plt is not None:
    plt.figure(figsize=(5, 3.5))
    (plt.semilogy if np.all(CNO_cg_curve > 0) else plt.plot)(np.arange(1, Max_iteration + 1), CNO_cg_curve, 'r')
    plt.title('Objective space: ' + Function_name)
    plt.xlabel('Iteration'); plt.ylabel('Best score obtained so far'); plt.legend(['CNO']); plt.grid(True)
    plt.tight_layout(); plt.show()

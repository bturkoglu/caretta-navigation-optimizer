"""Runs CNO on your own problem: write your function below and set dim, lb and ub."""
import numpy as np

from cno import CNO


def objective_function(x):
    # Write your objective function here. x is a NumPy array with dim values; return the value to minimise.
    # To maximise g(x), return -g(x). For constraints, see engineering_details.py.
    return float(np.sum(x ** 2))


dim = 10     # number of variables
lb = -100    # lower bound: one number, or a list of length dim
ub = 100     # upper bound: one number, or a list of length dim

SearchAgents_no = 10 * dim  # number of search agents (10 * dim, as in the paper)
Max_iteration = 1000        # maximum number of iterations (fewer if your function is slow)

Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, objective_function, seed=1)

print('The best solution found by CNO is:', np.array2string(Best_pos, precision=5))
print('The best value of the objective function found by CNO is:', Best_score)

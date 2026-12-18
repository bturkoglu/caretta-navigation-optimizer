"""Runs CNO on your own problem: write your objective function below and set the number of variables and the bounds.
Needs NumPy."""
import numpy as np

from cno import CNO


def objective_function(x):
    # Change this to your objective function. x is a NumPy array with one value per variable; return one number, the
    # value to minimise. To maximise g(x), return -g(x). For constraints, add a penalty to the value.
    return float(np.sum(x ** 2))


dim = 10                   # number of variables
lb = -100                  # lower bound: one number for all variables, or a list of length dim
ub = 100                   # upper bound: one number for all variables, or a list of length dim

# Number of search agents (10 * dim, as in the paper) and of iterations. CNO makes SearchAgents_no * Max_iteration
# evaluations of your function: take fewer iterations if it is slow.
SearchAgents_no = 10 * dim
Max_iteration = 1000

Best_score, Best_pos, CNO_cg_curve = CNO(SearchAgents_no, Max_iteration, lb, ub, dim, objective_function, seed=1)
print('The best solution obtained by CNO is:', np.array2string(Best_pos, precision=5))
print('The best value of the objective function found by CNO is:', Best_score)

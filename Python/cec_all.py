"""Runs CNO on every function of the CEC 2017 or CEC 2022 test suite, several runs each, with the number of
evaluations of the suite, and writes the mean, standard deviation, best, median and worst error of each function to a
CSV file. One run with dim = 10 takes 5 to 30 seconds, so the 51 runs of the 29 CEC2017 functions take a few hours."""
import csv

import numpy as np

from cno import CNO
from cec_details import get_cec_details

Suite = 'CEC2017'   # CEC2017 or CEC2022
dim = 10            # number of variables: 10, 30, 50 or 100 for CEC2017; 10 or 20 for CEC2022
Runs = 51           # number of runs of each function: the CEC rules ask for 51 (CEC2017) or 30 (CEC2022)

Functions = [1] + list(range(3, 31)) if Suite.upper() == 'CEC2017' else list(range(1, 13))
rows = []
for F in Functions:
    lb, ub, fobj, f_opt, max_FEs = get_cec_details(Suite, F, dim)
    SearchAgents_no = 10 * dim                  # number of search agents (10 * dim, as in the paper)
    Max_iteration = max_FEs // SearchAgents_no  # number of iterations: the evaluations of the suite
    errors = np.array([CNO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj, seed=r)[0] - f_opt
                       for r in range(1, Runs + 1)])   # run r uses the seed r, so the table can be repeated
    errors[errors < 1e-8] = 0                   # the CEC rules count an error below 1e-8 as 0
    rows.append([F, errors.mean(), errors.std(ddof=1), errors.min(), np.median(errors), errors.max()])
    print(f'F{F}: mean error {errors.mean():.4g}')

name = f'CNO_{Suite.upper()}_D{dim}.csv'
with open(name, 'w', newline='') as fh:
    writer = csv.writer(fh)
    writer.writerow(['Function', 'Mean', 'Std', 'Best', 'Median', 'Worst'])
    writer.writerows(rows)
print('The table is in', name)

# Caretta Navigation Optimizer (CNO)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25089220-blue.svg)](https://doi.org/10.5281/zenodo.25089220)
[![View on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185449-caretta-navigation-optimizer-cno)

The Caretta Navigation Optimizer (CNO) is a nature-inspired metaheuristic algorithm for global optimization. It
minimizes a function of continuous variables within bounds and has no parameter to tune: you give the function, the
bounds and the number of function evaluations. The code is in MATLAB and Python.

Author: Bahaeddin Türkoğlu, Ankara University.

<p align="center"><img src="docs/cno_inspiration.png" width="760" alt="Loggerhead sea turtle, its magnetic map, its magnetic compass and the ocean current"></p>

## How it works

Loggerhead sea turtles (*Caretta caretta*) find their way with a learned magnetic map and a separate magnetic compass
(Goforth et al., *Nature* 638, 2025), while ocean currents carry them along. CNO keeps a population of solutions and
moves each one with three parts:

- **Map:** a pull toward a guide, a random solution among the best 10 % of the population.
- **Compass:** the pull is projected onto the differences of *k* random pairs of other solutions (*k* random in
  1 … ⌈*D*/2⌉), so a solution moves only along directions the population offers.
- **Current:** the mean of the steps that improved a solution in the previous iteration, each weighted by its
  improvement.

The step is **S** = *F* (2**P** + **C**), with **P** the projected pull and **C** the current, and each coordinate takes
it with probability *CR*. The step factor *F*, the rate *CR* and the choice between projecting on all coordinates or on
a random subset of them are learned from successful moves. The population shrinks linearly from 10*D* to 4 solutions.

## MATLAB

No toolbox is needed.

```matlab
f = @(x) sum(100*(x(2:end) - x(1:end-1).^2).^2 + (1 - x(1:end-1)).^2);    % Rosenbrock, 10 variables
[bestX, bestF, history] = CNO(f, -30*ones(1,10), 30*ones(1,10), 100000);
```

`demo_CNO.m` runs CNO on two test functions and plots the convergence curves.

## Python

Needs NumPy.

```python
import numpy as np
from cno import cno

f = lambda x: float(np.sum(100 * (x[1:] - x[:-1] ** 2) ** 2 + (1 - x[:-1]) ** 2))   # Rosenbrock, 10 variables
x_best, f_best, history = cno(f, [-30.0] * 10, [30.0] * 10, max_evals=100_000, seed=1)
```

In both versions `history` holds, for each iteration, the number of evaluations used and the best value so far.
`cno.py` is the code used for the experiments of the paper; `CNO.m` follows it step by step.

## Results

CNO was compared with 24 algorithms under the same number of function evaluations, on 727 problems from thirteen
benchmark suites (CEC 2005, 2013, 2014, 2015, 2017, 2019, 2020, 2021 and 2022, BBOB, GNBG-I, GNBG-II and GNBG-III) and
on six engineering design problems. It had the best average Friedman rank among 21 well-known and recent algorithms
and was close to SHADE and CMA-ES; L-SHADE was stronger.

## Citation

The paper describing CNO is under review. Until it appears, please cite this software (see `CITATION.cff`):

B. Türkoğlu, Caretta Navigation Optimizer (CNO), Zenodo, 2026. https://doi.org/10.5281/zenodo.25089220

## License

MIT, see [LICENSE](LICENSE).

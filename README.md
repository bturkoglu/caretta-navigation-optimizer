# Caretta Navigation Optimizer (CNO)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25089220-blue.svg)](https://doi.org/10.5281/zenodo.25089220)
[![View on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185449-caretta-navigation-optimizer-cno)
[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=bturkoglu/caretta-navigation-optimizer&file=CNO%20for%2023%20functions/main.m)

The Caretta Navigation Optimizer (CNO) is a nature-inspired metaheuristic algorithm for global optimization. It
minimizes a function of continuous variables within bounds and has no parameter to tune. The code is in MATLAB and
Python and is called like the codes of GWO, WOA and similar algorithms.

中文说明见[下文](#中文说明)。

<p align="center"><img src="docs/cno_inspiration.png" width="760" alt="Loggerhead sea turtle, its magnetic map, its magnetic compass and the ocean current"></p>

## Files

| Folder | What it does |
|---|---|
| (top level) | `CNO.m` and `cno.py`: the algorithm alone, the same files as in the folders below. `demo_CNO.m`: the short demo of version 1 (shifted sphere and Rastrigin). |
| `CNO for 23 functions` | `main.m` runs CNO on one of the 23 classical test functions (F1 to F23) and draws the function and the convergence curve, as the GWO code does. `Get_Functions_details.m`, `func_plot.m` and `initialization.m` are those of the GWO code. |
| `CNO for your problem` | `main.m` runs CNO on the function in `ObjectiveFunction.m`: replace it with yours. |
| `CNO for engineering problems` | `main.m` runs CNO on one of six engineering design problems with constraints; `Get_Engineering_details.m` defines them. |
| `Python` | `cno.py` (CNO), `main.py` (the 23 functions), `your_problem.py`, `engineering.py` (the engineering problems), `functions_details.py`, `engineering_details.py`. |
| `tests` | Tests of both versions (see below). |

## MATLAB

No toolbox is needed.

The **Open in MATLAB Online** button above opens `CNO for 23 functions/main.m` in the browser, without installing
MATLAB; a free MathWorks account is enough.

```matlab
[Best_score,Best_pos,Convergence_curve]=CNO(SearchAgents_no,Max_iter,lb,ub,dim,fobj)
```

`fobj` takes a row vector of `dim` numbers and returns the value to minimise; `lb` and `ub` are single numbers or
vectors of length `dim`. `CNO.m` can be copied into a folder made for GWO, WOA or HHO and called the same way.

- CNO evaluates `fobj` `SearchAgents_no*Max_iter` times, as GWO does with the same two numbers.
- `SearchAgents_no` is the first population; it shrinks to 4 points during the run (as in L-SHADE).
- With `SearchAgents_no = 10*dim`, CNO is exactly the algorithm of the paper. The two `main.m` files use it with
  `Max_iteration = 1000`, that is 10,000 evaluations per variable, the CEC 2017 budget used in the paper.
- `Convergence_curve(t)` is the best value found in the first `t*SearchAgents_no` evaluations.

## Python

Needs NumPy (Matplotlib for the plot of `main.py`).

```python
from cno import CNO
Best_score, Best_pos, Convergence_curve = CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj, seed=1)
```

The arguments and results are those of the MATLAB version; `seed` fixes the random numbers. The call of version 1,
`x_best, f_best, history = cno(f, lb, ub, max_evals, seed=1)`, still works and gives the same runs as before.

## Engineering design problems

`CNO for engineering problems` (and `engineering.py` in Python) has the six constrained problems used in the
experiments of CNO: welded beam, pressure vessel, tension/compression spring, speed reducer, three-bar truss and
cantilever beam. `Get_Engineering_details('welded_beam')` gives `lb`, `ub`, `dim` and `fobj`, as
`Get_Functions_details` does, and also `details`, which returns the cost, the constraint values and whether a design
is feasible, and `best_known`, the best cost known for the problem.

The constraints are handled with Deb's feasibility rule written as one number: `fobj(x)` is the cost if `x` meets every
constraint `g_i(x) <= 0` (no tolerance) and lies within the variable ranges, and otherwise a constant above every cost
plus the total violation. So any feasible design beats any infeasible one. In the pressure vessel the two thicknesses are
rounded to multiples of 0.0625 inch. `main.m` uses the settings of the paper: `10*dim` search agents and about 30,000
evaluations.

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
a random subset of them are learned from successful moves.

## Results

CNO was compared with 24 algorithms under the same number of function evaluations, on 727 problems from thirteen
benchmark suites (CEC 2005, 2013, 2014, 2015, 2017, 2019, 2020, 2021 and 2022, BBOB, GNBG-I, GNBG-II and GNBG-III) and
on six engineering design problems. It had the best average Friedman rank among 21 well-known and recent algorithms
and was close to SHADE and CMA-ES; L-SHADE was stronger.

## Tests

- MATLAB: in the folder `tests`, run `test_kit` (18 checks).
- Python: `python tests/test_cno.py` (8 checks; the comparisons with MATLAB read `tests/f23_values_matlab.csv` and
  `tests/eng_values_matlab.csv`, written by `test_kit`).

They check that, with `SearchAgents_no = 10*dim` and the same random numbers, CNO gives bit for bit the results of
version 1.0.2 (the code of the paper); that the number of evaluations, the convergence curve and the bounds are right;
that the MATLAB and Python versions of the test functions and of the engineering problems give the same values (to
rounding); that
CNO, with the settings of the paper, reaches the best-known cost of every engineering problem; and that all demos run.

## From version 1 to version 2

The calls of version 1 still work and give the same runs: `[bestX,bestF,history]=CNO(fobj,lb,ub,maxEvals)` in MATLAB
and `cno(f, lb, ub, max_evals, seed=1)` in Python. The GWO-style call gives the same run when `SearchAgents_no = 10*dim`
and `SearchAgents_no*Max_iter = maxEvals`:

| Version 1 | GWO-style call (same run, same random numbers) |
|---|---|
| `[bestX,bestF,history]=CNO(fobj,lb,ub,maxEvals)` | `[bestF,bestX,curve]=CNO(10*dim,maxEvals/(10*dim),lb,ub,dim,fobj)` |

## Citation

The paper describing CNO will be cited here when it is published. Until then, please cite the software (see
`CITATION.cff`):

B. Türkoğlu, Caretta Navigation Optimizer (CNO), Zenodo, 2026. https://doi.org/10.5281/zenodo.25089220

## License

MIT, see [LICENSE](LICENSE). `Get_Functions_details.m`, `func_plot.m` and `initialization.m` in
`CNO for 23 functions` are unchanged files of the GWO code of S. Mirjalili, under the BSD license in
`license_Mirjalili.txt`.

## 中文说明

**Caretta 导航优化算法（Caretta Navigation Optimizer，CNO）** 是一种受自然启发的元启发式算法，用于在边界内求解连续变量的全局
优化问题，没有需要调整的参数。代码有 MATLAB 和 Python 两个版本，调用方式与 GWO、WOA 等算法的代码相同。

**灵感来源：** 蠵龟（*Caretta caretta*）依靠后天习得的磁地图和独立的磁罗盘导航，同时被洋流带动（Goforth 等，*Nature* 638，
2025）。CNO 的每个解按三部分移动：

- **地图：** 向引导解靠近，引导解从种群中最好的 10% 里随机选出；
- **罗盘：** 把这个拉力投影到 *k* 对随机解的差向量上（*k* 在 1 到 ⌈*D*/2⌉ 之间随机选取），使解只沿种群给出的方向移动；
- **洋流：** 上一代中成功步长的平均，按各自的改进量加权。

步长为 **S** = *F* (2**P** + **C**)，其中 **P** 是投影后的拉力，**C** 是洋流；每个坐标以概率 *CR* 接受该步。*F*、*CR*
以及投影到全部坐标还是部分坐标，都从成功的移动中学习。

**MATLAB 调用（不需要任何工具箱）：**

```matlab
[Best_score,Best_pos,Convergence_curve]=CNO(SearchAgents_no,Max_iter,lb,ub,dim,fobj)
```

与 GWO 相同，CNO 共评价目标函数 `SearchAgents_no*Max_iter` 次。`SearchAgents_no` 是初始种群规模，运行中逐步减少到 4 个解
（与 L-SHADE 相同）；取 `SearchAgents_no = 10*dim` 即为论文中的算法。`CNO.m` 可以直接放进 GWO、WOA、HHO 的代码文件夹，
用同样的方式调用。

点击页面顶部的 **Open in MATLAB Online** 按钮，无需安装 MATLAB，即可在浏览器中打开 `CNO for 23 functions/main.m`（免费的 MathWorks 账户即可）。

**Python 调用（需要 NumPy）：**

```python
from cno import CNO
Best_score, Best_pos, Convergence_curve = CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj, seed=1)
```

**文件夹：**

- `CNO for 23 functions`：在 23 个经典测试函数（F1–F23）上运行 CNO，画出函数图像和收敛曲线，与 GWO 的代码相同；
- `CNO for your problem`：把 `ObjectiveFunction.m` 换成你自己的目标函数即可；
- `CNO for engineering problems`：六个带约束的工程设计问题（焊接梁、压力容器、拉压弹簧、减速器、三杆桁架、悬臂梁），
  约束用 Deb 可行性规则处理；
- `Python`：以上内容的 Python 版本；`tests`：MATLAB 和 Python 的测试；
- 顶层的 `CNO.m` 和 `cno.py` 只包含算法本身，与各文件夹中的文件相同。

**引用：** 介绍 CNO 的论文正在审稿，发表后会在此给出。在此之前请引用软件：B. Türkoğlu, Caretta Navigation Optimizer (CNO),
Zenodo, 2026. https://doi.org/10.5281/zenodo.25089220

**许可证：** MIT（见 `LICENSE`）。`CNO for 23 functions` 中的 `Get_Functions_details.m`、`func_plot.m` 和
`initialization.m` 是 S. Mirjalili 的 GWO 代码中的原文件，按 `license_Mirjalili.txt` 中的 BSD 许可证使用。

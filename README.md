# Caretta Navigation Optimizer (CNO)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25089220-blue.svg)](https://doi.org/10.5281/zenodo.25089220)
[![View on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185449-caretta-navigation-optimizer-cno)
[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=bturkoglu/caretta-navigation-optimizer&file=CNO%20for%2023%20functions/main.m)

CNO is a metaheuristic algorithm for global optimization, inspired by the way loggerhead sea turtles find their way.
It minimises a function of continuous variables within bounds and has no parameters to tune. The code is in MATLAB
and Python.

中文说明见[下文](#中文说明)。

<p align="center"><img src="docs/cno_inspiration.png" width="760" alt="Loggerhead sea turtle, its magnetic map, its magnetic compass and the ocean current"></p>

## Quick start

**MATLAB** (no toolbox is needed): open one of these folders and run `main.m`.

| Folder | What `main.m` does |
|---|---|
| `CNO for 23 functions` | Runs CNO on one of the 23 classical test functions F1 to F23 and draws the function and the convergence curve. |
| `CNO for your problem` | Runs CNO on the function in `ObjectiveFunction.m`. Replace it with your own function. |
| `CNO for engineering problems` | Runs CNO on one of six engineering design problems with constraints. |
| `CNO for CEC2017 and CEC2022` | Runs CNO on one function of the CEC 2017 or CEC 2022 test suite; `main_all.m` runs all functions and writes a table of the errors. |

**Python** (needs NumPy and Matplotlib): in the folder `Python`, run `python main.py`, `python your_problem.py`,
`python engineering.py`, `python cec.py` or `python cec_all.py`.

**In the browser:** the **Open in MATLAB Online** button above opens `CNO for 23 functions/main.m` in MATLAB Online,
without installing MATLAB. A free MathWorks account is enough.

## Calling CNO

MATLAB:

```matlab
[Best_score,Best_pos,Convergence_curve]=CNO(SearchAgents_no,Max_iter,lb,ub,dim,fobj)
```

Python:

```python
from cno import CNO
Best_score, Best_pos, Convergence_curve = CNO(SearchAgents_no, Max_iter, lb, ub, dim, fobj, seed=1)
```

- `fobj`: the function to minimise. It takes a vector of `dim` numbers and returns one number.
- `lb`, `ub`: the lower and upper bounds, one number each or vectors of length `dim`.
- `SearchAgents_no`: the population size at the start. It decreases to 4 during the run. The paper uses `10*dim`.
- `Max_iter`: the number of iterations. CNO evaluates `fobj` `SearchAgents_no*Max_iter` times.
- `Convergence_curve(t)`: the best value after `t*SearchAgents_no` evaluations.
- `seed` (Python only): fixes the random numbers.

## How it works

Loggerhead sea turtles (*Caretta caretta*) find their way with a learned magnetic map and a separate magnetic compass
(Goforth et al., *Nature* 638, 2025), while ocean currents carry them along. CNO moves each solution with three parts:

- **Map:** a pull toward a guide, a random solution among the best 10% of the population.
- **Compass:** the pull is projected onto the differences of *k* random pairs of solutions (*k* is random, from 1 to
  ⌈*D*/2⌉), so a solution moves only along directions that the population offers.
- **Current:** the average of the steps that improved solutions in the previous iteration, weighted by how much they
  improved them.

The step is **S** = *F* (2**P** + **C**), where **P** is the projected pull and **C** the current; each coordinate takes
the step with probability *CR*. *F*, *CR* and the choice between projecting on all coordinates or only on the moving
ones are learned from successful moves. The guide, these memories and the shrinking population come from JADE, SHADE
and L-SHADE.

## Engineering problems

`CNO for engineering problems` (and `engineering.py`) has the six classic design problems of the paper: welded beam,
pressure vessel, tension/compression spring, speed reducer, three-bar truss and cantilever beam.
`Get_Engineering_details('welded_beam')` returns `lb`, `ub`, `dim` and `fobj`, and also `details`, which gives the
cost, the constraint values and whether a design is feasible, and `best_known`, the best cost known. A design that
breaks a constraint always scores worse than one that meets them all (Deb's rule). With the settings of the paper
(`10*dim` agents, about 30,000 evaluations), every run ends with a feasible design.

## CEC 2017 and CEC 2022

`CNO for CEC2017 and CEC2022` (and `cec.py`, `cec_all.py`) runs CNO on the two test suites with the number of
evaluations they set: 10,000·`dim` on CEC 2017 (`dim` = 10, 30, 50 or 100) and 200,000 or 1,000,000 on CEC 2022
(`dim` = 10 or 20). `Get_CEC_details('CEC2017',5,10)` returns `lb`, `ub`, `fobj`, the optimum value `f_opt` and the
number of evaluations `max_FEs`. `main_all.m` runs every function several times (the CEC rules ask for 51 runs on
CEC 2017 and 30 on CEC 2022) and writes the mean, standard deviation, best, median and worst error of each function to
a CSV file; as in the CEC rules, an error below 10⁻⁸ counts as 0.

The functions are a MATLAB and Python version of the organisers' C code, so no compiler is needed. At about 31,000 test
points their values agree with that code to at least 10 significant digits. The data files of the suites (shift
vectors, rotation matrices and permutations) are not part of this package: the first run downloads them from the
organisers' GitHub repositories (3.7 MB for CEC 2017, 0.5 MB for CEC 2022).

## Results

In the paper, CNO is compared with 24 algorithms on 727 problems from thirteen benchmark suites (CEC 2005 to 2022,
BBOB and GNBG), with the same number of function evaluations. It ranks fourth of the 25: L-SHADE, SHADE and CMA-ES
rank higher, and CNO ranks ahead of all 21 well-known and recent metaheuristics in the comparison.

## Tests

`tests/test_kit.m` (MATLAB) and `tests/test_cno.py` (Python) check that CNO gives exactly the runs of version 1.0.2,
the code used in the paper, that the MATLAB and Python versions of the test problems give the same values, that every
CEC function takes its optimum value at its optimum, and that the demos run. Run `test_kit` in MATLAB first: it writes
the values that the Python test reads.

## Citation

The paper describing CNO is under review. Until it is published, please cite the software (see `CITATION.cff`):

B. Türkoğlu, Caretta Navigation Optimizer (CNO), Zenodo, 2026. https://doi.org/10.5281/zenodo.25089220

## License

MIT, see [LICENSE](LICENSE). `Get_Functions_details.m` and `func_plot.m` in `CNO for 23 functions` are unchanged files
from the GWO code of S. Mirjalili, under the BSD license in `license_Mirjalili.txt`.

## 中文说明

**Caretta 导航优化算法（Caretta Navigation Optimizer，CNO）** 是一种受蠵龟导航方式启发的元启发式算法，用于在边界内求连续变量
函数的最小值，没有需要调整的参数。代码有 MATLAB 和 Python 两个版本。

**快速开始：** 在 MATLAB 中打开下列文件夹之一，运行 `main.m`（不需要任何工具箱）：

- `CNO for 23 functions`：在 23 个经典测试函数 F1–F23 上运行 CNO，画出函数图像和收敛曲线；
- `CNO for your problem`：把 `ObjectiveFunction.m` 换成你自己的目标函数；
- `CNO for engineering problems`：六个带约束的工程设计问题；
- `CNO for CEC2017 and CEC2022`：按测试集规定的评价次数，在 CEC 2017 或 CEC 2022 的一个函数上运行 CNO；`main_all.m`
  在全部函数上各运行多次，并把误差的均值、标准差、最好值、中位数和最差值写入 CSV 文件。首次运行时会从组织者的 GitHub
  仓库下载测试集的数据文件。

Python 版本在 `Python` 文件夹中（需要 NumPy 和 Matplotlib）：运行 `python main.py`、`python your_problem.py`、
`python engineering.py`、`python cec.py` 或 `python cec_all.py`。点击页面顶部的 **Open in MATLAB Online** 按钮，无需安装
MATLAB 即可在浏览器中打开 `CNO for 23 functions/main.m`（免费的 MathWorks 账户即可）。

**调用方式：**

```matlab
[Best_score,Best_pos,Convergence_curve]=CNO(SearchAgents_no,Max_iter,lb,ub,dim,fobj)
```

`fobj` 是要最小化的函数；`lb`、`ub` 是下界和上界（一个数或长度为 `dim` 的向量）；`SearchAgents_no` 是初始种群规模
（论文中取 `10*dim`），运行中逐步减少到 4；CNO 共评价 `fobj` `SearchAgents_no*Max_iter` 次。

**灵感来源：** 蠵龟（*Caretta caretta*）依靠习得的磁地图和独立的磁罗盘导航，同时被洋流带动（Goforth 等，*Nature* 638，
2025）。CNO 的每个解按三部分移动：

- **地图：** 向引导解靠近，引导解从种群中最好的 10% 里随机选出；
- **罗盘：** 把这个拉力投影到 *k* 对随机解的差向量上，使解只沿种群给出的方向移动；
- **洋流：** 上一代成功步长的加权平均，权重为各自的改进量。

引导解、*F* 和 *CR* 的记忆以及种群递减来自 JADE、SHADE 和 L-SHADE。

**引用：** 介绍 CNO 的论文正在审稿。在论文发表之前，请引用软件：B. Türkoğlu, Caretta Navigation Optimizer (CNO),
Zenodo, 2026. https://doi.org/10.5281/zenodo.25089220

**许可证：** MIT（见 `LICENSE`）。`CNO for 23 functions` 中的 `Get_Functions_details.m` 和 `func_plot.m` 是
S. Mirjalili 的 GWO 代码中的原文件，按 `license_Mirjalili.txt` 中的 BSD 许可证使用。

"""The 23 classical test functions F1-F23 of the GWO paper, with the bounds and the numbers of variables of
Get_Functions_details.m in the GWO code of S. Mirjalili (the MATLAB folder "CNO for 23 functions" uses that file).
Checked value by value against it (tests/test_cno.py).

    lb, ub, dim, fobj = get_functions_details('F10')
"""
import numpy as np


def _ufun(x, a, k, m):
    return k * ((x - a) ** m) * (x > a) + k * ((-x - a) ** m) * (x < -a)


def F1(x): return float(np.sum(x ** 2))
def F2(x): return float(np.sum(np.abs(x)) + np.prod(np.abs(x)))
def F3(x): return float(np.sum(np.cumsum(x) ** 2))
def F4(x): return float(np.max(np.abs(x)))
def F5(x): return float(np.sum(100 * (x[1:] - x[:-1] ** 2) ** 2 + (x[:-1] - 1) ** 2))
def F6(x): return float(np.sum(np.abs(x + 0.5) ** 2))
def F7(x): return float(np.sum(np.arange(1, len(x) + 1) * x ** 4) + np.random.random())   # with noise, as in GWO
def F8(x): return float(np.sum(-x * np.sin(np.sqrt(np.abs(x)))))
def F9(x): return float(np.sum(x ** 2 - 10 * np.cos(2 * np.pi * x)) + 10 * len(x))


def F10(x):
    d = len(x)
    return float(-20 * np.exp(-0.2 * np.sqrt(np.sum(x ** 2) / d)) - np.exp(np.sum(np.cos(2 * np.pi * x)) / d) + 20 + np.e)


def F11(x): return float(np.sum(x ** 2) / 4000 - np.prod(np.cos(x / np.sqrt(np.arange(1, len(x) + 1)))) + 1)


def F12(x):
    d = len(x)
    y = (x + 1) / 4
    return float((np.pi / d) * (10 * np.sin(np.pi * (1 + y[0])) ** 2
                                + np.sum(y[:-1] ** 2 * (1 + 10 * np.sin(np.pi * (1 + y[1:])) ** 2)) + y[-1] ** 2)
                 + np.sum(_ufun(x, 10, 100, 4)))


def F13(x):
    return float(0.1 * (np.sin(3 * np.pi * x[0]) ** 2 + np.sum((x[:-1] - 1) ** 2 * (1 + np.sin(3 * np.pi * x[1:]) ** 2))
                        + (x[-1] - 1) ** 2 * (1 + np.sin(2 * np.pi * x[-1]) ** 2)) + np.sum(_ufun(x, 5, 100, 4)))


_aS = np.array([[-32, -16, 0, 16, 32] * 5, [v for v in (-32, -16, 0, 16, 32) for _ in range(5)]], dtype=float)


def F14(x):
    bS = np.sum((x[:, None] - _aS) ** 6, axis=0)
    return float((1 / 500 + np.sum(1 / (np.arange(1, 26) + bS))) ** -1)


_aK = np.array([.1957, .1947, .1735, .16, .0844, .0627, .0456, .0342, .0323, .0235, .0246])
_bK = 1 / np.array([.25, .5, 1, 2, 4, 6, 8, 10, 12, 14, 16])


def F15(x):
    return float(np.sum((_aK - (x[0] * (_bK ** 2 + x[1] * _bK)) / (_bK ** 2 + x[2] * _bK + x[3])) ** 2))


def F16(x):
    return float(4 * x[0] ** 2 - 2.1 * x[0] ** 4 + x[0] ** 6 / 3 + x[0] * x[1] - 4 * x[1] ** 2 + 4 * x[1] ** 4)


def F17(x):
    return float((x[1] - x[0] ** 2 * 5.1 / (4 * np.pi ** 2) + 5 / np.pi * x[0] - 6) ** 2
                 + 10 * (1 - 1 / (8 * np.pi)) * np.cos(x[0]) + 10)


def F18(x):
    a, b = x[0], x[1]
    return float((1 + (a + b + 1) ** 2 * (19 - 14 * a + 3 * a ** 2 - 14 * b + 6 * a * b + 3 * b ** 2))
                 * (30 + (2 * a - 3 * b) ** 2 * (18 - 32 * a + 12 * a ** 2 + 48 * b - 36 * a * b + 27 * b ** 2)))


_cH = np.array([1, 1.2, 3, 3.2])
_aH3 = np.array([[3, 10, 30], [.1, 10, 35], [3, 10, 30], [.1, 10, 35]])
_pH3 = np.array([[.3689, .117, .2673], [.4699, .4387, .747], [.1091, .8732, .5547], [.03815, .5743, .8828]])
_aH6 = np.array([[10, 3, 17, 3.5, 1.7, 8], [.05, 10, 17, .1, 8, 14], [3, 3.5, 1.7, 10, 17, 8], [17, 8, .05, 10, .1, 14]])
_pH6 = np.array([[.1312, .1696, .5569, .0124, .8283, .5886], [.2329, .4135, .8307, .3736, .1004, .9991],
                 [.2348, .1415, .3522, .2883, .3047, .6650], [.4047, .8828, .8732, .5743, .1091, .0381]])


def F19(x): return float(-np.sum(_cH * np.exp(-np.sum(_aH3 * (x - _pH3) ** 2, axis=1))))
def F20(x): return float(-np.sum(_cH * np.exp(-np.sum(_aH6 * (x - _pH6) ** 2, axis=1))))


_aSH = np.array([[4, 4, 4, 4], [1, 1, 1, 1], [8, 8, 8, 8], [6, 6, 6, 6], [3, 7, 3, 7], [2, 9, 2, 9], [5, 5, 3, 3],
                 [8, 1, 8, 1], [6, 2, 6, 2], [7, 3.6, 7, 3.6]])
_cSH = np.array([.1, .2, .2, .4, .4, .6, .3, .7, .5, .5])


def _shekel(x, m): return float(-np.sum(1 / (np.sum((x - _aSH[:m]) ** 2, axis=1) + _cSH[:m])))
def F21(x): return _shekel(x, 5)
def F22(x): return _shekel(x, 7)
def F23(x): return _shekel(x, 10)


_DETAILS = {  # name: (lb, ub, dim)
    'F1': (-100, 100, 30), 'F2': (-10, 10, 30), 'F3': (-100, 100, 30), 'F4': (-100, 100, 30), 'F5': (-30, 30, 30),
    'F6': (-100, 100, 30), 'F7': (-1.28, 1.28, 30), 'F8': (-500, 500, 30), 'F9': (-5.12, 5.12, 30),
    'F10': (-32, 32, 30), 'F11': (-600, 600, 30), 'F12': (-50, 50, 30), 'F13': (-50, 50, 30),
    'F14': (-65.536, 65.536, 2), 'F15': (-5, 5, 4), 'F16': (-5, 5, 2), 'F17': ([-5, 0], [10, 15], 2), 'F18': (-2, 2, 2),
    'F19': (0, 1, 3), 'F20': (0, 1, 6), 'F21': (0, 10, 4), 'F22': (0, 10, 4), 'F23': (0, 10, 4)}


def get_functions_details(name):
    """Returns lb, ub, dim and the function for name = 'F1' ... 'F23' (as Get_Functions_details.m does)."""
    lb, ub, dim = _DETAILS[name]
    return lb, ub, dim, globals()[name]

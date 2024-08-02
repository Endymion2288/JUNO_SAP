"""
本模块定义了一些常数和物理参数，用于光子生成和顶点生成的计算。

常数:
- Ri: 液闪半径，单位m
- Ro: PMT球心构成的球半径，单位m
- n_water: 水的折射率
- n_LS: 液闪的折射率
- n_glass: 玻璃的折射率
- c_0: 光速，单位m/s
- r_PMT: PMT的半径，单位m
- TAU_d: 单位ns
- TAU_r: 单位ns
- NORM_FACTOR: 期望的归一化系数
- T_MAX: 只考虑500ns以内产生的光子
- PRECISION: expectation取样时的间隔为其倒数
- n_photon_max: 光子数
"""
import scipy.constants


# 常数定义
Ri = 17.71 # 液闪半径，单位m
Ro = 19.5 # PMT球心构成的球半径，单位m
n_water = 1.33 # 水的折射率
n_LS = 1.48 # 液闪的折射率
n_glass = 1.5 # 玻璃的折射率
c_0 = scipy.constants.c # 光速，单位m/s
r_PMT = 0.508/2 # PMT的半径，单位m
TAU_d = 10 #单位ns
TAU_r = 5 #单位ns
NORM_FACTOR = TAU_d**2/(TAU_d+TAU_r)*150 # 期望的归一化系数
T_MAX = 500 # 只考虑500ns以内产生的光子
PRECISION = 1000 # expectation取样时的间隔为其倒数
n_photon_max = 10000 # 光子数

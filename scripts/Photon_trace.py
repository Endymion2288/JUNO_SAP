"""
本模块提供了用于光子追踪的工具函数，包括角度限制和折射角计算。

函数:
- restrict: 限制角度范围在 [-π, π] 之间
- restrict1_2: 限制角度范围在 [-π/2, π/2] 之间
- calculate_refraction_angle: 计算折射出射角，考虑全反射情况
- Photon_trace_refraction: 给定入射光线的一般式，输出折射光线的相关信息
- Photon_trace_reflection: 给定入射光线的一般式，输出反射光线的相关信息
- Process_refr_only: 处理仅有折射的过程
- Process_refl_refr: 处理出射的过程
- run_optical_process: 运行光学过程
- simplized_run_optical_process: 精简版的光学过程
- hit_and_distance: 判断光子是否打中PMT，以及计算打中时光子走过的距离

常量:
- radius: 液闪球半径
- x_PMT: PMT 的 x 坐标
- delta: 用于判断是否为 0 的阈值
"""
import numpy as np
from . import Plane_Geometry_Tools as PGT
from . import Confirm_Plane as CP
from . import utils


radius = utils.Ri     #液闪球半径 radius
x_PMT = 0          # 要注意！wxc已经将y_PMT变成magic number了
delta = 1e-7 # 用于判断是否为0的阈值

def restrict(theta):
    '''
    限制范围
    ---> 自动兼容数组
    '''
    # 这一步排除Nan
    finite_theta = np.isfinite(theta)
    theta[finite_theta] = np.mod(theta[finite_theta] + np.pi, 2 * np.pi) - np.pi

    return theta

def restrict1_2(theta):
    '''
    限制范围
    ---> 自动兼容数组
    '''
    theta = np.mod(theta + np.pi/2, 2 * np.pi) - np.pi/2
    return theta

def calculate_refraction_angle(n1, theta1, n2):
    """
    计算折射出射角，考虑全反射情况
    
    参数:
    n1: 入射介质的折射率，液闪取1.48  -->数字
    theta1: 入射角（弧度）-----> 数组
    n2: 出射介质的折射率，水取1.33  -->数字
    
    返回:
    theta2: 一个数组，元素是出射角（弧度）或者表示全反射的字符串
    """
    # 计算 sin(theta2)
    sin_theta2 = (n1 / n2) * np.sin(theta1)

    # 判断是否发生全反射
    result = np.empty_like(sin_theta2, dtype=object)
    mask = np.abs(sin_theta2) > 1
    #print('mask=',~mask)
    result[mask] = "全反射"
    result[~mask] = np.arcsin(sin_theta2[~mask])

    return result


def Photon_trace_refraction(A, B, C, up_down, y_init):
    '''
    给定入射光线的一般式 Ax + By + C = 0 , up_down表示光线
    射向上方还是射向下方， 用以确定角度
    输出折射光线的相关信息

    参数：
    A, B, C：直线参数
    up_down：光线向上射还是向下射的判据,若是正数，则表明向上，若负数则向下
             一般取出射角度
    y_init:光线出射点的纵坐标 

    返回：
    A_refr, B_refr, C_refr:反射光线参数   
    angle_of_refr：折射光线与x轴夹角（蕴含了唯一的出射方向）
    y_refr:抵达的点的纵坐标
     
    ----->   完全、彻底的数组操作
    ----->   如果是全反射，对应返回结果全是nan
    '''
    beta = PGT.line_angle_with_x_axis(A, B)
    beta[up_down < 0] -= np.pi

    x1,y1,x2,y2 = PGT.line_circle_intersection(A, B, C, utils.Ri)

    #### 这边因为计算精度有误差，有时候会犯错，不过概率很低，小于5%
    #if np.any([np.array_equal(arr, None) for arr in result_1]):
    #   print("No intersection found.")

    y_diff1 = (y1 - y_init) * up_down

    y_refr = np.where(y_diff1 > delta, y1, y2)
    x_refr = np.where(y_diff1 > delta, x1, x2)

    x_refr = x_refr.astype(np.float64)
    y_refr = y_refr.astype(np.float64)


    alpha = np.arctan2(y_refr, x_refr)

    theta_inci = restrict1_2(beta - alpha)
    n1 = utils.n_LS
    n2 = utils.n_water
    theta_refr = calculate_refraction_angle(n1, theta_inci, n2)

    mask_total_internal_reflection = theta_refr == "全反射"
    theta_refr_num = np.full(theta_refr.shape, np.nan)
    theta_refr_num[~mask_total_internal_reflection] = theta_refr\
        [~mask_total_internal_reflection].astype(float)

    angle_of_refr = restrict(alpha + theta_refr_num)

    A_refr, B_refr, C_refr = PGT.line_equation_from_point_and_angle(x_refr, y_refr, angle_of_refr)

    # 这一步貌似没必要：确保把全反射的地方全改成nan
    A_refr = np.where(mask_total_internal_reflection, np.nan, A_refr)
    B_refr = np.where(mask_total_internal_reflection, np.nan, B_refr)
    C_refr = np.where(mask_total_internal_reflection, np.nan, C_refr)
    angle_of_refr = np.where(mask_total_internal_reflection, np.nan, angle_of_refr)

    return A_refr, B_refr, C_refr, angle_of_refr

def Photon_trace_reflection (A, B, C, up_down, y_init):
    '''
    给定入射光线的一般式 Ax + By + C = 0 , up_down表示光线
    射向上方还是射向下方， 用以确定角度
    输出反射光线的相关信息

    参数：
    A, B, C：直线参数
    up_down：光线向上射还是向下射的判据,若是正数，则表明向上，若负数则向下
             可以取出射角度，也可以取 y(传播过程中一点)-y(出射点)
    y_init:光线出射点的纵坐标 

    返回：
    A_refl, B_refl, C_refl:反射光线参数
    angle_of_refl：折射光线与x轴夹角（蕴含了唯一的出射方向）
    y_refl:抵达的点的纵坐标

    ----->   完全、彻底的数组操作
    '''
    beta = PGT.line_angle_with_x_axis(A, B)
    beta[up_down < 0] -= np.pi

    x1, y1, x2, y2 = PGT.line_circle_intersection(A, B, C, utils.Ri)

    y_diff1 = (y1 - y_init) * up_down

    y_refl = np.where(y_diff1 > delta, y1, y2)
    x_refl = np.where(y_diff1 > delta, x1, x2)

    x_refl = x_refl.astype(np.float64)
    y_refl = y_refl.astype(np.float64)

    alpha = np.arctan2(y_refl, x_refl)

    theta_inci = restrict1_2(beta - alpha)
    angle_of_refl = restrict(alpha - theta_inci)
    angle_of_refl -= np.pi * np.sign(angle_of_refl)

    A_refl, B_refl, C_refl = PGT.line_equation_from_point_and_angle(x_refl, y_refl, angle_of_refl)

    return A_refl, B_refl, C_refl, angle_of_refl, y_refl


def Process_refr_only(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT):
    '''
    处理仅有折射的过程

    参数：
    r_vertex, theta_vertex：顶点坐标  -----> 建议都是数字，因为顶点我们是单独处理的
                                     -----> 但是无所谓
    beta_vertex：光线出射角度   ---->数组

    y_PMT, radius_PMT    -----> 这个还得是数组，因为每个光线平面不同，参数不同

    返回：
    hits_PMT：由True或False组成的数组，表示对应光线能不能打到
    '''
    x_vertex = r_vertex * np.sin(theta_vertex)
    y_vertex = r_vertex * np.cos(theta_vertex)
    A_vertex, B_vertex, C_vertex = PGT.line_equation_from_point_and_angle\
        (x_vertex, y_vertex, beta_vertex)
    up_down = beta_vertex

    A_refr, B_refr, C_refr, angle_of_refr = Photon_trace_refraction\
        (A_vertex, B_vertex, C_vertex, up_down, y_vertex)

    y_PMT_array = np.full(A_refr.shape, y_PMT)
    distances = PGT.line_point_distance\
        (A_refr, B_refr, C_refr, y_PMT_array)
    hits_PMT = (distances <= radius_PMT) & (angle_of_refr > 0)

    return hits_PMT        # 最终版本这里变成了hits_PMT   也就是后面别忘了再加一个求和

def Process_refl_refr(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT):
    '''
    出射的过程

    参数：
    r_vertex, theta_vertex：顶点坐标
    beta_vertex：光线出射角度
    y_PMT, radius_PMT：PMT参数，取决于平面

    返回：
    hits_PMT: 若为True，表示可以打到；若为False，打不到
    '''
    # 计算光线出射的直线方程
    x_vertex = r_vertex * np.sin(theta_vertex)
    y_vertex = r_vertex * np.cos(theta_vertex)
    A_vertex, B_vertex, C_vertex = PGT.line_equation_from_point_and_angle\
        (x_vertex, y_vertex, beta_vertex)
    up_down = beta_vertex

    #计算光线反射的情况
    A_refl, B_refl, C_refl, angle_of_refl, y_refl = Photon_trace_reflection\
        (A_vertex, B_vertex, C_vertex, up_down, y_vertex)

    #将反射光线看成出射的光线，反射的点看成出射点，计算光线反射后折射的情况
    A_refr, B_refr, C_refr, angle_of_refr = Photon_trace_refraction\
        (A_refl, B_refl, C_refl, angle_of_refl, y_refl)

    #判断能否打到PMT
    y_PMT_array = np.full(A_refr.shape, y_PMT)
    distances = PGT.line_point_distance(A_refr, B_refr, C_refr, y_PMT_array)
    hits_PMT = (distances <= radius_PMT) & (angle_of_refr > 0)

    return hits_PMT

def run_optical_process(radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init):
    '''
    注意一下范围：
    theta：0到pi
    phi：0到2pi

    输入：
    radius_vertex_init, theta_vertex_init：顶点的坐标，认为是数字  ！！！
    theta_photon_init, phi_photon_init：光线的参数，数组

    输出：
    希望输出四个数组judge_refr_only, judge_refl_refr, distance_refr_only, distance_refl_refr
    judge_refr_only：仅折射能否打到
    judge_refl_refr：反射+折射能否打到
    distance_refr_only:折射抵达的距离
    distance_refl_refr:反射折射抵达的距离
    '''

    #先计算参数
    radius = 17.71
    radius_vertex = radius_vertex_init   #顶点的半径是不会变的
    radius_PMT, y_PMT, theta_vertex, beta_vertex = CP.parameter_calculation\
        (radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init)
    #下面所以东西只有radius_vertex是数字

    # 判断能不能打到，并对打不到的情况直接赋予False
    mask = np.isnan(radius_PMT)
    judge_refr_only = np.full(theta_vertex.shape,False,dtype=bool)
    judge_refl_refr = np.full(theta_vertex.shape,False,dtype=bool)

    #得到true or false的两个数组
    judge_refr_only[~mask] = Process_refr_only\
        (radius_vertex, theta_vertex[~mask], beta_vertex[~mask], y_PMT[~mask], radius_PMT[~mask])
    judge_refl_refr[~mask] = Process_refl_refr\
        (radius_vertex, theta_vertex[~mask], beta_vertex[~mask], y_PMT[~mask], radius_PMT[~mask])


    # 顶点xy的坐标，注意如果没有值则赋nan
    x_vertex = radius_vertex * np.sin(theta_vertex)
    y_vertex = radius_vertex * np.cos(theta_vertex)

    distance_refr_only = np.zeros_like(theta_vertex.shape)
    distance_refl_refr = np.zeros_like(theta_vertex.shape)


    #对折射能达到的distance赋值
    A_vertex, B_vertex, C_vertex = PGT.line_equation_from_point_and_angle\
        (x_vertex[judge_refr_only],y_vertex[judge_refr_only],beta_vertex[judge_refr_only])
    A_refr, B_refr, C_refr, _ = Photon_trace_refraction\
        (A_vertex,B_vertex,C_vertex,beta_vertex[judge_refr_only],y_vertex[judge_refr_only])
    x1, y1, x2, y2 =\
          PGT.line_circle_intersection\
        (A_vertex, B_vertex, C_vertex, radius)
    x_refr = np.where((y1 - y_vertex[judge_refr_only])\
                       * beta_vertex[judge_refr_only] > 1e-7, x1, x2)
    y_refr = np.where((y1 - y_vertex[judge_refr_only])\
                       * beta_vertex[judge_refr_only] > 1e-7, y1, y2)
    x1, y1, x2, y2 = PGT.line_circle_intersection\
        (A_refr, B_refr, C_refr + B_refr*y_PMT[judge_refr_only], radius_PMT[judge_refr_only])
    x_hit = np.where(y1<y2,x1,x2)
    y_hit = np.where(y1<y2,y1+y_PMT[judge_refr_only],y2+y_PMT[judge_refr_only])
    distance_refr_only[judge_refr_only] = np.sqrt((x_refr-x_vertex[judge_refr_only])**2\
                                                  +(y_refr-y_vertex[judge_refr_only])**2)\
                                                      + np.sqrt((x_hit-x_refr)**2+(y_hit-y_refr)**2)

    #对反射再折射的distance赋值
    A_vertex, B_vertex, C_vertex = PGT.line_equation_from_point_and_angle\
        (x_vertex[judge_refl_refr], y_vertex[judge_refl_refr], beta_vertex[judge_refl_refr])
    x1, y1, x2, y2 = PGT.line_circle_intersection\
        (A_vertex, B_vertex, C_vertex, radius)
    x_refr = np.where((y1 - y_vertex[judge_refr_only])\
                       * beta_vertex[judge_refr_only] > 1e-7, x1, x2)
    y_refr = np.where((y1 - y_vertex[judge_refr_only])\
                       * beta_vertex[judge_refr_only] > 1e-7, y1, y2)
    A_refl, B_refl, C_refl, angle_of_refl, y_refl = Photon_trace_reflection\
        (A_vertex, B_vertex, C_vertex, beta_vertex[judge_refr_only], y_vertex[judge_refr_only])
    x1, y1, x2, y2 = PGT.line_circle_intersection(A_refl, B_refl, C_refl, radius)
    x_refl = np.where((y1 - y_refr) * angle_of_refl > 1e-7, x1, x2)
    y_refl = np.where((y1 - y_refr) * angle_of_refl > 1e-7, y1, y2)
    A_refr2, B_refr2, C_refr2,_ = Photon_trace_refraction\
        (A_refl, B_refl, C_refl, angle_of_refl, y_refr)
    x1, y1, x2, y2 = PGT.line_circle_intersection\
        (A_refr2, B_refr2, C_refr2 + B_refr2*y_PMT[judge_refl_refr], radius_PMT[judge_refl_refr])
    x_hit = np.where(y1<y2,x1,x2)
    y_hit = np.where(y1<y2,y1+y_PMT[judge_refr_only],y2+y_PMT[judge_refr_only])
    distance_refl_refr[judge_refr_only] += np.sqrt((x_refr-x_vertex[judge_refr_only])**2\
                                                   +(y_refr-y_vertex[judge_refr_only])**2)
    distance_refl_refr[judge_refr_only] += np.sqrt((x_refl-x_refr)**2+(y_refl-y_refr)**2)
    distance_refl_refr[judge_refr_only] += np.sqrt((x_hit-x_refl)**2+(y_hit-y_refl)**2)

    return judge_refr_only, judge_refl_refr, distance_refr_only, distance_refl_refr

def simplized_run_optical_process(radius_vertex_init, theta_vertex_init,\
                                   theta_photon_init, phi_photon_init):
    '''
    上面一个函数的精简版
    注意一下范围：
    theta：0到pi
    phi：0到2pi

    输入：
    radius_vertex_init, theta_vertex_init：顶点的坐标，认为是数字  ！！！
    theta_photon_init, phi_photon_init：光线的参数，数组

    输出：
    输出两个数组，分别反映折射有没有打到，反射有没有打到
    '''
    radius_vertex = radius_vertex_init   #顶点的半径是不会变的
    radius_PMT, y_PMT, theta_vertex, beta_vertex = CP.parameter_calculation\
        (radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init)
    #下面所以东西只有radius_vertex是数字

    # 判断能不能打到，并对打不到的情况直接赋予False
    mask = np.isnan(radius_PMT)

    judge_refr_only = np.full(theta_vertex.shape,False,dtype=bool)
    judge_refl_refr = np.full(theta_vertex.shape,False,dtype=bool)

    # 顶点xy的坐标，注意如果没有值则赋nan
    x_vertex = radius_vertex * np.sin(theta_vertex)
    y_vertex = radius_vertex * np.cos(theta_vertex)

    judge_refr_only[~mask] = Process_refr_only\
        (radius_vertex, theta_vertex[~mask], beta_vertex[~mask], y_PMT[~mask], radius_PMT[~mask])
    judge_refl_refr[~mask] = Process_refl_refr\
        (radius_vertex, theta_vertex[~mask], beta_vertex[~mask], y_PMT[~mask], radius_PMT[~mask])
    return judge_refr_only, judge_refl_refr

def hit_and_distance(radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init):
    '''
    判断光子是否打中PMT，以及计算打中时光子走过的距离

    参数取值范围：
    theta：0到pi
    phi：0到2pi

    输入：
    radius_vertex_init, theta_vertex_init：（单个）顶点的坐标
    theta_photon_init, phi_photon_init：光线的参数（数组）

    输出：
    distance_pre_refr:折射前的距离
    distance_refr:折射到击中的距离
    没打中的地方赋值为nan
    '''
    #先计算参数
    radius = utils.Ri
    radius_vertex = radius_vertex_init   #顶点的半径是不会变的
    radius_PMT, y_PMT, theta_vertex, beta_vertex = CP.parameter_calculation\
        (radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init)
    #下面所以东西只有radius_vertex是数字

    # 判断能不能打到，并对打不到的情况直接赋予False
    mask = np.isnan(radius_PMT)
    judge_refr_only = np.full(theta_vertex.shape,False,dtype=bool)

    #得到true or false的两个数组
    #只考虑第一次折射出的光线
    judge_refr_only[~mask] = Process_refr_only\
        (radius_vertex, theta_vertex[~mask], beta_vertex[~mask], y_PMT[~mask], radius_PMT[~mask])

    # 顶点xy的坐标，注意如果没有值则赋nan
    x_vertex = np.array(radius_vertex * np.sin(theta_vertex), dtype=np.float64)
    y_vertex = np.array(radius_vertex * np.cos(theta_vertex), dtype=np.float64)

    distance_pre_refr = np.zeros_like(theta_vertex)
    distance_refr = np.zeros_like(theta_vertex)

    #对折射能达到的distance赋值
    A_vertex, B_vertex, C_vertex = PGT.line_equation_from_point_and_angle\
        (x_vertex[judge_refr_only],y_vertex[judge_refr_only],beta_vertex[judge_refr_only])
    A_refr, B_refr, C_refr, _ = Photon_trace_refraction\
        (A_vertex,B_vertex,C_vertex,beta_vertex[judge_refr_only],y_vertex[judge_refr_only])
    x1, y1, x2, y2 = PGT.line_circle_intersection\
        (A_vertex, B_vertex, C_vertex, radius)
    x_refr = np.where((y1 - y_vertex[judge_refr_only]) * beta_vertex[judge_refr_only]\
                       > delta, x1, x2)
    y_refr = np.where((y1 - y_vertex[judge_refr_only]) * beta_vertex[judge_refr_only]\
                       > delta, y1, y2)
    x1, y1, x2, y2 = PGT.line_circle_intersection(A_refr, B_refr,\
                                                   C_refr + B_refr*y_PMT[judge_refr_only],\
                                                      radius_PMT[judge_refr_only])
    x_hit = np.where(y1<y2,x1,x2)
    y_hit = np.where(y1<y2,y1+y_PMT[judge_refr_only],y2+y_PMT[judge_refr_only])

    if x_refr is not None:
        x_refr = x_refr.astype(np.float64)
    if y_refr is not None:
        y_refr = y_refr.astype(np.float64)
    if x_hit is not None:
        x_hit = x_hit.astype(np.float64)
    if y_hit is not None:
        y_hit = y_hit.astype(np.float64)

    distance_pre_refr[judge_refr_only] = np.sqrt(np.square((x_vertex[judge_refr_only]-x_refr))\
                                                 +np.square((y_vertex[judge_refr_only]-y_refr)))

    distance_refr[judge_refr_only] = np.sqrt(np.square((x_hit-x_refr))+np.square((y_hit-y_refr)))

    return distance_pre_refr, distance_refr

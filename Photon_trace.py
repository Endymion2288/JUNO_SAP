import matplotlib.pyplot as plt
import numpy as np
import Plane_Geometry_Tools
from Plane_Geometry_Tools import line_circle_intersection
from Plane_Geometry_Tools import line_point_distance
from Plane_Geometry_Tools import line_equation_from_point_and_angle
from Plane_Geometry_Tools import line_angle_with_x_axis
from Confirm_Plane import parameter_calculation


radius = 17.71     #液闪球半径 radius
x_PMT = 0

def restrict(theta):
    '''
    限制范围
    '''
    theta = np.mod(theta + np.pi, 2 * np.pi) - np.pi
    return theta

def restrict1_2(theta):
    '''
    限制范围
    '''
    theta = np.mod(theta + np.pi/2, 2 * np.pi/2) - np.pi/2
    return theta

def calculate_refraction_angle(n1, theta1, n2):
    """
    计算折射出射角，考虑全反射情况
    
    参数:
    n1: 入射介质的折射率，液闪取1.48
    theta1: 入射角（弧度）
    n2: 出射介质的折射率，水取1.33
    
    返回:
    theta2: 出射角（弧度）或者表示全反射的字符串
    """
    # 计算 sin(theta2)
    sin_theta2 = (n1 / n2) * np.sin(theta1)
    
    # 判断是否发生全反射
    if abs(sin_theta2) > 1:
        return "全反射"  # 返回表示全反射的字符串
    else:
        # 计算 theta2
        theta2 = np.arcsin(sin_theta2)
        return theta2
    

def Photon_trace_refraction (A, B, C, up_down, y_init):
    '''
    给定入射光线的一般式 Ax + By + C = 0 , up_down表示光线
    射向上方还是射向下方， 用以确定角度
    输出折射光线的相关信息

    参数：
    A, B, C：直线参数
    up_down：光线向上射还是向下射的判据
    y_init:光线出射点的纵坐标 

    返回：
    A_refr, B_refr, C_refr:折射光线参数
    angle_of_refr：折射光线与x轴夹角（蕴含了唯一的出射方向）
    '''
    # 计算光线的角度beta
    beta = line_angle_with_x_axis(A, B)
    if up_down < 0 :
        beta -= np.pi

    # 计算光线与圆周的交点,考虑到射出方向，一定有(y_refr - y_init)和 un_down 符号相同
    (x1, y1), (x2, y2) = line_circle_intersection(A, B, C, radius=17.71)
    if (y1-y_init)*up_down > 1e-7:    #一个疑问:(y1-y_init)*up_down > (y2-y_init)*up_down会不会更准确
        (x_refr,y_refr) = (x1,y1)
    else:
        (x_refr,y_refr) = (x2,y2)  # 可能的优化：若y_refr<0 直接停止

    # 计算交点对应的角度alpha
    alpha = np.arctan2(y_refr, x_refr)

    #计算折射
    theta_inci = restrict1_2(beta - alpha)
    n1 = 1.48
    n2 = 1.33
    theta_refr = calculate_refraction_angle(n1, theta_inci, n2)
    if theta_refr == "全反射":
        return 0,0,0,0
    angle_of_refr = restrict(alpha + theta_refr)      #折射光线和x轴夹角
    A_refr, B_refr, C_refr = line_equation_from_point_and_angle(x_refr, y_refr, angle_of_refr)
    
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
    '''
    # 计算光线的角度beta
    beta = line_angle_with_x_axis(A, B)
    if up_down < 0 :
        beta -= np.pi

    # 计算光线与圆周的交点,考虑到射出方向，一定有(y_refr - y_init)和 un_down 符号相同
    (x1, y1), (x2, y2) = line_circle_intersection(A, B, C, radius=17.71)
    if (y1-y_init)*up_down > 1e-7:    
        (x_refl,y_refl) = (x1,y1)
    else:
        (x_refl,y_refl) = (x2,y2)  

    # 计算交点对应的角度alpha
    alpha = np.arctan2(y_refl, x_refl)

    #计算折射
    theta_inci = restrict1_2(beta - alpha)
    theta_refl = theta_inci
    angle_of_refl = restrict(alpha - theta_inci)       #折射光线和x轴夹角
    angle_of_refl = angle_of_refl - np.pi * np.sign(angle_of_refl)  #反射，要对于角度做一个变化
    A_refl, B_refl, C_refl = line_equation_from_point_and_angle(x_refl, y_refl, angle_of_refl)
    return A_refl, B_refl, C_refl, angle_of_refl, y_refl   #留着y_refl有用

def Process_refr_only(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT):
    '''
    处理仅有折射的过程

    参数：
    r_vertex, theta_vertex：顶点坐标
    beta_vertex：光线出射角度

    返回：
    Judge: 若为True，表示可以打到；若为False，打不到
    '''
    # 计算光线出射的直线方程
    x_vertex = r_vertex * np.sin(theta_vertex)
    y_vertex = r_vertex * np.cos(theta_vertex)
    A_vertex, B_vertex, C_vertex = line_equation_from_point_and_angle(x_vertex, y_vertex, beta_vertex)
    up_down = beta_vertex
    
    #全反射判断
    result = Photon_trace_refraction(A_vertex, B_vertex, C_vertex, up_down, y_vertex)
    if result == (0,0,0,0):
        return False
    
    #计算光线折射的情况
    A_refr, B_refr, C_refr, angle_of_refr= result

    #判断能否打到PMT
    if angle_of_refr < 0:
        return False
    elif line_point_distance(A_refr, B_refr, C_refr, 0, y_PMT) > radius_PMT:
        return False
    return True

def Process_refl_refr(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT):
    '''
    处理反射-折射的过程

    参数：
    r_vertex, theta_vertex：顶点坐标
    beta_vertex：光线出射角度

    返回：
    Judge: 若为True，表示可以打到；若为False，打不到
    '''
    # 计算光线出射的直线方程
    x_vertex = r_vertex * np.sin(theta_vertex)
    y_vertex = r_vertex * np.cos(theta_vertex)
    A_vertex, B_vertex, C_vertex = line_equation_from_point_and_angle(x_vertex, y_vertex, beta_vertex)
    up_down = beta_vertex

    #计算光线反射的情况
    A_refl, B_refl, C_refl, angle_of_refl, y_refl = Photon_trace_reflection (A_vertex, B_vertex, C_vertex, up_down, y_vertex)
    
    #将反射光线看成出射的光线，反射的点看成出射点，计算光线反射后折射的情况
    result = Photon_trace_refraction(A_refl, B_refl, C_refl, angle_of_refl, y_refl)

    #全反射判断
    result = Photon_trace_refraction(A_refl, B_refl, C_refl, angle_of_refl, y_refl)
    if result == (0,0,0,0):
        return False
    A_refr, B_refr, C_refr, angle_of_refr = result

    #判断能否打到PMT
    if angle_of_refr < 0:
        return False
    elif line_point_distance(A_refr, B_refr, C_refr, 0, y_PMT) > radius_PMT:
        return False
    return True

def run_optical_process(radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init):
    '''
    注意一下范围：
    theta：0到pi
    phi：0到2pi
    '''
    radius = 17.71     
    x_PMT = 0
    radius_vertex = radius_vertex_init
    result_do = parameter_calculation(radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init)
    if result_do =='No_Answer':
        return [False,False,[0,0]]
    radius_PMT, y_PMT, theta_vertex, beta_vertex = result_do
    print('result_do=',result_do)
    x_vertex = radius_vertex * np.cos(theta_vertex)
    y_vertex = radius_vertex * np.sin(theta_vertex)
    judge_refr_only = Process_refr_only(radius_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT)
    judge_refl_refr = Process_refl_refr(radius_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT)
    distance_of_photon_trace = [0,0]    # 第一个元素是折射路程，第二个元素是反射-折射路程
    if judge_refr_only == True:
        x_vertex = radius_vertex * np.sin(theta_vertex)
        y_vertex = radius_vertex * np.cos(theta_vertex)
        A_vertex, B_vertex, C_vertex = line_equation_from_point_and_angle(x_vertex, y_vertex, beta_vertex)
        A_refr, B_refr, C_refr, angle_of_refr = Photon_trace_refraction(A_vertex, B_vertex, C_vertex, beta_vertex, y_vertex) #可能0000
        (x1, y1), (x2, y2) = line_circle_intersection(A_vertex, B_vertex, C_vertex, radius)
        x_refr, y_refr = (x1, y1) if (y1 - y_vertex) * beta_vertex > 1e-7 else (x2, y2)
        (x1, y1), (x2, y2) = line_circle_intersection(A_refr, B_refr, C_refr + B_refr*y_PMT, radius_PMT)
        x_hit, y_hit = (x1, y1+y_PMT) if y1 < y2 else (x2, y2+y_PMT)
        distance_of_photon_trace[0] = np.sqrt((x_refr-x_vertex)**2+(y_refr-y_vertex)**2) + np.sqrt((x_hit-x_refr)**2+(y_hit-y_refr)**2)
    if judge_refl_refr == True:
        x_vertex = radius_vertex * np.sin(theta_vertex)
        y_vertex = radius_vertex * np.cos(theta_vertex)
        A_vertex, B_vertex, C_vertex = line_equation_from_point_and_angle(x_vertex, y_vertex, beta_vertex)
        A_refr, B_refr, C_refr, angle_of_refr = Photon_trace_refraction(A_vertex, B_vertex, C_vertex, beta_vertex, y_vertex) #可能0000
        (x1, y1), (x2, y2) = line_circle_intersection(A_vertex, B_vertex, C_vertex, radius)
        x_refr, y_refr = (x1, y1) if (y1 - y_vertex) * beta_vertex > 1e-7 else (x2, y2)
        A_refl, B_refl, C_refl, angle_of_refl, y_refl = Photon_trace_reflection(A_vertex, B_vertex, C_vertex, beta_vertex, y_vertex)
        (x1, y1), (x2, y2) = line_circle_intersection(A_refl, B_refl, C_refl, radius)
        x_refl, y_refl = (x1, y1) if (y1 - y_refr) * angle_of_refl > 1e-7 else (x2, y2)
        A_refr2, B_refr2, C_refr2, angle_of_refr2 = Photon_trace_refraction(A_refl, B_refl, C_refl, angle_of_refl, y_refr)
        (x1, y1), (x2, y2) = line_circle_intersection(A_refr2, B_refr2, C_refr2 + B_refr2*y_PMT, radius_PMT)
        x_hit, y_hit = (x1, y1+y_PMT) if y1 < y2 else (x2, y2+y_PMT)
        distance_of_photon_trace[1] += np.sqrt((x_refr-x_vertex)**2+(y_refr-y_vertex)**2)
        distance_of_photon_trace[1] += np.sqrt((x_refl-x_refr)**2+(y_refl-y_refr)**2)
        distance_of_photon_trace[1] += np.sqrt((x_hit-x_refl)**2+(y_hit-y_refl)**2)

    return judge_refr_only, judge_refl_refr, distance_of_photon_trace

'''
一个主程序，先码了
r_vertex = np.random.uniform(0, radius)
theta_vertex = np.random.uniform(0, np.pi)
theta_photon = np.random.uniform(0, np.pi)

phi = np.random.uniform(0.5*np.pi, 0.5*np.pi+0.01)

result = run_optical_process(r_vertex, theta_vertex, theta_photon, phi)
print(result)
'''

    


    



    
    






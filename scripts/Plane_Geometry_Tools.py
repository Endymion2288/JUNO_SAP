"""
本模块提供了一些用于平面几何计算的工具函数。

函数:
- line_circle_intersection: 计算给定一般式直线和圆的交点
- line_point_distance: 计算给定一般式直线和点的距离
- line_equation_from_point_and_angle: 计算给定直线上一点和角度的直线方程
- line_angle_with_x_axis: 计算给定一般式直线与 x 轴的夹角
"""
import numpy as np


def line_circle_intersection(A, B, C, radius):
    """
    计算给定一般式直线 Ax + By + C = 0 和圆 (x^2 + y^2 = radius^2) 的交点
    
    参数:
    A, B, C: 直线的一般式方程 Ax + By + C = 0 的系数
    --->（可以是储存各个光线信息的数组）
    radius: 圆的半径，可以是标量或者数组(后面算距离会用到)
    
    返回:
    x1, y1, x2, y2: 两个交点的坐标，如果没有交点则返回 (None, None), (None, None)
    x1, y1, x2, y2 是四个数组！
    """
    radius = np.asarray(radius)
    if radius.size == 1:
        radius = np.full_like(A, radius,dtype = float)

    with np.errstate(invalid='ignore'):
        is_vertical = B == 0

        x1, y1, x2, y2 = (np.full_like(A, None, dtype=object),
                          np.full_like(A, None, dtype=object),
                          np.full_like(A, None, dtype=object),
                          np.full_like(A, None, dtype=object))

        if np.any(~is_vertical):
            slope = -A[~is_vertical] / B[~is_vertical]
            intercept = -C[~is_vertical] / B[~is_vertical]

            A_num = 1 + slope**2
            B_num = 2 * slope * intercept
            C_num = intercept**2 - radius[~is_vertical]**2

            discriminant = B_num**2 - 4 * A_num * C_num
            has_intersections = discriminant >= 0

            idx_non_vertical = np.where(~is_vertical)[0]
            idx_has_intersections = np.where(has_intersections)[0]
            final_idx = idx_non_vertical[has_intersections]

            x1[final_idx] = (-B_num[has_intersections]\
                              + np.sqrt(discriminant[has_intersections])) / (2 * A_num[has_intersections])
            x2[final_idx] = (-B_num[has_intersections]\
                              - np.sqrt(discriminant[has_intersections])) / (2 * A_num[has_intersections])

            y1[final_idx] = slope[has_intersections] * x1[final_idx] + intercept[has_intersections]
            y2[final_idx] = slope[has_intersections] * x2[final_idx] + intercept[has_intersections]

        if np.any(is_vertical):
            x = -C[is_vertical] / A[is_vertical]
            within_radius = np.abs(x) <= radius[is_vertical]

            x1[is_vertical & within_radius] = x[within_radius]
            x2[is_vertical & within_radius] = x[within_radius]

            y1[is_vertical & within_radius] = np.sqrt(radius[is_vertical & within_radius]**2\
                                                       - x[within_radius]**2)
            y2[is_vertical & within_radius] = -y1[is_vertical & within_radius]

    return x1, y1, x2, y2

def line_point_distance(A, B, C, y_point):
    """
    计算给定一般式直线 Ax + By + C = 0 和点 (x_point, y_point) 的距离
    
    参数:
    A, B, C: 直线的一般式方程 Ax + By + C = 0 的系数
    ----> 承载着各个光线的信息，自然应该是数组
    x_point, y_point: 点的坐标
    ----> 每个光线对应的平面不同，进而导致y_point也是数组
    ----> 打算去掉x这一参数，因为恒为0，要注意
    
    返回:
    距离distance  也是数组
    """
    # 这个去除了强制转换格式的功能，暂时先批注掉，如果确实没影响，可以删除下面几行
    #A = np.asarray(A)
    #B = np.asarray(B)
    #C = np.asarray(C)
    #x_point = np.asarray(x_point)
    #y_point = np.asarray(y_point)

    distance = np.abs(B * y_point + C) / np.sqrt(A**2 + B**2)
    return distance

def line_equation_from_point_and_angle(x1, y1, theta):
    """
    给定直线上一点 (x1, y1) 以及它和 x 轴的夹角 θ ,计算直线方程（一般式）
    
    参数:
    x1, y1: 直线上的一点坐标
    theta: 直线与 x 轴的夹角（弧度）
    ----> 每条光线对应于圆的一个交点和一个再射出的角度，故输入均为数组
    
    返回:
    (A, B, C): 直线的一般式方程 Ax + By + C = 0 的系数
    也是数组
    """
    # 这个去除了强制转换格式的功能，暂时先批注掉，如果确实没影响，可以删除下面几行
    #x1 = np.asarray(x1)
    #y1 = np.asarray(y1)
    #theta = np.asarray(theta)

    A = np.zeros_like(theta)
    B = np.zeros_like(theta)
    C = np.zeros_like(theta)

    vertical_mask = np.isclose(np.cos(theta), 0)
    non_vertical_mask = ~vertical_mask

    A[vertical_mask] = 1
    B[vertical_mask] = 0
    C[vertical_mask] = -x1[vertical_mask]

    m = np.tan(theta[non_vertical_mask])
    A[non_vertical_mask] = m
    B[non_vertical_mask] = -1
    C[non_vertical_mask] = y1[non_vertical_mask] - m * x1[non_vertical_mask]

    return A, B, C

def line_angle_with_x_axis(A, B):
    """
    计算给定一般式直线 Ax + By + C = 0 与 x 轴的夹角 theta (0 到 pi)
    
    参数:
    A, B: 直线的一般式方程 Ax + By + C = 0 的系数
    
    返回:
    theta: 夹角（弧度制）
    """
    # 这个去除了强制转换格式的功能，暂时先批注掉，如果确实没影响，可以删除下面几行
    #A = np.asarray(A)
    #B = np.asarray(B)

    theta = np.arctan2(-A, B)
    return np.mod(theta, np.pi)

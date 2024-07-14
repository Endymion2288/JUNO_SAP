import numpy as np

def line_circle_intersection(A, B, C, radius):
    """
    计算给定一般式直线 Ax + By + C = 0 和圆 (x^2 + y^2 = radius^2) 的交点
    
    参数:
    A, B, C: 直线的一般式方程 Ax + By + C = 0 的系数
    radius: 圆的半径,通常取液闪球的半径17.17
    
    返回:
    (x1, y1), (x2, y2): 两个交点的坐标，如果没有交点则返回 (None, None), (None, None)
    """
    if B != 0:
        # 计算直线的斜率和截距
        slope = -A / B
        intercept = -C / B
        
        # 求解二次方程的系数
        A_num = 1 + slope**2
        B_num = 2 * slope * intercept
        C_num = intercept**2 - radius**2
        
        # 求解二次方程
        discriminant = B_num**2 - 4 * A_num * C_num
        if discriminant < 0:
            return (None, None), (None, None)  # 没有交点
        
        x1 = (-B_num + np.sqrt(discriminant)) / (2 * A_num)
        x2 = (-B_num - np.sqrt(discriminant)) / (2 * A_num)
        
        y1 = slope * x1 + intercept
        y2 = slope * x2 + intercept
    else:
        # 垂直线的情况，x = -C / A
        x = -C / A
        if abs(x) > radius:
            return (None, None), (None, None)  # 没有交点
        y1 = np.sqrt(radius**2 - x**2)
        y2 = -y1
        x1, x2 = x, x
    
    return (x1, y1), (x2, y2)


def line_point_distance(A, B, C, x_point, y_point):
    """
    计算给定一般式直线 Ax + By + C = 0 和点 (x_point, y_point) 的距离
    
    参数:
    A, B, C: 直线的一般式方程 Ax + By + C = 0 的系数
    x_point, y_point: 点的坐标
    
    返回:
    距离
    """
    distance = np.abs(A * x_point + B * y_point + C) / np.sqrt(A**2 + B**2)
    return distance


def line_equation_from_point_and_angle(x1, y1, theta):
    """
    给定直线上一点 (x1, y1) 以及它和 x 轴的夹角 θ ,计算直线方程（一般式）
    
    参数:
    x1, y1: 直线上的一点坐标
    theta: 直线与 x 轴的夹角（弧度）
    
    返回:
    (A, B, C): 直线的一般式方程 Ax + By + C = 0 的系数
    """
    # 判断是否为垂直线
    if np.isclose(np.cos(theta), 0):
        # 垂直线的情况，直线方程为 x = x1
        A = 1
        B = 0
        C = -x1
    else:
        # 计算斜率 m
        m = np.tan(theta)
        
        # 计算一般式方程的系数
        A = m
        B = -1
        C = y1 - m * x1
    
    return A, B, C


def line_angle_with_x_axis(A, B):
    """
    计算给定一般式直线 Ax + By + C = 0 与 x 轴的夹角 theta (0 到 pi)
    
    参数:
    A, B: 直线的一般式方程 Ax + By + C = 0 的系数
    
    返回:
    theta: 夹角（弧度制）
    """
    # 计算夹角的正切值
    if B != 0:
        theta = np.arctan(-A / B)
    else:
        theta = np.pi / 2  # 垂直线的情况
    
    return theta if theta >= 0 else theta + np.pi
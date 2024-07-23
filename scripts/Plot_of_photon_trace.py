import matplotlib.pyplot as plt
import numpy as np
from . import Plane_Geometry_Tools
from . import Photon_trace
from Plane_Geometry_Tools import line_circle_intersection
from Plane_Geometry_Tools import line_point_distance
from Plane_Geometry_Tools import line_equation_from_point_and_angle
from Plane_Geometry_Tools import line_angle_with_x_axis
from Photon_trace import Photon_trace_refraction
from Photon_trace import Photon_trace_reflection
from Photon_trace import Process_refr_only
from Photon_trace import Process_refl_refr

#zhushi
'''
作用：画光路图，但是需要手动设置y_PMT与radius_PMT
'''

radius = 17.71     #液闪球半径 radius
x_PMT = 0
y_PMT=19.5
radius_PMT=0.254

def plot_system(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT):
    fig, ax = plt.subplots(figsize=(10, 10))
    circle = plt.Circle((0, 0), radius, color='b', fill=False, label='Liquid Scintillator')
    ax.add_artist(circle)
    PMT = plt.Circle((0, y_PMT), radius_PMT, color='r', fill=False, label='PMT')
    ax.add_artist(PMT)

    x_vertex = r_vertex * np.sin(theta_vertex)
    y_vertex = r_vertex * np.cos(theta_vertex)
    A_vertex, B_vertex, C_vertex = line_equation_from_point_and_angle(x_vertex, y_vertex, beta_vertex)
    ax.plot(x_vertex, y_vertex, 'k*', markersize=10, label='Vertex')

    def plot_ray_segment(A, B, C, x_start, y_start, x_end, y_end, angle, style, label):
        '''
        接受直线参数，以及起点终点坐标，画出直线
        '''
        if B == 0:
            x_vals = np.full(400, -C / A)
            y_vals = np.linspace(y_start-40, y_start + 40, 4000)
        else:
            x_vals = np.linspace(x_start-40, x_start + 40, 4000)
            y_vals = (-A * x_vals - C) / B

        # 确定有效范围
        if angle > 0:
            if x_end != 0 and y_end != 0:
                valid_indices = (y_vals >= y_start) & (y_vals <= y_end)
            else:
                valid_indices = y_vals >= y_start
        else:
            if x_end != 0 and y_end != 0:
                valid_indices = (y_vals <= y_start) & (y_vals >= y_end)
            else:
                valid_indices = y_vals <= y_start

        ax.plot(x_vals[valid_indices], y_vals[valid_indices], style, label=label)


    A_refr, B_refr, C_refr, angle_of_refr = Photon_trace_refraction(A_vertex, B_vertex, C_vertex, beta_vertex, y_vertex) #可能0000
    (x1, y1), (x2, y2) = line_circle_intersection(A_vertex, B_vertex, C_vertex, radius)
    x_refr, y_refr = (x1, y1) if (y1 - y_vertex) * beta_vertex > 1e-7 else (x2, y2)
    

    A_refl, B_refl, C_refl, angle_of_refl, y_refl = Photon_trace_reflection(A_vertex, B_vertex, C_vertex, beta_vertex, y_vertex)
    (x1, y1), (x2, y2) = line_circle_intersection(A_refl, B_refl, C_refl, radius)
    x_refl, y_refl = (x1, y1) if (y1 - y_refr) * angle_of_refl > 1e-7 else (x2, y2)

    A_refr2, B_refr2, C_refr2, angle_of_refr2 = Photon_trace_refraction(A_refl, B_refl, C_refl, angle_of_refl, y_refr)
    
    plot_ray_segment(A_vertex, B_vertex, C_vertex, x_vertex, y_vertex,x_refr, y_refr , beta_vertex, 'g-', 'Incident Ray')
    plot_ray_segment(y_refr, -x_refr, 0, 0, 0, 0, 0, y_refr, 'y-.', 'Radius')
    plot_ray_segment(A_vertex, B_vertex, C_vertex,x_refr, y_refr ,0,0, beta_vertex, 'g--', 'Incident Ray longed')
    if (A_refr, B_refr, C_refr, angle_of_refr) != (0,0,0,0):
        plot_ray_segment(A_refr, B_refr, C_refr, x_refr, y_refr,0,0,angle_of_refr, 'c-', 'First Refracted Ray')
    plot_ray_segment(A_refl, B_refl, C_refl, x_refr, y_refr,x_refl, y_refl, angle_of_refl, 'r-', 'Reflection Ray')
    plot_ray_segment(A_refl, B_refl, C_refl,x_refl, y_refl,0,0, angle_of_refl, 'r--', 'Reflection Ray longed')
    plot_ray_segment(y_refl, -x_refl, 0, 0, 0, 0, 0, y_refl, 'y-.', 'Radius')
    if ( A_refr2, B_refr2, C_refr2, angle_of_refr2) != (0,0,0,0):
        plot_ray_segment(A_refr2, B_refr2, C_refr2, x_refl, y_refl,0,0, angle_of_refr2, 'm-', 'Second Refracted Ray')
    

    plt.xlabel('X Position')
    plt.ylabel('Y Position')
    plt.title('Photon Trace with Refraction and Reflection')
    plt.legend()
    plt.xlim(-20, 20)
    plt.ylim(-20, 25)
    plt.grid(True)
    plt.gca().set_aspect('equal', adjustable='box')
    plt.show()

r_vertex = np.random.uniform(0, radius)
theta_vertex = np.random.uniform(0, np.pi)
beta_vertex = np.random.uniform(-np.pi, np.pi)

r_vertex= 17.5
theta_vertex= np.pi/4
beta_vertex= 0.8+0.2+0.2+0.2+0.2+0.2+0.2

print('r_vertex=',r_vertex)
print('theta_vertex=',theta_vertex)
print('beta_vertex=',beta_vertex)
print('角度theta_vertex=',theta_vertex*180/np.pi)
print('角度beta_vertex=',beta_vertex*180/np.pi)

judge_refr_only = Process_refr_only(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT)
judge_refl_refr = Process_refl_refr(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT)

print("仅折射能否打到PMT:", judge_refr_only)
print("反射-折射能否打到PMT:", judge_refl_refr)
plot_system(r_vertex, theta_vertex, beta_vertex,y_PMT, radius_PMT)     #可以修改后面的值哦

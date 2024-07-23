import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import math

def cartesian_to_spherical(x, y, z):
    """
    将直角坐标 (x, y, z) 转换为球坐标 (r, theta, phi)
    
    参数:
    x, y, z: 直角坐标
    
    返回:
    r, theta, phi: 球坐标
    """
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = np.arccos(z / r)
    phi = np.arctan2(y, x)
    phi = np.where(phi < 0, phi + 2 * np.pi, phi)  # 调整phi的范围为 (0, 2*pi)
    return r, theta, phi

def spherical_to_cartesian(r, theta, phi):
    """
    将球坐标 (r, theta, phi) 转换为直角坐标 (x, y, z)
    
    参数:
    r, theta, phi: 球坐标
    
    返回:
    x, y, z: 直角坐标
    """
    x = r * np.sin(theta) * np.cos(phi)
    y = r * np.sin(theta) * np.sin(phi)
    z = r * np.cos(theta)
    return x, y, z

def generate_vertices(n_vertices, radius):
    """
    使用球坐标生成均匀分布的顶点，接受两个参数:
    n_vertices: 需要生成的顶点数量，通常取4000
    radius: 生成范围的半径，这里是液闪球的半径，通常取17.71
    输出三个数组，包含生成的点的坐标
    """
    phi = np.random.uniform(0, 2 * np.pi, n_vertices)
    costheta = np.random.uniform(-1, 1, n_vertices)
    u = np.random.uniform(0, 1, n_vertices)  # u=(r/radius)^3
    
    theta = np.arccos(costheta)
    r = radius * np.cbrt(u)  # 立方根
    
    x, y, z = spherical_to_cartesian(r, theta, phi)
    
    return x, y, z

def generate_photon():
	def expectation(t):
		'''
		README中的lambda(t)，非齐次泊松过程的期望
		输入：时间t
		输出：期望值
		'''
		return (math.exp(-t/TAU_d)*(1-math.exp(-t/TAU_r))* NORM_FACTOR)
		
	def linear_intp(t, expect_list, PRECISION):
		floor = np.floor(t*PRECISION).astype(np.int64)
		return (((t*PRECISION) - floor) * expect_list[floor] + (-(t*PRECISION) + floor + 1) * expect_list[floor+1])

	step = 1/PRECISION
	except_list = np.zeros(int(T_MAX/step) + 1)
	except_list = expectation(np.arange(0, T_MAX+step, step))
	max_expect = max(expect_list)
		
	rng = np.random.default_rng()

	photon_counts = np.round( rng.poisson(max_expect*T_MAX, number_of_events)).astype(int)
	event_ids = np.zeros(np.sum(photon_counts))
	photon_ids = np.zeros(np.sum(photon_counts))
	gen_times = np.zeros(np.sum(photon_counts))
	i = 0
      
	for event_id, photon_count in enumerate(photon_counts):
		gen_times = np.sort(rng.random(photon_count) * T_MAX)
		gen_times = gen_times[rng.random() < linear_intp(gen_times, expect_list, PRECISION)/max_expect]
		fix_photon_count = gen_times.shape[0]
		event_ids[i:i+fix_photon_count] = event_id
		photon_ids[i:i+fix_photon_count] = np.arange(fix_photon_count)
		gen_times[i:i+fix_photon_count] = gen_times
		i += fix_photon_count
		

	# def visualize_vertices(x, y, z, radius):
	#     """
	#     可视化生成的点，包含球的外表面————这个函数没啥用，主要是我做着好玩
	#     """
	#     fig = plt.figure()
	#     ax = fig.add_subplot(111, projection='3d')

	#     # 绘制散点
	#     ax.scatter(x, y, z, s=1, label='Vertices', alpha=0.6)

	#     # 绘制球的外表面
	#     u = np.linspace(0, 2 * np.pi, 100)
	#     v = np.linspace(0, np.pi, 100)
	#     sphere_x = radius * np.outer(np.cos(u), np.sin(v))
	#     sphere_y = radius * np.outer(np.sin(u), np.sin(v))
	#     sphere_z = radius * np.outer(np.ones(np.size(u)), np.cos(v))

	#     ax.plot_surface(sphere_x, sphere_y, sphere_z, color='c', alpha=0.3)

	#     # 设置坐标轴比例相同
	#     ax.set_box_aspect([1, 1, 1])

	#     # 设置坐标轴标签和标题
	#     ax.set_xlabel('X')
	#     ax.set_ylabel('Y')
	#     ax.set_zlabel('Z')
	#     ax.set_title('Generated Vertices with Outer Sphere Surface')

	#     plt.show()

	# 示例用法
	#n_vertices = 1000
	#radius = 15
	#x, y, z = generate_vertices(n_vertices, radius)

	# 可视化生成的点，包含球的外表面
	#visualize_vertices(x, y, z, radius)

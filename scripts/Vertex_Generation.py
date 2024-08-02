"""
本模块包括转换坐标系，生成顶点，生成光子时间的函数。

函数:
- cartesian_to_spherical: 将直角坐标转换为球坐标。
- spherical_to_cartesian: 将球坐标转换为直角坐标。
"""
import numpy as np
from . import utils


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
    使用球坐标生成均匀分布的顶点

	输入：
    n_vertices: 需要生成的顶点数量
    radius: 生成范围的半径，这里是液闪球的半径

    输出：
	生成的点的坐标（数组）
    """
    phi = np.random.uniform(0, 2 * np.pi, n_vertices)
    costheta = np.random.uniform(-1, 1, n_vertices)
    u = np.random.uniform(0, 1, n_vertices)  # u=(r/radius)^3
    theta = np.arccos(costheta)
    r = radius * np.cbrt(u)  # 立方根
    x, y, z = spherical_to_cartesian(r, theta, phi)
    return x, y, z

def ParticleTruth_generate(n_vertices, radius):
	"""
	生成顶点表格

	输入：
	n_vertices: 顶点数量
	radius: 生成范围的半径，这里是液闪球的半径

	输出：
	Particle_Truth: 顶点表格
	格式如下：
	EventID: 事件编号        '<i4'
	x:       顶点坐标x/mm    '<f8'
	y:       顶点坐标y/mm    '<f8'
	z:       顶点坐标z/mm    '<f8'
	p:       顶点动量/MeV    '<f8'
	"""
	print("正在生成顶点表格")
	x, y, z = generate_vertices(n_vertices, radius)
	Particle_Truth = np.zeros(n_vertices, dtype=[('EventID', '<i4'), ('x', '<f8'),\
											   ('y', '<f8'), ('z', '<f8'), ('p', '<f8')])
	Particle_Truth['EventID'] = np.arange(n_vertices)
	Particle_Truth['x'] = x
	Particle_Truth['y'] = y
	Particle_Truth['z'] = z
	Particle_Truth['p'] = np.ones(n_vertices)
	return Particle_Truth

def photon_generate(n_vertices):
	'''
	生成每个顶点的光子表格

	输入：
	n_vertices: 顶点数量

	输出：
	Photon_Truth: 光子表格
	格式如下：
	EventID:  事件编号                       '<i4'
	PhotonID: 光子编号（每个事件单独编号）   '<i4'
	GenTime:  从顶点产生到光子产生的时间/ns  '<f8'
	'''
	def expectation(t):
		'''
		README中的lambda(t)，非齐次泊松过程的期望

		输入：
		时间t

		输出：
		期望值lambda(t)
		'''
		return (np.exp(-t/TAU_d)*(1-np.exp(-t/TAU_r))* NORM_FACTOR)

	def linear_intp(t, expect_list, PRECISION):
		'''
		将输入的浮点数时间t转换为整数时间，然后进行线性插值
		弥补离散化计算带来的误差

		输入：
		t: 时间
		expect_list: 期望值
		PRECISION: 时间差分精度

		输出：
		线性插值结果
		'''
		floor = np.floor(t*PRECISION).astype(np.int64)
		return ((t*PRECISION) - floor) * expect_list[floor]\
		   + (-(t*PRECISION) + floor + 1) * expect_list[floor+1]

	print("正在生成光子表格")
	PRECISION = utils.PRECISION
	T_MAX = utils.T_MAX
	TAU_d = utils.TAU_d
	TAU_r = utils.TAU_r
	NORM_FACTOR = utils.NORM_FACTOR

	step = 1/PRECISION
	expect_list = np.zeros(int(T_MAX/step) + 1)
	expect_list = expectation(np.arange(0, T_MAX+step, step))
	max_expect = max(expect_list)

	rng = np.random.default_rng()

	photon_counts = np.round( rng.poisson(max_expect*T_MAX, n_vertices)).astype(int)
	event_ids = np.zeros(np.sum(photon_counts))
	photon_ids = np.zeros(np.sum(photon_counts))
	gen_times = np.zeros(np.sum(photon_counts))
	i = 0

	for event_id, photon_count in enumerate(photon_counts):
		gen_time = np.sort(rng.random(photon_count) * T_MAX)
		gen_time = gen_time[rng.random() < linear_intp(gen_time, expect_list, PRECISION)/max_expect]
		fix_photon_count = gen_time.shape[0]
		event_ids[i:i+fix_photon_count] = event_id
		photon_ids[i:i+fix_photon_count] = np.arange(fix_photon_count)
		gen_times[i:i+fix_photon_count] = gen_time
		i += fix_photon_count
	print("all number of photons:", i)
	photon_truth_dtype = [('EventID', '<i4'), ('PhotonID', '<i4'), ('GenTime', '<f8')]
	Photon_Truth = np.zeros(i, dtype=photon_truth_dtype)
	Photon_Truth['EventID'] = event_ids[:i]
	Photon_Truth['PhotonID'] = photon_ids[:i]
	Photon_Truth['GenTime'] = gen_times[:i]

	return Photon_Truth

"""
本模块提供了用于光子分布图生成的工具函数，包括矩阵模糊化处理和光子方向生成。

函数:
- blur_matrix: 对输入的矩阵进行模糊化处理
- generate_photon_direction: 生成均匀的随机光子方向
- calculate_photon_expectation: 计算光子期望
- calculate_photon_time: 计算光子打中探测器的时间
- generate_probe_function: 生成探测函数
- plot_probe_function: 绘制探测函数
"""
import numpy as np
from . import Photon_trace as PT
from . import Vertex_Generation as VG
from tqdm import tqdm
import rpy2 as robjects
from rpy2.robjects import pandas2ri
import pandas as pd
import matplotlib.pyplot as plt


def blur_matrix(matrix):
    """
    对输入的矩阵进行模糊化处理，每个元素变成其周围3*3的方格的平均值，包括边界处理。
    """
    rows, cols = matrix.shape
    # pad_width=1 表示在每个维度的两端各填充1个元素
    padded_matrix = np.pad(matrix, pad_width=1, mode='reflect')
    blurred_matrix = np.copy(matrix)

    for i in range(rows):
        for j in range(cols):
            # 计算3*3方格的平均值
            blurred_matrix[i, j] = np.mean(padded_matrix[i:i+3, j:j+3])

    return blurred_matrix

def generate_photon_direction(photon_number):
    """
    生成均匀的随机的光子方向
    
    输入：
    photon_number: 需要生成的光子数量

    输出：
    theta, phi: 生成的光子方向
    """
    np.random.seed(0)
    theta = np.random.uniform(0, np.pi, photon_number)
    phi = np.random.uniform(0, 2*np.pi, photon_number)
    return theta, phi

def calculate_photon_expectation(r, theta):
    # 随机生成10000个可能的出射方向
    r *= 17.71
    costheta = np.random.uniform(-1, 1, 10000)
    theta_photon = np.arccos(costheta)
    phi_photon = np.random.uniform(0,2*np.pi,10000)
    jud1,_ = PT.simplized_run_optical_process(r,theta,theta_photon,phi_photon)
    return np.sum(jud1)

def calculate_photon_time(Particle_Truth, Photon_Truth):
    '''
    计算每个顶点对应的光子是否打中探测器，以及打中的时间

    输入：
    Particle_Truth: 顶点的真实信息
    Photon_Truth: 顶点对应的光子的真实信息

    输出：
    PETruth: 打中探测器的光子的信息
    '''
    print("正在计算光子打中探测器的时间")
    vertex_r, vertex_theta, _ = VG.cartesian_to_spherical\
    (Particle_Truth['x'], Particle_Truth['y'], Particle_Truth['z'])
    PET_truth_dtype = [('EventID', '<i4'), ('ChannalID', '<i4'), ('PETime', '<f8')]
    PETruth = np.empty(Photon_Truth.shape[0], dtype=PET_truth_dtype)
    PETruth['EventID'] = Photon_Truth['EventID']
    PETruth['ChannalID'] = np.ones\
    (Photon_Truth['PhotonID'].shape[0]) #基础情况只考虑正上方PMT

    pandas2ri.activate()
    Photon_Truth_df = pd.DataFrame(Photon_Truth)
    r_Photon_Truth = pandas2ri.py2rpy(Photon_Truth_df)
    robjects.r("library(dplyr)")
    r_code = """
    function(df) {
        df %>%
            group_by(EventID) %>%
            summarise(PhotonCount = n_distinct(PhotonID))
    }
    """
    r_func = robjects.r(r_code)
    r_result = r_func(r_Photon_Truth)
    result_df = pandas2ri.rpy2py(r_result)
    Photon_Count = result_df.set_index('EventID')['PhotonCount'].to_dict()

    distance_dtype = [('EventID', '<i4'), ('PhotonID', '<i4'), ('Distance', '<f8')]
    distance_pre_refr = np.empty(Photon_Truth['PhotonID'].shape[0], dtype=distance_dtype)
    distance_refr = np.empty(Photon_Truth['PhotonID'].shape[0], dtype=distance_dtype)
    distance_pre_refr['EventID'] = Photon_Truth['EventID']
    distance_refr['EventID'] = Photon_Truth['EventID']
    distance_pre_refr['PhotonID'] = Photon_Truth['PhotonID']
    distance_refr['PhotonID'] = Photon_Truth['PhotonID']
    num_photon = 0

    for i in tqdm(range(vertex_r.shape[0])):
        vertex_photon_num = Photon_Count[i]
        theta_photon, phi_photon = generate_photon_direction(vertex_photon_num)
        distance_pre_refr['Distance'][num_photon:num_photon+vertex_photon_num],\
          distance_refr['Distance'][num_photon:num_photon+vertex_photon_num]\
            = PT.hit_and_distance\
            (vertex_r[i], vertex_theta[i], theta_photon, phi_photon)
        num_photon += vertex_photon_num

    r_distance_pre_refr = pandas2ri.py2rpy(pd.DataFrame(distance_pre_refr))
    r_distance_refr = pandas2ri.py2rpy(pd.DataFrame(distance_refr))
    r_Photon_Truth = pandas2ri.py2rpy(pd.DataFrame(Photon_Truth))
    r_code_1 = """
    c <- 299792458.0
    n_LS <- 1.48
    n_water <- 1.33
    function(df, r_distance_pre_refr, r_distance_refr) {
        df %>%
            inner_join(r_distance_pre_refr, by = c("EventID", "PhotonID")) %>%
            inner_join(r_distance_refr, by = c("EventID", "PhotonID")) %>%
            group_by(PhotonID) %>%
            mutate(PETime = ifelse(is.na(GenTime), NA, GenTime + Distance.x / c / n_LS + Distance.y / c / n_water)) %>%
            select(EventID, PhotonID, PETime)
    }
    """
    r_func_1 = robjects.r(r_code_1)
    r_result_1 = r_func_1(r_Photon_Truth, r_distance_pre_refr, r_distance_refr)
    PETruth['PETime'] = ((pandas2ri.rpy2py(r_result_1))['PETime']).to_numpy()
        # if not np.any(distance_pre_refr):
        #     PETruth['PETime'][i] = None
        # else:
        #     PETruth['PETime'][i] = Photon_Truth['GenTime'] + distance_pre_refr / utils.c_0 / utils.n_glass + distance_refr / utils.c_0 / utils.n_water
        # r_code_1 = """
        # function(df) {
        #     df %>%
        #         group_by(EventID) %>%
        #         mutate(PETime = ifelse(is.na(GenTime), NA, GenTime + runif(n())))
        # }
        # """
        # r_func_1 = robjects.r(r_code_1)
        # r_result_1 = r_func_1(r_Photon_Truth)
        # result_df_1 = pandas2ri.rpy2py(r_result_1)
        # PETruth['PETime'][i] = result_df_1['PETime']

    return PETruth


def generate_probe_function():
    r_values = np.linspace(0, 1,70)  # 这样生成点其实不太对，应该取下面的方式
    r_values = np.sqrt(r_values)   #使得取点均匀
    theta_values = np.linspace(0, 2*np.pi, 70)
    R = np.zeros((len(r_values), len(theta_values)))

    for i, r in enumerate(r_values):
        for j, theta in enumerate(theta_values):
            # 将 theta 映射到 [0, pi]，因为半圆对称
            # 可能的修改：看看能不能只画一半，然后粘到另外一半
            R[i, j] = calculate_photon_expectation(r, np.abs(np.pi - np.abs(theta % (2 * np.pi) - np.pi)))

    return r_values, theta_values, R

def plot_probe_function(r_values, theta_values, R):
    r, theta = np.meshgrid(r_values, theta_values)
    X = r * np.sin(theta)
    Y = r * np.cos(theta)
    
    R = np.log10(R+1)    #转成对数
    fig, ax = plt.subplots(figsize=(10, 10))
    pic_levels = np.linspace(0, R.max(), 200)
    picture = ax.contourf(X, Y, blur_matrix(R.T), levels=pic_levels, cmap='jet')
    
    # 添加颜色条
    cbar = plt.colorbar(picture)
    cbar.set_label('Photon Expectation')
    
    
    plt.xlabel('X (r * cos(theta))')
    plt.ylabel('Y (r * sin(theta))')
    plt.title('Probe Function R(r, theta)')
    plt.gca().set_aspect('equal', adjustable='box')
    plt.tight_layout()
    plt.show()

# 生成并绘制Probe函数
# begin = time.time()
# r_values, theta_values, R = generate_probe_function()
# plot_probe_function(r_values, theta_values, R)
# end = time.time()
# print(end-begin)
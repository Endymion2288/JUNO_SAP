import numpy as np
from Vertex_Generation import spherical_to_cartesian

def restrict(theta):
    '''
    限制范围
    ---> 自动兼容数组
    '''
    # 这一步排除Nan
    finite_theta = np.isfinite(theta)
    theta[finite_theta] = np.mod(theta[finite_theta] + np.pi, 2 * np.pi) - np.pi
    
    return theta

def angle_between_vectors(v1, v2):
    '''
    计算向量的夹角
    兼容数组
    '''
    # 计算点积
    dot_product = np.sum(v1 * v2, axis=-1)
    
    # 计算向量的模
    norm_v1 = np.linalg.norm(v1, axis=-1)
    norm_v2 = np.linalg.norm(v2, axis=-1)
    
    # 计算余弦值
    cos_theta = dot_product / (norm_v1 * norm_v2)
    
    # 确保余弦值在[-1, 1]范围内，以防止数值误差
    cos_theta = np.clip(cos_theta, -1, 1)
    
    # 计算夹角
    angle = np.arccos(cos_theta)
    
    return angle

def normal_vector(vector1, vector2):
    '''
    计算两个向量所在平面的法向量
    考虑到有一个向量始终在yz平面内，添加一个默认法向量
    '''
    vector1 = np.float64(vector1)
    vector2 = np.float64(vector2)
    # 计算法向量
    normal = np.cross(vector1, vector2)
 
    
    # 检查两个矢量是否共线
    norm = np.linalg.norm(normal, axis=-1)

    is_collinear = norm == 0
    
    # 为共线的情况设置默认法向量
    normal[is_collinear] = np.array([1, 0, 0])
    
    # 单位化法向量
    normal[~is_collinear] = normal[~is_collinear] / norm[~is_collinear][:, np.newaxis]
    
    return normal

def parameter_calculation(radius_vertex, theta_vertex, theta_photon, phi_photon):
    '''
    计算考虑的平面上所需要各个参数

    参数：
    radius_vertex(数字), theta_vertex(数字)：顶点的坐标
    theta_photon, phi_photon：光子出射方向 ---->都是数组

    输出：
    radius_PMT, y_PMT： 考虑的平面上PMT的有关参量   ---->数组
    theta_vertex_updated：顶点的角度有更新(radius_vertex不变) --->数组
    beta_photon_updated：光线出射参量 ----> 数组
    ###### 如果打不到，每个返回值为nan
    '''
    #radius_vertex = np.array(radius_vertex)
    theta_vertex = np.full(theta_photon.shape,theta_vertex)
    #theta_photon = np.array(theta_photon)
    #phi_photon = np.array(phi_photon)

    # 计算法向量
    x_vertex, y_vertex, z_vertex = spherical_to_cartesian(radius_vertex, theta_vertex, np.pi/2)
    x_photon, y_photon, z_photon = spherical_to_cartesian(1, theta_photon, phi_photon)
    vector_vertex = np.array([x_vertex, y_vertex, z_vertex]).T
    vector_photon = np.array([x_photon, y_photon, z_photon]).T

    normal = np.apply_along_axis(lambda v: normal_vector(v[:3], v[3:]), 1, np.hstack((vector_vertex, vector_photon)))

    # 计算点面距离
    PMT_position = np.array([0, 0, 19.5])
    distances = np.dot(normal, PMT_position)
    sign_of_distances = np.sign(distances)
    distances *= sign_of_distances

    # 初始化返回值数组
    radius_PMT = np.full(distances.shape, np.nan)
    y_PMT = np.full(distances.shape, np.nan)
    theta_vertex_updated = np.full(distances.shape, np.nan)
    beta_photon_updated = np.full(distances.shape, np.nan)

    # 处理满足条件的情况
    valid_mask = distances <= 0.254 # PMT半径
    if np.any(valid_mask):
        valid_distances = distances[valid_mask]
        valid_normals = normal[valid_mask]
        valid_sign_of_distances = sign_of_distances[valid_mask]

        radius_PMT[valid_mask] = np.sqrt(0.254**2 - valid_distances**2)
        y_PMT[valid_mask] = np.sqrt(19.5**2 - valid_distances**2)

        PMT_position_cut = PMT_position - valid_sign_of_distances[:, np.newaxis] * valid_distances[:, np.newaxis] * valid_normals
        theta_vertex_updated[valid_mask] = np.apply_along_axis(lambda v: angle_between_vectors(v[:3], v[3:]), 1, np.hstack((vector_vertex[valid_mask], PMT_position_cut)))
        theta_photon_updated = np.apply_along_axis(lambda v: angle_between_vectors(v[:3], v[3:]), 1, np.hstack((vector_photon[valid_mask], PMT_position_cut)))
        
        vec_a = np.cross(vector_vertex[valid_mask], PMT_position_cut)
        vec_b = np.cross(vector_photon[valid_mask], PMT_position_cut)
        judge = np.einsum('ij,ij->i', vec_a, vec_b)
        
        beta_photon_updated[valid_mask] = np.where(judge > 0, restrict(np.pi / 2 - theta_photon_updated), restrict(np.pi / 2 + theta_photon_updated))

    return radius_PMT, y_PMT, theta_vertex_updated, beta_photon_updated

    



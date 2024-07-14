import numpy as np
from Vertex_Generation import spherical_to_cartesian

def restrict(theta):
    '''
    限制范围
    '''
    theta = np.mod(theta + np.pi, 2 * np.pi) - np.pi
    return theta

def angle_between_vectors(v1, v2):
    '''
    计算向量的夹角
    '''
    # 计算点积
    dot_product = np.dot(v1, v2)
    
    # 计算向量的模
    norm_v1 = np.linalg.norm(v1)
    norm_v2 = np.linalg.norm(v2)
    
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
    # 计算法向量
    normal = np.cross(vector1, vector2)
    
    # 检查两个矢量是否共线
    if np.linalg.norm(normal) == 0:
        normal = np.array([1, 0, 0])  # 默认法向量
    else:
        normal = normal / np.linalg.norm(normal)  # 单位法向量
    
    return normal

def parameter_calculation(radius_vertex, theta_vertex, theta_photon, phi_photon):
    '''
    计算考虑的平面上所需要各个参数

    参数：
    radius_vertex, theta_vertex：顶点的坐标
    theta_photon, phi_photon：光子出射方向

    输出：
    radius_PMT, y_PMT： 考虑的平面上PMT的有关参量
    theta_vertex_updated：顶点的角度有更新(radius_vertex不变)
    beta_photon_updated：光线出射参量

    '''
    # 计算法向量
    x_vertex, y_vertex, z_vertex = spherical_to_cartesian(radius_vertex, theta_vertex, np.pi/2)
    x_photon, y_photon, z_photon = spherical_to_cartesian(1, theta_photon, phi_photon)
    vector_vertex = np.array([x_vertex, y_vertex, z_vertex])
    vector_photon = np.array([x_photon, y_photon, z_photon])
    print('vector_photon =',vector_photon )
    normal = normal_vector(vector_vertex, vector_photon)

    # 计算点面距离
    PMT_position = np.array([0, 0, 19.5])
    distance = np.dot(PMT_position, normal)
    sign_of_distance = np.sign(distance)
    distance *= sign_of_distance
    if distance > 0.254:
        return 'No_Answer'
    
    # 各个参数的计算
    radius_PMT = np.sqrt(0.254**2 - distance**2)
    y_PMT = np.sqrt(19.5**2 - distance**2)
    
    # 计算 PMT 在法向量方向的投影
    PMT_position_cut = PMT_position - sign_of_distance * distance * normal

    theta_vertex_updated = angle_between_vectors(PMT_position_cut, vector_vertex)
    theta_photon_updated = angle_between_vectors(PMT_position_cut, vector_photon)
    if phi_photon < np.pi:
        beta_photon_updated = restrict(np.pi / 2 - theta_photon_updated)
    else:
        beta_photon_updated = restrict(np.pi / 2 + theta_photon_updated)

    return radius_PMT, y_PMT, theta_vertex_updated, beta_photon_updated

## 示例调用
#radius_vertex = 10.943589154326382
#theta_vertex = 0.4505928299281643
#theta_photon = np.pi / 2 - 2.8556435720996562*0.994 + np.pi
#print(theta_vertex)
#print(theta_photon)
##phi_photon = np.pi
#result = parameter_calculation(radius_vertex, theta_vertex, theta_photon, phi_photon)
#print(result)


    



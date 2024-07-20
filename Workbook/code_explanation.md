# 代码思路

## Vertex_Generation.py

1. 坐标转化：`cartesian_to_spherical(x, y, z)`，`spherical_to_cartesian(r, theta, phi)`

2. 生成顶点：`generate_vertices(n_vertices, radius)`

    生成时使用`np.random.uniform`，顶点按体积均匀分布（`u = np.random.uniform(0, 1, n_vertices)  # u=(r/radius)^3`）

## Plane_Geometry_Tools.py

1. 直线与圆的交点计算（二维直角坐标，圆在原点）：`line_circle_intersection(A, B, C, radius)`

2. 点线距离（二维直角坐标，和x坐标无关？这是PMT在正上方带来的条件）：`line_point_distance(A, B, C, y_point)`

3. 已知直线上一点和与x轴夹角，求直线方程：`line_equation_from_point_and_angle(x1, y1, theta)`

4. 计算直线与x轴夹角（0到$\pi$）：`line_angle_with_x_axis(A, B)`

## Confirm_Plane.py

1. 控制辐角范围和排除无限大角：`restrict(theta)`

2. 计算两个向量的夹角（兼容数组）：`angle_between_vectors(v1, v2)`

3. 计算两个向量所确定平面的法向量（有对共线向量的判断`is_collinear`）：`normal_vector(vector1, vector2)`

4. 计算考虑的PMT和某个顶点发出的所有光线的位置关系，输出相对于光线平面的顶点夹角和可以打到PMT的光子（中间变量有PMT位置在光线平面的投影）：`parameter_calculation(radius_vertex, theta_vertex, theta_photon, phi_photon)`

# Photon_trace.py

默认x_PMT=0

1. 限制角度范围为\[$-\pi\sim\pi$\]和\[$-\frac{\pi}{2}\sim\frac{3\pi}{2}$\]：`restrict(theta)` `restrict1_2(theta)`

2. 计算折射角（theta兼容数组）：`calculate_refraction_angle(n1, theta1, n2)`

3. 输出折射光线几何参数（直角坐标，可数组，全反射折射角为`nan`）：`Photon_trace_refraction(A, B, C, up_down, y_init)`

4. 输出入射光线几何参数：`Photon_trace_reflection (A, B, C, up_down, y_init)`

5. 仅有折射时判定光线能否打到（输出光子数的布尔索引数组）：`Process_refr_only(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT)`

6. 反射一次再出射：`Process_refl_refr(r_vertex, theta_vertex, beta_vertex, y_PMT, radius_PMT)`

7. 判定能否打到PMT：`run_optical_process(radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init)`（输出能否和距离）`simplized_run_optical_process(radius_vertex_init, theta_vertex_init, theta_photon_init, phi_photon_init)`（只输出能否打到）

## PE_distribution_map.py

1. 模糊化格点：`blur_matrix(matrix)`

2. 生成均匀的出射方向并输出该顶点多少个光子能打中：`calculate_photon_expectation(r, theta)`

3. 随机生成顶点，计算每个点打中的光子数：`generate_probe_function()`

4. 画图（对数坐标，用`contourf`）：`plot_probe_function(r_values, theta_values, R)`

## Plot_of_photon_trace.py

用于肉眼判断程序是否出错，可删
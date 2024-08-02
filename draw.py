import h5py as h5
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import pandas as pd
from scripts import utils
import math
import matplotlib.colors as colors


# 该类在测试时会用到，请不要私自修改函数签名，后果自负
class Drawer:
    def __init__(self, data, geo):
        self.simtruth = data["ParticleTruth"]
        self.petruth = data["PETruth"]
        self.geo = geo["Geometry"]

    def draw_vertices_density(self, fig, ax):
        print("生成顶点密度的直方图中")
        x_array = self.simtruth["x"]
        y_array = self.simtruth["y"]
        z_array = self.simtruth["z"]
        r_array = np.sort(np.sqrt(x_array**2 + y_array**2 + z_array**2))
        max_value = np.max(r_array)
        rounded_max_value = np.ceil(max_value)
        BIN = 100
        r_bins = np.linspace(0, rounded_max_value, BIN+1)
        num_vertices = np.zeros(BIN)
        rho = np.zeros(BIN)
        i = 0
        j = 0
        while i < r_array.shape[0]:
            if r_array[i] <= r_bins[j]:
                num_vertices[j] += 1
                i += 1
            else:
                j += 1
        for i in range(BIN):
            rho[i] = num_vertices[i]/(4/3*(r_bins[i+1]**3 - r_bins[i]**3))
        ax.bar(r_bins[1:], rho, width=1, color='b')
        # ax.hist(r_array, bins=100, range=(0, rounded_max_value), histtype='stepfilled', color='b')
        plt.xlabel('Radius(mm)')
        plt.ylabel('Number density of Vertices')
        plt.title('Vertices Density by Radius')
        print("顶点密度直方图生成完毕")

    def draw_pe_hit_time(self, fig, ax):
        print("生成PE hit time的直方图中")
        petime_array = self.petruth["PETime"]
        max_value = np.max(petime_array)
        rounded_max_value = np.ceil(max_value)
        ax.hist(petime_array, bins=100, range=(0, rounded_max_value), histtype='stepfilled', color='b')
        plt.xlabel('Time(ns)')
        plt.ylabel('Number of PE')
        plt.title('PE Hit Time Distribution')
        print("PE hit time直方图生成完毕")

    def draw_probe(self, fig, ax):
        from scripts import Vertex_Generation as VG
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
        print("绘制Probe函数中")
        # 生成并绘制Probe函数

        #从photon_truth中读取数据
        pandas2ri.activate()
        robjects.r("library(dplyr)")
        PETruth_df = pd.DataFrame((np.array(self.petruth)).reshape(-1))
        simtruth_df = pd.DataFrame((np.array(self.simtruth)).reshape(-1))
        r_PETruth = pandas2ri.py2rpy(PETruth_df) #这一步内存爆炸了
        r_Particle_Truth = pandas2ri.py2rpy(simtruth_df)
        r_code_1 = """
        library(dplyr)
        function(r_Particle_Truth, r_PETruth){
            r_PETruth %>% 
                group_by(EventID) %>%
                summarize(PhotonCount=n()) %>%
                select(EventID, PhotonCount) %>%
                inner_join(r_Particle_Truth, by = c("EventID")) %>%
                select(EventID, PhotonCount, x, y, z)
        }
        """
        r_func_1 = robjects.r(r_code_1)
        r_result_1 = r_func_1(r_Particle_Truth, r_PETruth)
        df = pandas2ri.rpy2py(r_result_1)

        print("数据处理完毕")
        
        x = np.array(df["x"])
        y = np.array(df["y"])
        z = np.array(df["z"])
        R = df["PhotonCount"]
        r_values, theta_values, _ = VG.cartesian_to_spherical(x, y, z)
        r, theta = np.meshgrid(r_values, theta_values)
        num = np.empty((len(r_values), len(theta_values)))
        R = np.log10(R+1)
        # R_2d = np.tile(R, (r.shape[0], 1))

        for i in range(len(r_values)):
            num[i, i] = R[i]

        # # r_bins = np.linspace(r.min(), r.max(), 10000)
        # # theta_bins = np.linspace(theta.min(), theta.max(), 10000)
        # # H, r_edges, theta_edges = np.histogram2d(r_values, theta_values, bins=[r_bins, theta_bins], weights=R)
        # # r_centers = (r_edges[:-1] + r_edges[1:]) / 2
        # # theta_centers = (theta_edges[:-1] + theta_edges[1:]) / 2
        # # R_mesh, Theta_mesh = np.meshgrid(r_centers, theta_centers)


        pic_levels = np.linspace(0, num.max(), 200)
        # picture = ax.pcolormesh(Theta_mesh, R_mesh, H.T, cmap='jet')
        picture = ax.contourf(theta_values, r_values, blur_matrix(num.T), levels=pic_levels, cmap='jet')
        # PRECISION = 500
        # ro = np.linspace(0.2, 17.7, PRECISION)
        # theta = np.linspace(0, 2*np.pi, PRECISION, endpoint=False)
        # thetas, ros = np.meshgrid(theta, ro)

        # r = r.flatten()
        # theta = theta.flatten()
        # picture = ax.contourf(theta,r,num.T,shading='auto',norm=colors.LogNorm(),cmap=plt.get_cmap('jet'))

        cbar = plt.colorbar(picture)
        cbar.set_label('Photon Expectation')
        # 角度标签
        angles = np.linspace(0, 2 * np.pi, 8, endpoint=False)
        angle_labels = ['0°', '45°', '90°', '135°', '180°', '225°', '270°', '315°']
        ax.set_xticks(angles)
        ax.set_xticklabels(angle_labels)
        # 设置半径刻度
        radii = np.linspace(0, math.ceil(utils.Ri), 5)
        radius_labels = [f'{r:.2f}' for r in radii / radii[-1]]
        ax.set_yticks(radii)
        ax.set_yticklabels(radius_labels)
        print("Probe函数绘制完毕")


if __name__ == "__main__":
    import argparse

    # 处理命令行
    parser = argparse.ArgumentParser()
    parser.add_argument("ipt", type=str, help="Input simulation data")
    parser.add_argument("-g", "--geo", dest="geo", type=str, help="Geometry file")
    parser.add_argument("-o", "--output", dest="opt", type=str, help="Output file")
    args = parser.parse_args()

    # 读入模拟数据
    data = h5.File(args.ipt, "r")
    geo = h5.File(args.geo, "r")
    drawer = Drawer(data, geo)

    # 画出分页的 PDF
    with PdfPages(args.opt) as pp:
        fig = plt.figure()
        ax = fig.add_subplot(1, 1, 1)
        drawer.draw_vertices_density(fig, ax)
        pp.savefig(figure=fig)

        fig = plt.figure()
        ax = fig.add_subplot(1, 1, 1)
        drawer.draw_pe_hit_time(fig, ax)
        pp.savefig(figure=fig)

        # Probe 函数图像使用极坐标绘制，注意 x 轴是 theta，y 轴是 r
        fig = plt.figure()
        ax = fig.add_subplot(1, 1, 1, projection="polar", theta_offset=np.pi / 2)
        drawer.draw_probe(fig, ax)
        pp.savefig(figure=fig)

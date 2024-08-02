import h5py as h5
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import pandas as pd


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
        print("petime_array:", petime_array[0][0])
        ax.hist(petime_array[0][0], bins=100, range=(0, rounded_max_value), histtype='stepfilled', color='b')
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
        print("type of self.petruth:", type(self.petruth))
        print("type of self.simtruth:", type(self.simtruth))
        r_PETruth = pandas2ri.py2rpy(pd.DataFrame((np.array(self.petruth)).reshape(-1)))
        r_Particle_Truth = pandas2ri.py2rpy(pd.DataFrame((np.array(self.simtruth)).reshape(-1)))
        r_code_1 = """
        function(r_Particle_Truth, r_PETruth){ {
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
        df = pandas2ri.ri2py(r_result_1)

        print("数据处理完毕")
        
        x = df["x"]
        y = df["y"]
        z = df["z"]
        R = df["PhotonCount"]
        r_values, theta_values, _ = VG.spherical_to_cartesian(x, y, z)
        r, theta = np.meshgrid(r_values, theta_values)
        R = np.log10(R+1)

        pic_levels = np.linspace(0, R.max(), 200)
        picture = ax.contourf(theta, r, blur_matrix(R), levels=pic_levels, cmap='jet')
        cbar = plt.colorbar(picture)
        cbar.set_label('Photon Expectation')
        # 角度标签
        angles = np.linspace(0, 2 * np.pi, 8, endpoint=False)
        angle_labels = ['0°', '45°', '90°', '135°', '180°', '225°', '270°', '315°']
        ax.set_xticks(angles)
        ax.set_xticklabels(angle_labels)
        # 设置半径刻度
        radii = np.linspace(0, 1, 5)
        radius_labels = ['0', '0.25', '0.5', '0.75', '1']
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

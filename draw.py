import h5py as h5
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


# 该类在测试时会用到，请不要私自修改函数签名，后果自负
class Drawer:
    def __init__(self, data, geo):
        self.simtruth = data["ParticleTruth"]
        self.petruth = data["PETruth"]
        self.geo = geo["Geometry"]

    def draw_vertices_density(self, fig, ax):
        print("TODO: Draw vertices density by radius")

    def draw_pe_hit_time(self, fig, ax):
        print("TODO: Draw histogram of PE hit time")

    def draw_probe(self, fig, ax):
        print("TODO: Draw probe R(r, theta)")
        # 生成并绘制Probe函数
        # 下面是已有代码，需要相应修改
        # begin = time.time()
        # r_values, theta_values, R = generate_probe_function()
        # plot_probe_function(r_values, theta_values, R)
        # end = time.time()
        # print(end-begin)def generate_probe_function():
        #     r_values = np.linspace(0, 1,70)  # 这样生成点其实不太对，应该取下面的方式
        #     r_values = np.sqrt(r_values)   #使得取点均匀
        #     theta_values = np.linspace(0, 2*np.pi, 70)
        #     R = np.zeros((len(r_values), len(theta_values)))

        #     for i, r in enumerate(r_values):
        #         for j, theta in enumerate(theta_values):
        #             # 将 theta 映射到 [0, pi]，因为半圆对称
        #             # 可能的修改：看看能不能只画一半，然后粘到另外一半
        #             R[i, j] = calculate_photon_expectation(r, np.abs(np.pi - np.abs(theta % (2 * np.pi) - np.pi)))

        #     return r_values, theta_values, R   

        # def plot_probe_function(r_values, theta_values, R):
        #     r, theta = np.meshgrid(r_values, theta_values)
        #     X = r * np.sin(theta)
        #     Y = r * np.cos(theta)
            
        #     R = np.log10(R+1)    #转成对数
        #     fig, ax = plt.subplots(figsize=(10, 10))
        #     pic_levels = np.linspace(0, R.max(), 200)
        #     picture = ax.contourf(X, Y, blur_matrix(R.T), levels=pic_levels, cmap='jet')
            
        #     # 添加颜色条
        #     cbar = plt.colorbar(picture)
        #     cbar.set_label('Photon Expectation')
            
            
        #     plt.xlabel('X (r * cos(theta))')
        #     plt.ylabel('Y (r * sin(theta))')
        #     plt.title('Probe Function R(r, theta)')
        #     plt.gca().set_aspect('equal', adjustable='box')
        #     plt.tight_layout()
        #     plt.show()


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

"""
simulate.py

该模块用于模拟物理实验中的事件生成和处理。它包括以下功能：
- 处理命令行参数
- 读入几何文件
- 调用其他脚本进行顶点生成和光电子分布计算

使用方法：
python simulate.py -n <事件数量> -g <几何文件> -o <输出文件>
"""
import argparse
import h5py as h5
import numpy as np
from scripts import Vertex_Generation as VG
from scripts import utils
from scripts import PE_distribution_map as PDM

# 处理命令行
parser = argparse.ArgumentParser()
parser.add_argument("-n", dest="n", type=int, help="Number of events")
parser.add_argument("-g", "--geo", dest="geo", type=str, help="Geometry file")
parser.add_argument("-o", "--output", dest="opt", type=str, help="Output file")
args = parser.parse_args()

# 读入几何文件
with h5.File(args.geo, "r") as geo:
    print("读入geo.h5文件")
    Geo_Truth = np.zeros(len(geo['Geometry']), dtype=[('ChannelID', '<u4'),\
                                                       ('theta', '<f4'), ('phi', '<f4')])
    Geo_Truth['ChannelID'] = geo['Geometry']['ChannelID']
    Geo_Truth['theta'] = geo['Geometry']['theta']
    Geo_Truth['phi'] = geo['Geometry']['phi']

# 输出 这里应该是对顶点个数的循环，然后输出到文件
with h5.File(args.opt, "w") as opt:
    # 循环模拟
    print("生成模拟数据中")
    Particle_Truth = np.empty(args.n, dtype=[('EventID', '<i4'), ('x', '<f8'),\
                                              ('y', '<f8'), ('z', '<f8'), ('p', '<f8')])
    Particle_Truth = VG.ParticleTruth_generate(args.n, utils.Ri)

    Photon_truth_dtype = [('EventID', '<i4'), ('PhotonID', '<i4'), ('GenTime', '<f8')]
    Photon_Truth = np.empty(args.n*utils.n_photon_max,dtype=Photon_truth_dtype)
    Photon_Truth = VG.photon_generate(args.n)

    PET_truth_dtype = [('EventID', '<i4'), ('ChannalID', '<i4'), ('PETime', '<f8')]
    PETruth = np.empty(args.n*utils.n_photon_max, dtype=PET_truth_dtype)
    PETruth = PDM.calculate_photon_time(Particle_Truth, Photon_Truth)

    opt['ParticleTruth'] = Particle_Truth
    opt['PETruth'] = PETruth

import argparse

# 处理命令行
parser = argparse.ArgumentParser()
parser.add_argument("-n", dest="n", type=int, help="Number of events")
parser.add_argument("-g", "--geo", dest="geo", type=str, help="Geometry file")
parser.add_argument("-o", "--output", dest="opt", type=str, help="Output file")
args = parser.parse_args()

import h5py as h5
from tqdm import tqdm
import numpy as np

# 读入几何文件 要改，读入与我们的文件匹配
# HDF5 "geo.h5" {
# GROUP "/" {
#    DATASET "Geometry" {
#       DATATYPE  H5T_COMPOUND {
#          H5T_STD_U32LE "ChannelID";
#          H5T_IEEE_F32LE "theta";
#          H5T_IEEE_F32LE "phi";
#       }
#       DATASPACE  SIMPLE { ( 43212 ) / ( 43212 ) }
#       DATA {
with h5.File(args.geo, "r") as geo:
    print("TODO: Deal with geometry file")
    Particle_Truth = np.zeros(len(geo), dtype=[('ChannelID', '<u4'), ('theta', '<f4'), ('phi', '<f4')])
    Particle_Truth['ChannelID'] = geo['ChannelID']
    Particle_Truth['theta'] = geo['theta']
    Particle_Truth['phi'] = geo['phi']

# 输出 这里应该是对顶点个数的循环，然后输出到文件
with h5.File(args.opt, "w") as opt:
    # 循环模拟
    print("TODO: Event")
    for i in tqdm(range(args.n)):
        pass

    print("TODO: Write opt file")

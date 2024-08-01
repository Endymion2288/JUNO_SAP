import argparse
from scripts import Vertex_Generation as VG
from scripts import utils
from scripts import PE_distribution_map as PDM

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
    print("读入geo.h5文件")
    Geo_Truth = np.zeros(len(geo['Geometry']), dtype=[('ChannelID', '<u4'), ('theta', '<f4'), ('phi', '<f4')])
    Geo_Truth['ChannelID'] = geo['Geometry']['ChannelID']
    Geo_Truth['theta'] = geo['Geometry']['theta']
    Geo_Truth['phi'] = geo['Geometry']['phi']

# 输出 这里应该是对顶点个数的循环，然后输出到文件
with h5.File(args.opt, "w") as opt:
    # 循环模拟
    print("生成模拟数据中")
    Particle_Truth = np.empty(args.n, dtype=[('EventID', '<i4'), ('x', '<f8'), ('y', '<f8'), ('z', '<f8'), ('p', '<f8')])
    Particle_Truth = VG.ParticleTruth_generate(args.n, utils.Ri)

    Photon_truth_dtype = [('EventID', '<i4'), ('PhotonID', '<i4'), ('GenTime', '<f8')]
    Photon_Truth = np.empty(args.n*utils.n_photon_max,dtype=Photon_truth_dtype)
    Photon_Truth = VG.photon_generate(args.n)

    PET_truth_dtype = [('EventID', '<i4'), ('ChannalID', '<i4'), ('PETime', '<f8')]
    PETruth = np.empty((Particle_Truth['EventID'].shape[0], Photon_Truth['PhotonID'].shape[0], Photon_Truth['GenTime'].shape[0]), dtype=PET_truth_dtype)
    PETruth = PDM.calculate_photon_time(Particle_Truth, Photon_Truth)

    opt['ParticleTruth'] = Particle_Truth
    opt['PETruth'] = PETruth
    # for i in tqdm(range(args.n)):
    #     pass


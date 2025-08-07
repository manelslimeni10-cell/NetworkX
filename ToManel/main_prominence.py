# -*- coding: utf-8 -*-
"""
Created on Mon May 22 10:18:27 2023

@author: ERGUI19
"""

import os

from terrain import Terrain
from extendedsurfacenetwork import ExtendedSurfaceNetwork
from prominencegraph import ProminenceGraph
from depressiongraph import DepressionGraph
from valleygraph import ValleyGraph
#from iomodule import writeShpCandidateSaddle, writeShpSaddle, writeGpkgMultiPoint
#from iomodule import writeGpkgNode, writeGpkgRidge, writeGpkgThalweg
from iomodule import loadNetwork
from iomodule import writeGpkgLine

os.environ['GDAL_DATA'] = os.environ['CONDA_PREFIX'] + r'\Library\share\gdal'
os.environ['PROJ_LIB'] = os.environ['CONDA_PREFIX'] + r'\Library\share'

home = 'C:/Chezmoi/'
if os.name == 'posix':
    home = '/home/eric/'

#directory = home + "Valley/Estuaire/"
#filename = directory + "northshore.tif"

#directory = home + "Valley/Denali/"
#filename = directory + "USGS_2_n63w153_20190430.tif"

directory = home + "Valley/JacquesCartier/"
filename = directory + "Raster.tif"

#directory = home + "Valley/Alaska/"
#filename = directory + "tonsina2.tif"

#directory = home + "Valley/Data/"
#filename = directory + "MNT_brut_fusion_zone_test.tif"

#directory = home + "Valley/Rhone/"
#filename = directory + "filtrhone.tif"

terrain = Terrain(filename)

network = loadNetwork(directory, 'network', terrain)

#promgraph = ProminenceGraph(network)
#promgraph.buildGraph(1500,100)
#promgraph.createPromMatrix()
#promgraph.createHilltopMatrix()

#depgraph = DepressionGraph(network)
#depgraph.buildPuddleGraph()

valleygraph = ValleyGraph(network)
valleygraph.buildValleyGraph('horton', 10)
#valleyset = depgraph.buildValleySystem(19624, 5)

# network.createClassMatrices()
# import fiona
# layer = fiona.open(directory+'poinaturel.gpkg')
# featurelist = [f for f in layer]
# layer.close()
# peaklist = [f for f in featurelist if f.properties['fclass'] == 'peak']
# for p in peaklist:
#     x, y = p.geometry['coordinates']
#     i, j = terrain.fromCoordinatesToIndex(x,y)
#     if (i,j) in network.nodeidx:
#         n = network.nodeidx[i,j]
#         network.nodedict[n]['name'] = p['properties']['name']

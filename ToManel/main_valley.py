
import os
import shapely.geometry

import deffunction as df
from terrain import Terrain
from extendedsurfacenetwork import ExtendedSurfaceNetwork
from valleygraph import ValleyGraph
#from iomodule import writeShpCandidateSaddle, writeShpSaddle, writeGpkgMultiPoint
#from iomodule import writeGpkgNode, writeGpkgRidge, writeGpkgThalweg
from iomodule import loadNetwork
from iomodule import writeGpkgLine

#os.environ['GDAL_DATA'] = os.environ['CONDA_PREFIX'] + r'\Library\share\gdal'
#os.environ['PROJ_LIB'] = os.environ['CONDA_PREFIX'] + r'\Library\share'

home = 'C:/Chezmoi/'
if os.name == 'posix':
    home = '/home/eric/'

directory = home + "Valley/JacquesCartier/"
filename = directory + "Raster.tif"

#directory = home + "Valley/Alaska/"
#filename = directory + "tonsina2.tif"

#directory = home + "Valley/Rhone/"
#filename = directory + "filtrhone.tif"

terrain = Terrain(filename)

network = loadNetwork(directory, 'jacquescartier', terrain)
#network = loadNetwork(directory, 'network2', terrain)
#network = loadNetwork(directory, 'rhone', terrain)

valleygraph = ValleyGraph(network, False)

# heightrange = range(20, 45, 5)
# itlist = [40998, 39088, 37412, 35461, 34894, 30243, 30298, 11922, 11278, 11148, 11320, 11355, 28251, 23810, 19321, 19735, 41006]
# #itlist = [34894]
# valleydict = {}
# leftlinedict = {}
# rightlinedict = {}
# skeletondict = {}
# for it in itlist:
#     print("Valley", it)
#     valley = Valley(network)
#     valley.buildValley(it)

# #leftline, rightline, leftdist, rightdist, leftwidth, rightwidth = valley.measureBorderDifference(heightrange)
#     leftline, rightline, skeleton = valley.computeLines(heightrange)
#     valleydict[it] = valley
#     leftlinedict[it] = leftline
#     rightlinedict[it] = rightline
#     skeletondict[it] = skeleton
# #leftmeandist = [sum(leftdist[h])/len(leftdist[h]) for h in heightrange]
# #rightmeandist = [sum(rightdist[h])/len(rightdist[h]) for h in heightrange]

# for it in itlist:
#     strit = str(it)
#     writeGpkgLine(leftlinedict[it], terrain, directory, "borderleft"+strit)
#     writeGpkgLine(rightlinedict[it], terrain, directory, "borderright"+strit)
#     writeGpkgLine(skeletondict[it], terrain, directory, "skeleton"+strit)

# import csv
# n = max([len(leftdist[i]) for i in heightrange])
# ni = [len(leftdist[i]) for i in heightrange]
# rows = []
# for i in range(n):
#     row = []
#     for j in range(len(heightrange)):
#         if i < ni[j]:
#             row.extend(leftdist[heightrange[j]][i])
#         else:
#             row.extend(('', ''))
#     rows.append(row)
# with open(directory+'distleft'+stritlast+'.csv', 'w') as f:
#     write=csv.writer(f)
#     write.writerows(rows)
# n = max([len(rightdist[i]) for i in heightrange])
# ni = [len(rightdist[i]) for i in heightrange]
# rows = []
# for i in range(n):
#     row = []
#     for j in range(len(heightrange)):
#         if i < ni[j]:
#             row.extend(rightdist[heightrange[j]][i])
#         else:
#             row.extend(('', ''))
#     rows.append(row)
# with open(directory+'distright'+stritlast+'.csv', 'w') as f:
#     write=csv.writer(f)
#     write.writerows(rows)
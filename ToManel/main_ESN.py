
import os
from time import perf_counter_ns

from terrain import Terrain
from extendedsurfacenetwork import ExtendedSurfaceNetwork
from depressiongraph import DepressionGraph
#from iomodule import writeShpCandidateSaddle, writeShpSaddle
from iomodule import writeGpkgNode, writeGpkgRidge, writeGpkgThalweg, writeGpkgPuddle

os.environ['GDAL_DATA'] = os.environ['CONDA_PREFIX'] + r'\Library\share\gdal'
os.environ['PROJ_LIB'] = os.environ['CONDA_PREFIX'] + r'\Library\share'

home = 'C:/Chezmoi/'
if os.name == 'posix':
    home = '/home/eric/'
#directory = home + 'Valley/dtm_05m/'
#filename = directory + 'dtm_05m.asc'

#directory = home + 'Valley/Cliptest/'
#filename = directory + 'cliptest.tif'

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Mesopotamia/"
#filename = directory + 'srtm_UTM.tif'

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Estuary/"
#filename = directory + 'estuary.tif'

#directory = "C:/Chezmoi/Valley/"
#filename = directory + 'g11.tif'
#filename = directory + 'G11_310813_100.tif'

#directory = "C:/Chezmoi/Mario/DTM_2/"
#filename = directory + "DTM_2mclip.tif"

#directory = home + "Valley/dtm_network/"
#filename = directory + "dtm_05m_comuni.tiff"

#directory = home + "Dropbox/Boulot/CodeTalweg/Cut/"
#filename = directory + "tmp.tif"

#directory = home + "Valley/JacquesCartier/"
#filename = directory + "Raster.tif"

#directory = home + "Valley/Data/"
#filename = directory + "MNT_brut_fusion_zone_test.tif"
#filename = directory + "MNT_breche_fusion_zone_test.tif"

#directory = home + "Valley/Rhone/"
#filename = directory + "filtrhone.tif"
#filename = directory + "tmp7.tif"

directory = home + "Valley/Alaska/"
filename = directory + "tonsina2.tif"

#directory = home + "Valley/Denali/"
#filename = directory + "USGS_2_n63w153_20190430.tif"

#directory = home + "Valley/Estuaire/"
#filename = directory + "northshore.tif"

#directory = home + "Valley/F22d01_0201/f22d01_201/"
#filename = directory + "w001001.adf"

#directory = home + "Valley/Eternite/"
#filename = directory + "eternite.tif"

#directory = home + "Dropbox/Boulot/CodeTalweg/Cut/"
#filename = directory + "tmp7.tif"

#directory = home + "Dropbox/Boulot/CodeTalweg/mnt_prod/"
#filename = directory + 'w001001x.adf'
#filename = directory + 'test.tif'

#directory = "C:/Donnees_Base/Berev_brule/"
#filename = directory + 'MNT_BEREV_BRULE.tif'

#directory = "C:/Donnees_Base/Kinonge_brule/"
#filename = directory + 'MNT_KINONGE_BRULE.tif'

#directory = "C:/Donnees_Base/Abitibi_brule/"
#filename = directory + 'MNT_ABITIBI_BRULE.tif'

print(filename)
terrain = Terrain(filename)
#saddledict, saddleidx = terrain.computeSaddles()
#writeShpCandidateSaddle(saddledict, directory+'csaddle', terrain)

network = ExtendedSurfaceNetwork()
#network.saveNetwork(directory, 'directed')
network.buildESNFromTerrain(terrain, sd = True, smooth = True)
network.addThalwegSlopeInDegree()
network.addRidgeSlopeInDegree()

start = perf_counter_ns()
depgraph = DepressionGraph(network)
depgraph.buildPuddleGraph()
puddledict = depgraph.getThalwegsInsidePuddles()
end = perf_counter_ns()
print("Puddle computation time:", end - start)
start = perf_counter_ns()
network.assignFlowDirection(puddledict)
network.accumulateFlow()
end = perf_counter_ns()
print("Flow direction and accumulation computation time:", end - start)

network.assignStrahlerOrder(11000)
network.assignHortonOrder()
network.saveNetwork(directory, 'network')

writeGpkgNode(network.nodedict, terrain, directory, 'node')
writeGpkgRidge(network.ridgedict, terrain, directory, 'ridge')
writeGpkgThalweg(network.thalwegdict, terrain, directory, 'thalweg')


from terrain import Terrain
from thalwegnetwork import ThalwegNetwork
#from iomodule import writeShpCandidateSaddle, writeShpSaddle
from iomodule import writeShpNode, writeShpLine

#directory = '/home/eric/Dropbox/Boulot/CodeTalweg/dtm_05m/'
#filename = directory + 'dtm_05m.asc'

#directory = 'C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Cliptest/'
#filename = directory + 'cliptest.tif'

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Mesopotamia/"
#filename = directory + 'srtm_UTM.tif'

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Estuary/"
#filename = directory + 'estuary.tif'

#directory = "C:/Chezmoi/"
#filename = directory + 'G11_310813_100.tif'

#directory = "C:/Chezmoi/Mario/DTM_2/"
#filename = directory + "DTM_2mclip.tif"

#directory = "C:/Chezmoi/Bilel/Code/"
#filename = directory + "filteredrhone.tif"

directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/mnt_prod/"
#filename = directory + 'w001001x.adf'
filename = directory + 'test.tif'

print(filename)
terrain = Terrain(filename)
#saddledict, saddleidx = terrain.computeSaddles()
#writeShpCandidateSaddle(saddledict, directory+'csaddle', terrain)

network = ThalwegNetwork()
#network.terrain = terrain
#network.mergeSaddles(saddledict, saddleidx)
#writeShpSaddle(saddledict, directory+'saddle', terrain)
network.buildFromTerrain(terrain, False)

#writeShpNode(network.nodedict, directory+'nodetest', terrain)
#writeShpLine(network.thalwegdict, directory+'thalwegtest', terrain)


import os

from terrain import Terrain
#from surfacenetwork import SurfaceNetwork
from streamnetwork import StreamNetwork
from iomodule import writeGpkgNode, writeGpkgLine
from iomodule import writeGpkgThalweg, writeGpkgMultiPoint

home = 'C:/Chezmoi/'
if os.name == 'posix':
    home = '/home/eric/'

#directory = '/home/eric/Dropbox/Boulot/CodeTalweg/dtm_05m/'
#filename = directory + 'dtm_05m.asc'

#directory = home + 'Dropbox/Boulot/CodeTalweg/Cliptest/'
#filename = directory + 'cliptest.tif'

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Mesopotamia/"
#filename = directory + 'srtm_UTM.tif'

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Estuary/"
#filename = directory + 'estuary.tif'

#directory = "C:/Chezmoi/G14_19_100/"
#filename = directory + 'tif1.tif'

#directory = home + "Dropbox/Boulot/CodeTalweg/mnt_prod/"
#filename = directory + 'w001001x.adf'

#directory = "C:/Donnees_Base/Abitibi/"
#filename = directory + 'MNT_Abitibi_1.tif'

#directory = "C:/Donnees_Base/Abitibi_brule/"
#filename = directory + 'MNT_ABITIBI_BRULE.tif'

#directory = "C:/Donnees_Base/Kinonge/"
#filename = directory + 'MNT_Kinonge_2.tif'

#directory = "C:/Donnees_Base/Berev/"
#filename = directory + 'MNT_BEREV_3.tif'

#directory = "C:/Chezmoi/Bilel/Code/"
#filename = directory + "filteredraster.tif"

#directory = "C:/Chezmoi/Gabriel/"
#filename = directory + "14-2315207F07_100m_CANQ-M7.tif"

directory = home + "Valley/Rhone/"
filename = directory + "RasterRhone.tif"

print(filename)
terrain = Terrain(filename)

network = StreamNetwork()
network.buildStreamsFromTerrain(terrain)

#print("Pruning the network")
#network.pruneNetwork(6, 30)

#writeShpNode(network.nodedict, directory+'streamnode', terrain)
#writeGpkgThalweg(network.thalwegdict, directory, 'thalweg', terrain)
#writeShpLine(network.ridgedict, directory+'ridge', terrain)

#writeShpMultiPoint(network.puddledict, network.nodedict, directory+'puddle', terrain)
#writeShpStream(network.thalwegdict, directory+'stream', terrain)

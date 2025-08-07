# -*- coding: utf-8 -*-
"""
Created on Mon Oct 21 16:27:56 2019

@author: ERGUI19
"""

from bilinearterrain import BilinearTerrain
from bilinearsurfacenetwork import BilinearSurfaceNetwork
from iomodule import writeShpNode, writeShpLine


#directory = '/home/eric/Dropbox/Boulot/CodeTalweg/Cliptest/'
#directory = 'C:/Chezmoi/Dropbox/Boulot/CodeTalweg/Cliptest/'
#filename = directory + 'cliptest.tif'

directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/mnt_prod/"
filename = directory + 'w001001x.adf'

#directory = "C:/Chezmoi/Tmp/"
#filename = directory + 'test.tif'
print(filename)
bterrain = BilinearTerrain(filename)
bsn = BilinearSurfaceNetwork()
bsn.buildFromTerrain(bterrain)

#thalweg_graph = ThalwegGraph.from_raw_structure(network.thalwegdict_for_graph)

writeShpNode(bsn.nodedict, directory+'bilinearnodebis', bterrain)
#writeShpLine(bsn.thalwegdict, directory+'bilinearthalweg', bterrain)
#writeShpLine(bsn.ridgedict, directory+'bilinearridge', bterrain)

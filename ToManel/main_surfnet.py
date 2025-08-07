
from terrain import Terrain
from surfacenetwork import SurfaceNetwork
#from iomodule import writeShpCandidateSaddle, writeShpSaddle
from iomodule import writeGpkgNode, writeGpkgRidge, writeGpkgThalweg

import networkx as nx
import matplotlib.pyplot as plt
from surfacenetwork import network_graph,degree_centrality, closeness_centrality,betweenness_centrality, shortest_path, adjacency_matrix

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

#directory = "C:/Chezmoi/Dropbox/Boulot/CodeTalweg/mnt_prod/"
#filename = directory + 'w001001x.adf'
#filename = directory + 'test.tif'

directory = "C:/Users/MASLI14/Desktop/test_net.x/input/"
filename = directory + 'MNT_KINONGE_BRULE.tif'

print(filename)
terrain = Terrain(filename)
#saddledict, saddleidx = terrain.computeSaddles()
#writeShpCandidateSaddle(saddledict, directory+'csaddle', terrain)

network = SurfaceNetwork()
#network.terrain = terrain
#network.mergeSaddles(saddledict, saddleidx)
#writeShpSaddle(saddledict, directory+'saddle', terrain)
network.buildFromTerrain(terrain, False)
 
G= network_graph(network.nodedict, network.ridgedict, network.thalwegdict )

# Example node
node_id = 1946

degree_centrality(G, node_id)
# betweenness_centrality(G, node_id)     ------so slow for large networks
# closeness_centrality(G, node_id)       so slow for large networks

# Example shortest path
shortest_path(G, source=1946, target=2035)

# To get adjacency matrix        --too large to verify 
# adj = adjacency_matrix(G)
# print(adj)

# for smaller adjacency test with 2 hopes arround node 1946
sub_nodes = list(nx.ego_graph(G, 1946, radius=2).nodes())
subG = G.subgraph(sub_nodes)
adj = nx.adjacency_matrix(subG)
print(adj)

# Fast betweenness/closeness centrality in the small subgraph
bet_cent = nx.betweenness_centrality(subG)
print("Betweenness centrality in subgraph:")
for n, v in bet_cent.items():
    print(f"Node {n}: {v}")

clo_cent = nx.closeness_centrality(subG)
print("Closeness centrality in subgraph:")
for n, v in clo_cent.items():
    print(f"Node {n}: {v}")





writeGpkgNode(network.nodedict, terrain, directory, 'node')
writeGpkgThalweg(network.thalwegdict, terrain, directory, 'thalweg')
writeGpkgRidge(network.ridgedict, terrain, directory, 'ridge')

# coding=utf-8
# coding=utf-8
"""
prominencegraph.py:
    Class defining a tree of prominences.
    
    author: Eric Guilbert
"""
import numpy as np

import deffunction as df
import extendedsurfacenetwork

class ProminenceGraph:
    # a class defining a set of prominences connected into a graph
    # A prominence is built as an aggregation of hills coming from the SN
    # A prominence is delineated by a set of thalwegs
    # a prominence is characterised by a peak and a key saddle. 
    # The peak is the highest peak of the prominence and the key saddle is the 
    # highest saddle on the border of the prominence.
    # In the prominence graph, nodes are prominences 
    # and adjacency is defined by shared saddles.
    
    def __init__(self, network, threshold = 300):
        self.esn = network
        self.promdict = {}
        self.saddledict = {}
        self.edgedict = {}
        self.threshold = threshold
        # an edge connects two hills and has the common saddle for attribute
        for i in network.nodedict:
            n = network.nodedict[i]
            # we only consider saddles because a hill always has at least one saddle
            # and the highest point on the boundary is always a saddle
            # we miss some edges like this but they are not the ones to be merged
            if n['type'] == df.SADDLE:
                # take all the hills connecting to a saddle
                hillset = network.getNeighbouringHills(i)
                # sort them so that hills in edges are always in the same order
                tmplist = sorted(hillset, reverse = True)
                # take pairs of hills and add them as edges
                while tmplist:
                    ih = tmplist.pop()
                    for jh in tmplist:
                        # if two hills are connected by several saddles, the edge is the highest saddle
                        if (ih,jh) in self.edgedict:
                            n1 = self.edgedict[ih,jh]
                            z1 = network.nodedict[n1]['z']
                            z2 = n['z']
                            if z2 > z1:
                                self.edgedict[ih,jh] = i
                        else:
                            self.edgedict[ih,jh] = i
        # a saddle can be in several edges if the saddle connects more than two hills
        # saddledict contains the edges that pass through a saddle
        for ie in self.edgedict:
            i = self.edgedict[ie]
            if i in self.saddledict:
                self.saddledict[i].append(ie)
            else:
                self.saddledict[i] = [ie]
        for idhill in network.hilldict:
            hill = network.hilldict[idhill]
            border = hill['boundary']
            holes = hill['hole']
            for hole in holes:
                border.extend(hole)
            self.promdict[idhill] = {
                'peak': network.getPeak(idhill),
                'hill': {idhill},
                'edge': set(),
                'saddle': None,
                'chain': network.getHillChain(idhill),
                'spur': set(),
                'borderplus': {t for t in border if t > 0},
                'borderminus': {-t for t in border if t < 0},
            }
            self.computeKeySaddle(idhill)
        # add the edges of each prom
        for ie in self.edgedict:
            i1 = ie[0]
            i2 = ie[1]
            self.promdict[i1]['edge'].add(ie)
            self.promdict[i2]['edge'].add(ie)
    
    def promMinHeight(self, idprom):
        """
        retuns the height of a prom measured between its peak and its key saddle

        Parameters
        ----------
        idprom : integer
            the id of the prom.

        Returns
        -------
        float
            the height of the prom.

        """
        prom = self.promdict[idprom]
        node = self.esn.nodedict
        zmin = node[prom['saddle']]['z']
        zmax = node[prom['peak']]['z']
        return zmax - zmin
        
    def promMaxHeight(self, idprom):
        """
        returns the height of a prom measured between its peak and the lowest
        point on its boundary

        Parameters
        ----------
        idprom : integer
            the id of the prom.

        Returns
        -------
        float
            the height of the prom.

        """
        prom = self.promdict[idprom]
        network = self.esn
        zmax = network.nodedict[prom['peak']]['z']
        thalwegs = prom['borderplus'] | prom['borderminus']
        nodeset = set()
        for it in thalwegs:
            inode = network.thalwegdict[it]['end']
            nodeset.add(inode)
        # get the lowest node
        zmin = network.terrain.maxz
        for inode in nodeset:
            z = network.nodedict[inode]['z']
            if z < zmin:
                zmin = z
        return zmax - zmin
        
    def getBorder(self, idprom):
        prom = self.promdict[idprom]
        #borderminus = {-t for t in prom['borderminus']}
        borderminus = prom['borderminus']
        return prom['borderplus'].union(borderminus)
    
    def computeKeySaddle(self, idprom):
        """
        The key saddle of a prominence is the highest saddle on its border

        Parameters
        ----------
        idprom : integer
            id of the prominence.

        Returns
        -------
        idmax : integer
            id of the key saddle.

        """
        network = self.esn
        # get all the saddles located on the prominence border
        thalwegs = self.getBorder(idprom)
        saddleset = set()
        for it in thalwegs:
            isaddle = network.thalwegdict[it]['start']
            saddleset.add(isaddle)
        # get the highest saddle
        idmax = -1
        zmax = network.terrain.nodata
        for isaddle in saddleset:
            z = network.nodedict[isaddle]['z']
            if z > zmax:
                idmax = isaddle
                zmax = z
        if idmax == -1:
            print("erreur keySaddle", idprom)
        self.promdict[idprom]['saddle'] = idmax       
         
    def sortChainsAndSpurs(self, iprom):
        network = self.esn
        prom = self.promdict[iprom]
        for ichain, chain in prom['chain'].items():
            start = network.ridgedict[chain[0]]['start']
            end = network.ridgedict[chain[-1]]['end']
            zmin = network.nodedict[start]['z']
            zmax = network.nodedict[end]['z'] # check if zmax > zmin?
            dz = zmax - zmin
            if dz > self.threshold:
                prom['spur'].add(ichain)
        
    def mergeProminences(self, maxprom, iprom):
        network = self.esn
        # get all other edges connected to iprom
        edge = min(maxprom, iprom), max(maxprom, iprom)
        otheredges = set(self.promdict[iprom]['edge'])
        otheredges.remove(edge)
        # update other edges by replacing other prom values with maxprom
        otherprom = -1
        for e in otheredges:
            # get the prom connected to prom
            if e[0] == iprom:
                otherprom = e[1]
            else:
                otherprom = e[0]
            newe = min(maxprom, otherprom), max(maxprom, otherprom)
            olds = self.edgedict[e] # saddle between prom and otherprom
            # newe replaces e
            # if newe already exists, check which saddle to keep
            if newe in self.edgedict:
                j1 = self.edgedict[newe] # saddle between maxprom and otherprom
                z1 = network.nodedict[j1]['z']
                z2 = network.nodedict[olds]['z']
                if z2 > z1 or (z2 == z1 and olds > j1):
                    self.edgedict[newe] = olds # the edge is the older saddle
                    self.saddledict[olds].append(newe)
                    self.saddledict[j1].remove(newe)
            else:
                self.edgedict[newe] = olds
                self.saddledict[olds].append(newe)
            self.saddledict[olds].remove(e)
            # the old edge is removed
            del self.edgedict[e]
            # replace the edge in the prom
            self.promdict[otherprom]['edge'].add(newe)
            self.promdict[otherprom]['edge'].remove(e)
            # and add it in maxprom
            self.promdict[maxprom]['edge'].add(newe)

        self.promdict[maxprom]['edge'].remove(edge)
        saddle = self.edgedict[edge]
        self.saddledict[saddle].remove(edge)
        del self.edgedict[edge]
        
        # update prom border and key saddle
        superprom = self.promdict[maxprom]
        borderplus = superprom['borderplus']
        borderminus = superprom['borderminus']
        # add all the borders
        prom = self.promdict[iprom]
        borderplus.update(prom['borderplus'])
        borderminus.update(prom['borderminus'])
        # remove those which also appear on the other side
        newborderminus = borderminus.difference(borderplus)
        newborderplus = borderplus.difference(borderminus)
        superprom['borderplus'] = newborderplus
        superprom['borderminus'] = newborderminus
        
    def buildGraph(self, zmin = 0, promheight = 10000):
        network = self.esn
        #for i in self.promdict:
        #    self.sortChainsAndSpurs()
        # order saddles from the lowest to the highest
        sortedsaddles = [i for i in self.saddledict]
        sortedsaddles.sort(key = lambda i: network.nodedict[i]['z'])
        print("number of saddles", len(sortedsaddles))
        while sortedsaddles:
            isaddle = sortedsaddles.pop()
            edges = self.saddledict[isaddle]
            if not edges:
                continue
            if len(edges) != 1:
                print(": Edges at saddle", isaddle, "are", edges)
            # get the one with the highest peak
            proms = {i for edge in edges for i in edge}
            zmax = network.terrain.nodata
            maxprom = -1
            # get the highest prominence
            for prom in proms:
                ipeak = self.promdict[prom]['peak']
                z = network.nodedict[ipeak]['z']
                if z > zmax:
                    zmax = z
                    maxprom = prom
            proms.remove(maxprom)
            # do not merge proms whose peak is above zmin
            proms = {p for p in proms if network.nodedict[self.promdict[p]['peak']]['z'] < zmin or self.promMinHeight(p) < promheight}
            for prom in proms:
                self.mergeProminences(maxprom, prom)
                del self.promdict[prom]
            self.computeKeySaddle(maxprom)                
        saddles = [i for i in self.saddledict]
        for isaddle in saddles:
            if not self.saddledict[isaddle]:
                del self.saddledict[isaddle]
                    
    def buildGraphRidge(self):
        network = self.esn
        # order saddles from the lowest to the highest
        sortedsaddles = [i for i in self.saddledict]
        sortedsaddles.sort(key = lambda i: network.nodedict[i]['z'])
        print("number of saddles", len(sortedsaddles))
        while sortedsaddles:
            isaddle = sortedsaddles.pop()
            edges = self.saddledict[isaddle]
            if not edges:
                continue
            if len(edges) != 1:
                print("Edges at saddle", isaddle, "are", edges)
            # get the one with the highest peak
            proms = {i for edge in edges for i in edge}
            zmax = network.terrain.nodata
            imaxprom = -1
            # get the highest prominence
            for prom in proms:
                ipeak = self.promdict[prom]['peak']
                z = network.nodedict[ipeak]['z']
                if z > zmax:
                    zmax = z
                    imaxprom = prom
            proms.remove(imaxprom)
            maxprom = self.promdict[imaxprom]
            # get the saddles at the end of the ridge chains
            # they are the keys in the chain dict
            saddlelist = maxprom['chain']
            if len(saddlelist) > 2:
                continue
            if not isaddle in saddlelist:
                continue
            proms = [prom for prom in proms if len(self.promdict[prom]['chain']) <=2 and isaddle in self.promdict[prom]['chain']]
            if len(proms) > 1:
                continue
            for iprom in proms:
                self.mergeProminences(imaxprom, iprom)
                prom = self.promdict[iprom]
                chain = prom['chain'][isaddle][::-1]
                jsaddle = network.ridgedict[chain[-1]]['end']
                saddlelist = [i for i in prom['chain'] if i!= isaddle]
                if saddlelist:
                    jsaddle = saddlelist[0]
                    chain = prom['chain'][jsaddle] + chain
                maxprom['chain'][jsaddle] = chain + maxprom['chain'][isaddle]
                del self.promdict[iprom]
            del maxprom['chain'][isaddle]

        
    def computeBorder(self, promid):
        network = self.esn
        prom = self.promdict[promid]
        hills = prom['hill']
        stack = set(prom['lower'])
        while stack:
            iprom = stack.pop()
            prom = self.promdict[iprom]
            hills.update(prom['hill'])
            stack.update(prom['lower'])
        # hills contains all the hills inside the prominence
        # get all the thalwegs in the prominence 
        # and keep only those on the border of the prominence
        thalwegs = []
        for ihill in hills:
            hill = network.hilldict[ihill]
            thalwegs.extend(hill['boundary'])
            for hole in hill['hole']:
                thalwegs.extend(hole)
        # now we have all the thalwegs located in the prominence
        # to keep those on the border, we keep only those which apear once
        # others appear twice as positive and negative
        thalwegplus = {t for t in thalwegs if t > 0}
        thalwegminus = {t for t in thalwegs if t < 0}
        borderplus = {t for t in thalwegplus if -t not in thalwegminus}
        borderminus = {-t for t in thalwegminus if -t not in thalwegplus}
        self.promdict[promid]['borderplus'] = borderplus
        self.promdict[promid]['borderminus'] = borderminus

    def createPromMatrix(self):
        network = self.esn
        terrain = network.terrain
        thalwegdict = network.thalwegdict
        boundary = set(terrain.boundary)
        #promlist = self.getPromRoots()
        self.prommatrix = terrain.nodata*np.ones((terrain.m, terrain.n), dtype=int)
        for ip in self.promdict:
            p = self.promdict[ip]
            thalwegs = [t for t in p['borderminus']]
            thalwegs.extend(p['borderplus'])
            borderset = set()
            for t in thalwegs:
                borderset.update(thalwegdict[t]['polyline'])
            pointset = set()
            for h in p['hill']:
                ridges = network.hilldict[h]['ridge']
                for r in ridges:
                    line = network.ridgedict[r]['polyline'][1:]
                    pointset.update(line)
            pointset.difference_update(borderset)
            stack = set(pointset)
            while stack:
                i,j = stack.pop()
                neighbours = [(i+di, j+dj) for di,dj in df.ldr4]
                neighbours = [p for p in neighbours if p not in pointset and p not in borderset and p not in boundary]
                stack.update(neighbours)
                pointset.update(neighbours)
            for (i,j) in pointset:
                self.prommatrix[i,j] = ip
        
    def createHilltopMatrix(self):
        network = self.esn
        terrain = network.terrain
        zdict = {ip: network.nodedict[self.promdict[ip]['saddle']]['z'] for ip in self.promdict}
        self.hilltopmatrix = self.prommatrix.copy()
        it = np.nditer(self.hilltopmatrix, flags = ['multi_index'], op_flags = ['readwrite'])
        for x in it:
            (i, j) = it.multi_index
            ip = x.item()
            if ip !=terrain.nodata and terrain.dtm[i,j] < zdict[ip]:
                x[...] = terrain.nodata

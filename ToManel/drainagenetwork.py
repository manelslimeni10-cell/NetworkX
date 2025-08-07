# -*- coding: utf-8 -*-
"""
Created on Tue Aug 5 21:30:05 2020

@author: ERGUI19
"""
from time import perf_counter_ns
from math import sqrt

import deffunction as df
from surfacenetwork import SurfaceNetwork
from streamnetwork import StreamNetwork

class DrainageNetwork(SurfaceNetwork, StreamNetwork):
    """
    DrainageNetwork stores a drainage network defined by a set of streams and a
    set of ridges that are the drainage divides. It inherits from SurfaceNetwork
    and StreamNetwork which produces the stream network as a directed graph and 
    computes the Strahler order of each stream.
    DrainageNetwork adds the ridges defined in a similar way as in SurfaceNetwork
    but adding those drainage divides and it defines catchment areas, allowing
    for the computation of flow accumulation at each confluence or saddle point.
    """
    
    def buildDrainageFromTerrain(self, terrain, sd = False):
        """
        Builds a drainage network on a given terrain. Starts by building the
        stream network. Follows with ridges. Then computes the catchment area of
        each stream based on the ridges.

        Parameters
        ----------
        terrain : Terrain
            Instance of the class Terrain on which the network is built.
        sd : boolean
            True if the network does not have diffluences (single direction)
        correction : boolean
            True if a correction is done to stay closer to the gradient
            False if the descent direction is not corrected as in D8

        Returns
        -------
        None.

        """
        self.computeDirectedSurfaceNetwork(terrain)
        
        self.computeDrainage(sd)

    def computeDirectedSurfaceNetwork(self, terrain):
        df.distancefactor = sqrt(2)/2
        self.buildFlowThalwegsFromTerrain(terrain, False)
        start = perf_counter_ns()
        divide = True
        df.distancefactor = 2/3
        self.instantiateRidgesAtSaddles(divide)
        # erase line property in saddles
        for ipt in self.nodedict:
            if 'line' in self.nodedict[ipt]:
                del self.nodedict[ipt]['line']
        self.instantiateRidgesAtPitsAndConfluences()
        self.traceRidges(divide, True)
        self.orderRidgesAroundNodes()
        #self.removeSpuriousRidges()
        end = perf_counter_ns()
        print("Ridge computation time:", end - start)
        start = perf_counter_ns()
        self.computeThalwegDales()
        end = perf_counter_ns()
        print("Dale computation time:", end - start)
        start = perf_counter_ns()
        self.addPuddles()
        self.mergePuddlesAndAssignFlow()
        end = perf_counter_ns()
        print("Flow direction computation time:", end - start)
        
    def computeDrainage(self, sd = False):
        start = perf_counter_ns()
        if sd:
            self.makeSingleFlow()
        #self.assignStrahlerOrder()
        end = perf_counter_ns()
        print("Strahler order computation time:", end - start)
        self.accumulateFlow()
        
    def instantiateRidgesAtPitsAndConfluences(self):
        """
        Instantiates ridge objects between two thalwegs at pits of degree three
        or more. 
        
        Returns
        -------
        None.
        
        """
        # key for new ridges        
        ridgestart = max(self.ridgedict) + 1
        ridgekey = ridgestart
        divideside = {}

        # we check z>nodata to avoid starting a ridge in a hole 
        # we start ridges between two consecutive thalwegs from pits and confluences
        # pits with one thalweg are excluded
        pitlist = [i for i in self.nodedict \
                   if ((self.nodedict[i]['type'] == df.PIT and len(self.nodedict[i]['thalweg'])>1)\
                   or self.nodedict[i]['type'] == df.CONFLUENCE) and self.nodedict[i]['z']>self.terrain.nodata]
        
        for ipt in pitlist:
            #if ipt!=testipt:
            #    continue
            pt = self.nodedict[ipt]
                    
            # we get the list of thalwegs
            thalweglist = pt['thalweg']
            #print('Node ', ipt, thalweglist)

            (i,j) = pt['ij']
            # orderedneighbours is the neighbours of (i,j) in clockwise order
            orderedneighbours = [(i+di, j+dj) for (di,dj) in self.terrain.neighbour[i,j]]
            # for each thalweg, we start a ridge on its right
            for it, t in enumerate(thalweglist):
                #print('thalweg', it, t)
                # at a pit, thalweg ids are all negative
                if t > 0:
                    ihill = self.thalwegdict[t]['righthill']
                else:
                    ihill = self.thalwegdict[-t]['lefthill']
                hill = self.hilldict[ihill]
                
                thalwegline = hill['dangling']

                nt = len(thalweglist) -1
                # tright is the next thalweg in the list
                # because the list is in clockwise order, it is the thalweg on the right
                if it == nt:
                    tright = thalweglist[0]
                else:
                    tright = thalweglist[it+1]
                # pleft and pright are coordinates of thalwegs' second points
                if t>0:
                    pleft = self.thalwegdict[t]['polyline'][1]
                else:
                    pleft = self.thalwegdict[-t]['polyline'][-2]
                if tright>0:
                    pright = self.thalwegdict[tright]['polyline'][1]
                else:
                    pright = self.thalwegdict[-tright]['polyline'][-2]
                # ileft and iright are the neighbour pixels where the thalwegs pass through
                ileft = orderedneighbours.index(pleft)
                iright = orderedneighbours.index(pright)
                #print('tleft, tright', t, tright, ihill)
                #print('ileft, iright', ileft, iright)
                # slopeneighbours is the list of pixels between the thalwegs
                slopeneighbours = []
                if ileft <= iright:
                    slopeneighbours = orderedneighbours[ileft:iright+1]
                else:
                    slopeneighbours = orderedneighbours[ileft:]+orderedneighbours[:iright+1]
                slopeneighbours = [v for v in slopeneighbours if self.terrain.isInside(v[0],v[1])]
                # the ridge in this hill must go through one of these pixels
                
                # take the steepest slope in pixels of slopeneighbours
                z = self.terrain.dtm[i, j]
                slope = [2*(self.terrain.dtm[v] - z)/(abs(v[0] - i) + abs(v[1] - j) + 1) for v in slopeneighbours]
                maxslope = max(slope)
                maxcount = slope.count(maxslope)
                point = None
                if maxcount > 1:
                    maxcandidates = [slopeneighbours[i] for i in range(len(slope)) if slope[i] == maxslope]
                    maxcandidates.sort(key = lambda x: df.order8.index((x[0]-i, x[1]-j)))
                    point = maxcandidates[-1]
                else:
                    maxpos = slope.index(maxslope)
                    point = slopeneighbours[maxpos]
                polylist = [(i,j), point]
                #print('create new ridge', ipt, t, tright, slopeneighbours[maxpos])

                # if the ridge overlaps a dangling thalweg, the side of the thalweg must be recorded
                if pleft == polylist[1] and -t in thalwegline:
                    divideside[ridgekey] = -1
                if pright == polylist[1] and -tright in thalwegline:
                    divideside[ridgekey] = 1
                    
                self.addNewRidge(ridgekey, ihill, ipt, polylist)
                ridgekey += 1

        for ir in divideside:
            self.ridgedict[ir]['startside'] = divideside[ir]

    def orderRidgesAroundNodes(self):
        """
        Orders the list of ridges around each node in a clockwise order 
        
        To be done: holes are not considered.
    
        Returns
        -------
        None.
    
        """
        for ipt, pt in self.nodedict.items():
            # -1 is the id of the virtual pit closing outside the domain
            ridgelist = pt['ridge']
            nr = len(ridgelist)
            if nr < 2:
                continue
            (i,j) = pt['ij']
            neighbours = [(i+di, j+dj) for (di,dj) in df.ldr8]
            # arrange the lines in the same order as the neighbours
            try:
                ridgelist.sort(key = lambda it: neighbours.index(self.ridgedict[abs(it)]['polyline'][df.getSecondPointPosition(it)]))
            except (IndexError, ValueError) as err:
                print('Exception raised in orderRidgesAroundNodes', err, ipt, pt, neighbours)
            # check if two ridges overlap at the node
            for i in range(nr):
                ir1 = ridgelist[i-1]
                ir2 = ridgelist[i]
                absir1 = abs(ir1)
                absir2 = abs(ir2)
                hill1 = self.ridgedict[absir1]['hill']
                hill2 = self.ridgedict[absir2]['hill']
                secondpoint = self.ridgedict[absir1]['polyline'][df.getSecondPointPosition(ir1)]
                if secondpoint == self.ridgedict[absir2]['polyline'][df.getSecondPointPosition(ir2)]:
                    thalweglist = pt['thalweg']
                    if hill1 == hill2:
                        for itt in thalweglist:
                            t = self.thalwegdict[abs(itt)]
                            if t['lefthill'] == hill1 and t['righthill'] == hill1 and secondpoint == t['polyline'][df.getSecondPointPosition(itt)]:
                                it = itt
                                break
                        try:
                            if ir1 > 0:
                                ts1 = self.ridgedict[absir1]['startside']
                            else:
                                ts1 = self.ridgedict[absir1]['endside']
                            if ir2 > 0:
                                ts2 = self.ridgedict[absir2]['startside']
                            else:
                                ts2 = self.ridgedict[absir2]['endside']
                        except (IndexError, ValueError, KeyError) as err:
                            print('Exception raised in orderRidgesAroundNodes', err)
                            print('if hill1 == hill2', ipt, it, ir1, ir2)
                        if ts1 == ts2:
                            print("Error at node", ipt, "ridges", ir1, "and", ir2, "on the same side")
                        # the one on the left should have a thalwegside of -1
                        # if not, we swap them
                        if (ts1 == 1 and it > 0) or (ts1 == -1 and it < 0):
                            ridgelist[i] = ir1
                            ridgelist[i-1] = ir2
                    else:
                        for it in thalweglist:
                            if it < 0:
                                t = self.thalwegdict[-it]
                                if t['polyline'][-2] != secondpoint:
                                    continue
                                lefthill = t['righthill']
                                righthill = t['lefthill']
                            else:
                                t = self.thalwegdict[it]
                                if t['polyline'][1] != secondpoint:
                                    continue
                                lefthill = t['lefthill']
                                righthill = t['righthill']
                            if hill2 == lefthill and hill1 == righthill:
                                ridgelist[i-1] = ir2
                                ridgelist[i] = ir1
    
    def computeThalwegDales(self):
        """
        Computes the dictionary of dales of the surface network. A dale is 
        formed by a series of ridges. The dale can contain some holes.
        Each dale is defined by a series of ridges forming the boundary and
        a series of holes formed each by a list of ridges. Ridges are oriented
        in the lists. The dale also contains a list of dangling ridges, ridges
        that do not form a loop.
        The function also adds a pointer to the left and right dale to ridges
        in ridgedict. For a dangling ridge, the left and right dales are the
        same.
    
        Returns
        -------
        None.
    
        """
        # initialise left and right dales in ridges
        for ir in self.ridgedict:
            r = self.ridgedict[ir]
            r['leftdale'] = None
            r['rightdale'] = None
    
        self.daledict = {}
    
        # compute a dale around each thalweg
        for it in self.thalwegdict:
            t = self.thalwegdict[it]
            if t['end'] == -1: # no dale for thalwegs ending outside
                t['dale'] = -1
                continue
            ipt = t['start'] # we start from the start node of the thalweg
            pt = self.nodedict[ipt]
    
            # we will start from the ridge on the left
            lefthill = t['lefthill']
            righthill = t['righthill']
            ridgelist = [ir for ir in pt['ridge'] if self.ridgedict[abs(ir)]['hill'] == lefthill]
            # if there is more than one ridge, we have to choose the closest one on the left
            ir = ridgelist[0] # take the one ridge in the list if there's only one
            lenridgelist = len(ridgelist)
            # if more than one ridge in the hill
            if lenridgelist > 1:
                (i,j) = pt['ij']
                # take the second point of each ridge
                secondpoints = [self.ridgedict[abs(jr)]['polyline'][df.getSecondPointPosition(jr)] for jr in ridgelist]
                thalwegpoint = t['polyline'][1]
                # if the thalweg overlaps a ridge
                if thalwegpoint in secondpoints:
                    # we take the overlapping ridge
                    k = secondpoints.index(thalwegpoint)
                    jr = ridgelist[k]
                    # if it is not a dangling thalweg, it is the closest we can get
                    if lefthill != righthill:
                        ir = jr
                    else:
                        # if it is a dangling thalweg, it is the same hill on both sides
                        # if the ridge starts at node ipt
                        if jr > 0:
                            r = self.ridgedict[jr]
                            if 'startside' in r: 
                                if r['startside'] == 1: # on the right of the thalweg
                                    ir = ridgelist[k-1] # take the previous one
                                else: # on the left
                                    ir = jr # take this one
                        # if the ridge ends at node ipt
                        if jr < 0:
                            r = self.ridgedict[-jr]
                            if 'endside' in r:
                                if r['endside'] == 1: # on the right of the thalweg
                                    ir = ridgelist[k-1] # take the previous one
                                else: # on the left
                                    ir = jr # take this one
                # if the thalweg is between two ridges
                else:
                    # get the coordinates of neighbouring pixels
                    neighbours = [(i+di, j+dj) for (di,dj) in df.ldr8]
                    jt = neighbours.index(thalwegpoint)
                    found = False
                    for k in range(lenridgelist): # lenridgelist = len(secondpoints)
                        ptr1 = secondpoints[k-1]
                        ptr2 = secondpoints[k]
                        if neighbours.index(ptr1) < jt and neighbours.index(ptr2) > jt:
                            # the talweg is between the two ridges
                            ir = ridgelist[k-1] # we take the first one
                            found = True
                            break
                    if not found:
                        ir = ridgelist[-1]
            
            # we have the first ridge of the dale, we can turn around
            ridgering, ridgeline = self.getRidgeRing(ipt, ir)
            # if there are several rings, the boundary is the biggest one        
            # the others are holes
            border = ridgering[0]
            holes = []
            arealist = []
            #print(it, ir, "There is a hole", ridgering, ridgeline)
            # we compute the area of each ring
            for ring in ridgering:
                pointlist = []
                for rr in ring:
                    if rr > 0:
                        pointlist += self.ridgedict[rr]['polyline'][:-1]
                    else:
                        pointlist += reversed(self.ridgedict[-rr]['polyline'][1:])
                crosslist = []
                q = pointlist[-1]
                for p in pointlist:
                    crosslist.append(p[0]*q[1]-p[1]*q[0])
                    q = p
                area = sum(crosslist)
                arealist.append(area)
            iborder = arealist.index(max(arealist))
            border = ridgering.pop(iborder)
            holes = ridgering
            
            area = sum(arealist)
            if area < 0:
                print('dale', it, "is negative")
            dalekey = it
            self.daledict[dalekey] = {'boundary': border, 
                                      'hole': holes,
                                      'dangling': ridgeline,
                                      'area': 0.5*area}
            t['dale'] = dalekey
            for rr in border:
                if rr > 0:
                    self.ridgedict[rr]['rightdale'] = dalekey
                else:
                    self.ridgedict[-rr]['leftdale'] = dalekey
            for r in holes:
                for rr in r:
                    if rr > 0:
                        self.ridgedict[rr]['rightdale'] = dalekey
                    else:
                        self.ridgedict[-rr]['leftdale'] = dalekey
            for rr in ridgeline:
                self.ridgedict[rr]['leftdale'] = dalekey
                self.ridgedict[rr]['rightdale'] = dalekey

    def accumulateFlow(self):
        """
        computes the flow accumulation at the mouth of each thalweg. The flow
        accumulation is defined by the area of all dales upstream of the mouth.
        If a thalweg has several defluents, the accumulation in each defluent
        is proportional to the slope.

        Returns
        -------
        None.

        """
        visited = {}
        for it in self.thalwegdict:
            t = self.thalwegdict[it]
            idale = t['dale']
            visited[it] = len(self.upstreamThalwegs(self.fromNode(it)))
            if idale != -1:
                t['accumulation'] = self.daledict[idale]['area']
            else:
                t['accumulation'] = 0
    
        streamlist = [self.downstreamThalwegs(ipt) for ipt in self.nodedict if self.isSpring(ipt)]
        thalweglist = [it for sublist in streamlist for it in sublist]
        for ist in thalweglist:
            stack = [ist]
            while stack:
                it = stack.pop()
                inode = self.toNode(it)
                downstream = self.downstreamThalwegs(inode)
                if downstream:
                    n = len(downstream)
                    slopelist = [min(0, self.computeStreamSlope(idt)) for idt in downstream]
                    if df.NOTIN in slopelist:
                        for i in range(n):
                            if slopelist[i] != df.NOTIN:
                                slopelist[i] = 0
                    totalslope = sum(slopelist)
                    accutot = self.thalwegdict[it]['accumulation']
                    accu = []
                    if totalslope == 0:
                        accu = [accutot/n]*n
                    else:
                        accu = [accutot*slopelist[i]/totalslope for i in range(n)]
                    for i in range(n):
                        idt = downstream[i]
                        self.thalwegdict[idt]['accumulation'] += accu[i]
                        visited[idt] -= 1
                        if visited[idt] == 0:
                            stack.append(idt)

    def computeDrainageBasins(self, thalweglist):
    	basins = []
    	for it in thalweglist:
            if self.toNode(it)>=0:
                basin = self.computeDrainageBasin(it)
                basins.append(basin)
    	return basins

    def computeDrainageBasin(self, ithalweg):
        t = self.thalwegdict[ithalweg]
        if t['dale'] < 1:
            return None
        # collect all the dales above the thalweg
        visited = {} # mark if a thalweg has been visited or not
        for it in self.thalwegdict:
            visited[it] = False # mark all thalwegs as unvisited
        dalelist = []
        stack = [ithalweg]
        while stack:
            it = stack.pop()
            if visited[it]:
                continue
            visited[it] = True
            dalelist.append(self.thalwegdict[it]['dale'])
            inode = self.fromNode(it)
            thalweglist = self.upstreamThalwegs(inode)
            stack += thalweglist
        # dalelist contains all the dales composing the drainage basin
        
        # we need to find the ridges on the border of the basin
        # we take the boundary of each dale
        boundarylist = [self.daledict[idale]['boundary'] for idale in dalelist]
        # each boundary is a list of ridges
        # we take all the holes in the dale, each hole is a list of rings
        holelist = [self.daledict[idale]['hole'] for idale in dalelist]
        # we turn the holes into a list of rings
        holelist = [iring for sublist in holelist for iring in sublist]
        # now we can turn everything into lists of ridges
        outerridgeset = {iridge for sublist in boundarylist for iridge in sublist}
        innerridgeset = {iridge for sublist in holelist for iridge in sublist}
        
        # remove all ridges of innerridgeset from outerridgeset
        # ridges should have opposite signs
        # all inner ridges should be removed unless there are some endorheic bassins
        ridgeset = {iridge for iridge in outerridgeset if -iridge not in innerridgeset}
        # remove from ridgelist all ridges that appear twice with different sign
        plusset = {iridge for iridge in ridgeset if iridge > 0}
        minusset = {iridge for iridge in ridgeset if iridge < 0}
        plusridgeset = {iridge for iridge in plusset if -iridge not in minusset}
        minusridgeset = {iridge for iridge in minusset if -iridge not in plusset}
        ridgeset = plusridgeset | minusridgeset
        
        # take the ridge on the left of ithalweg
        inode = self.toNode(ithalweg) # the ridge is connected to inode
        node = self.nodedict[inode]
        ridges = node['ridge']
        idale = t['dale']
        boundary = self.daledict[idale]['boundary']
        # the first ridge is both in boundary and in ridges with the same sign
        basin = [ir for ir in ridges if ir in boundary]
        if len(basin) > 1:
            print("problem finding ridge left of thalweg", ithalweg)
        iridge = basin[0]
        startnode = None
        endnode = None
        if iridge > 0:
            ridge = self.ridgedict[iridge]
            startnode = ridge['start']
            endnode = ridge['end']
        else:
            ridge = self.ridgedict[-iridge]
            startnode = ridge['end']
            endnode = ridge['start']
        currentnode = endnode
        while currentnode != startnode:
            ridgeset.remove(iridge)
            node = self.nodedict[currentnode]
            ridges = set(node['ridge']) & ridgeset
            if len(ridges) > 1:
                print("problem, two ridges at node", currentnode, ridges)
                index = node['ridge'].index(-iridge) + 1
                if index >= len(node['ridge']):
                    index = 0
                iridge = node['ridge'][index]
                if not iridge in ridges:
                    print("problem finding the next ridge", currentnode, iridge)
            else:
                iridge = ridges.pop()
            basin.append(iridge)
            if iridge > 0:
                ridge = self.ridgedict[iridge]
                currentnode = ridge['end']
            else:
                ridge = self.ridgedict[-iridge]
                currentnode = ridge['start']
        return basin

    def computeStrahlerOrderDownstream(self, idspring, accumulation):
        """
        Computation of the Strahler order starting from a spring and down to the outlet
        The Strahler order is assigned to both nodes and thalwegs.
        A thalweg has the same order as its from node
        For each node, we record the list of springs from which the streams flow
        We can then note if streams are coming from the same source, in which 
        case the order is not increased

        Parameters
        ----------
        idspring : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        # start from spring idspring
        stack = []
        order = 0
        self.nodedict[idspring]['order'] = order
        
        # take all streams flowing from idspring
        downstream = self.downstreamThalwegs(idspring)
        for it in downstream:
            # a triplet formed by the tonode of the thalweg, the thalweg id and the from node order
            if self.thalwegdict[it]['accumulation'] < accumulation:
                order = 0
            else:
                order = 1
            stack.append((self.toNode(it), it, order))
        
        # depth first search of all the nodes below the spring
        while stack:
            # we have a node, an upper stream and the order of the from node
            (inode, iupthalweg, order) = stack.pop()
            node = self.nodedict[inode]
            # if the spring is already in node source, that means we already 
            # went through this node from the same spring in another way
            if idspring in node['source']:
                self.thalwegdict[iupthalweg]['order'] = order
                # the node takes the highest order of the streams above
                # if the order has been modified, we go down to update other 
                # streams and nodes below
                if node['order'] < order:
                    node['order'] = order
                    downstream = self.downstreamThalwegs(inode)
                    for it in downstream:
                        if order == 0 and self.thalwegdict[it]['accumulation'] >= accumulation:
                            stack.append((self.toNode(it), it, 1))
                        else:
                            stack.append((self.toNode(it), it, order))
            else:
                # first time we go through this node from this spring
                node['source'].add(idspring)
                upstream = self.upstreamThalwegs(inode)
                upstream.remove(iupthalweg)
                self.thalwegdict[iupthalweg]['order'] = order
                # if the node order is higher, we stop there
                # if the order is equal, we increase the order and go down
                # if it's lower, assign the new order and keep going
                if upstream:
                    orders = [self.thalwegdict[k]['order'] for k in upstream]
                    oldorder = max(orders)
                    if order < oldorder:
                        continue # we stop going down, the stream reached a bigger stream
                    elif order == oldorder and order > 0:
                        order += 1
                node['order'] = order
                downstream = self.downstreamThalwegs(inode)
                for it in downstream:
                    if order == 0 and self.thalwegdict[it]['accumulation'] >= accumulation:
                        stack.append((self.toNode(it), it, 1))
                    else:
                        stack.append((self.toNode(it), it, order))
                
    def assignStrahlerOrder(self, accumulation = 0):
        """
        Compute the Strahler order for all streams in the network
        The order is computed starting from each spring

        Returns
        -------
        None.

        """
        # initialise all nodes with an order 0 and no spring
        for inode, node in self.nodedict.items():
            node['order'] = 0
            node['source'] = set()
    
        # set all thalweg orders to 0 by default 
        for it, t in self.thalwegdict.items():
            t['order'] = 0
        
        # take all nodes that are springs
        springlist = [key for key in self.nodedict if self.isSpring(key)]
        # we need to deal with the case where saddles are at the same height
        
        # go down the streams from the springs to assign the orders
        for inode in springlist:
            self.computeStrahlerOrderDownstream(inode, accumulation)

    
def cleanRidges(self):
    # delete ridges outside the basins
    visitednodes = set()
    ridgestodelete = []
    for ir in self.ridgedict:
        r = self.ridgedict[ir]
        if (not r['leftdale'] or r['leftdale'] == -1) and (not r['rightdale'] or r['rightdale'] ==-1):
            istart = r['start']
            iend = r['end']
            self.nodedict[istart]['ridge'].remove(ir)
            self.nodedict[iend]['ridge'].remove(-ir)
            visitednodes.add(istart)
            visitednodes.add(iend)
            ridgestodelete.append(ir)
    for ir in ridgestodelete:
        del self.ridgedict[ir]
    for inode in visitednodes:
        if not self.nodedict[inode]['ridge'] and not self.nodedict[inode]['thalweg']:
            del self.nodedict[inode]
    # delete dangling ridges
    # collapse ridge nodes

def mergeDales(self, inode, itup, itdown):
    idaleup = self.thalwegdict[itup]['dale']
    daleup = self.daledict[idaleup]
    boundaryup = daleup['boundary']
    idaledown = self.thalwegdict[itdown]['dale']
    if idaledown == -1:
        daledown = None
        boundarydown = []
        for ir in boundaryup:
            r = self.ridgedict[abs(ir)]
            if not r['leftdale'] or r['leftdale']==-1 or not r['rightdale'] or r['rightdale']==-1:
                boundarydown.append(-ir)
        if not boundarydown:
            noderidges = self.nodedict[inode]['ridge']
            for ir in noderidges:
                r = self.ridgedict[abs(ir)]
                if not r['leftdale'] or r['leftdale']==-1 or not r['rightdale'] or r['rightdale']==-1:
                    boundarydown.append(-ir)
               
    else:
        daledown = self.daledict[idaledown]
        boundarydown = daledown['boundary']
	# look for ridges both in daleup and daledown
    ridges = [ir for ir in boundaryup if -ir in boundarydown]
    ishole = False

    if ridges:
        # build the new boundary
        lenup = len(boundaryup)
        indexup = boundaryup.index(ridges[0])
        start = indexup
        while boundaryup[indexup] in ridges:
            indexup += 1
            if indexup >= lenup:
                indexup = 0
            if indexup == start:
                break
        boundaryup = boundaryup[indexup:] + boundaryup[0:indexup]
        boundaryup = [ir for ir in boundaryup if ir not in ridges]
        indexdown = boundarydown.index(-ridges[0])
        lendown = len(boundarydown)
        start = indexdown
        while -boundarydown[indexdown] in ridges:
            indexdown += 1
            if indexdown >= lendown:
                indexdown = 0
            if indexdown == start:
                break
        boundarydown = boundarydown[indexdown:] + boundarydown[0:indexdown]
        boundarydown = [ir for ir in boundarydown if -ir not in ridges]
        boundary = boundaryup + boundarydown
    else:
        if daledown:
            hole = daledown['hole']
            for h in hole:
                ridges = [ir for ir in h if -ir in boundaryup]
                if ridges:
                    #print('we have to deal with a hole', inode, ridges)
                    ishole = True
                    boundary = boundarydown
                    break
        if not ishole:
            noderidges = self.nodedict[inode]['ridge']
            bottomridge = [ir for ir in boundarydown if ir in noderidges or -ir in noderidges]
            topridge = [ir for ir in boundaryup if ir in noderidges or -ir in noderidges]
            if not bottomridge:
                print('no boundary intersection', itup, itdown)
                return False
            # build the new boundary
            if boundaryup[0]==topridge[0] and boundaryup[1]!= topridge[1]:
                topridge.reverse()
            if boundarydown[0]==bottomridge[0] and boundarydown[1]!= bottomridge[1]:
                bottomridge.reverse()
            indexup = boundaryup.index(topridge[1])
            indexdown = boundarydown.index(bottomridge[1])
            boundaryup = boundaryup[indexup:] + boundaryup[0:indexup]
            #boundarydown = boundarydown[indexdown:] + boundarydown[0:indexdown]
                
            #boundary = boundaryup + boundarydown
            boundary = boundarydown[0:indexdown] + boundaryup + boundarydown[indexdown:]
        
    # modify daledown
    if daledown:
        daledown['boundary'] = boundary
        daledown['area'] += daleup['area']
    # correct side hill of ridges in boundaryup
    if not ishole:
        for ir in boundaryup:
            if ir > 0:
                self.ridgedict[ir]['rightdale'] = idaledown
            else:
                self.ridgedict[-ir]['leftdale'] = idaledown
    # delete ridges and modify nodes at their ends
    for ir in ridges:
        absir = abs(ir)
        r = self.ridgedict[absir]
        startnode = r['start']
        endnode = r['end']
        del self.ridgedict[absir]
        self.nodedict[startnode]['ridge'].remove(absir)
        if startnode!=inode and not self.nodedict[startnode]['thalweg'] and not self.nodedict[startnode]['ridge']:
            del self.nodedict[startnode]
        self.nodedict[endnode]['ridge'].remove(-absir)
        if endnode!=inode and not self.nodedict[endnode]['thalweg'] and not self.nodedict[endnode]['ridge']:
            del self.nodedict[endnode]
    # delete upstream dale
    del self.daledict[idaleup]
    return True

def collapseThalwegNode(self, inode):
    # removing nodes may remove puddles
    # either all puddles are deleted 
    # or we look to update only those modified by the collapse
    
    downstream = self.downstreamThalwegs(inode)
    upstream = self.upstreamThalwegs(inode)
    if len(downstream)!=1 or len(upstream)!=1:
    	return
    itdown = downstream[0]
    if self.toNode(itdown) == -1:
        return
    itup = upstream[0]
    # get the two dales
    if mergeDales(self, inode, itup, itdown):
        # modify tdown and start node
        tdown = self.thalwegdict[itdown]
        tup = self.thalwegdict[itup]
        if tdown['flowdirection']:
            if tup['flowdirection']:
                polyline = tup['polyline'][:-1]
                istart = tup['start']
                startnode = self.nodedict[istart]
                position = startnode['thalweg'].index(itup)
            else:
                polyline = tup['polyline'][-1:0:-1]
                istart = tup['end']
                startnode = self.nodedict[istart]
                position = startnode['thalweg'].index(-itup)
            startnode['thalweg'][position] = itdown
            tdown['polyline'] = polyline + tdown['polyline']
            tdown['start'] = istart
        else:
            if tup['flowdirection']:
                polyline = tup['polyline'][-2::-1]
                iend = tup['start']
                endnode = self.nodedict[iend]
                position = endnode['thalweg'].index(itup)
            else:
                polyline = tup['polyline'][1:]
                iend = tup['end']
                endnode = self.nodedict[iend]
                position = endnode['thalweg'].index(-itup)
            endnode['thalweg'][position] = -itdown
            tdown['polyline'] = tdown['polyline'] + polyline
            tdown['end'] = iend
        # delete inode
        if self.nodedict[inode]['ridge']:
            self.nodedict[inode]['thalweg'] = []
        else:
            del self.nodedict[inode]
        # delete upstream thalweg
        del self.thalwegdict[itup]
	# check for dangling ridges connected to inode (end node should be of valence 1)

def collapseAllThalwegNodes(self):
    nodestack = []
    springlist = [i for i in self.nodedict if self.isSpring(i)]
    for inode in springlist:
        downstream = self.downstreamThalwegs(inode)
        for it in downstream:
            i = self.toNode(it)
            nodestack.append(i)
    while nodestack:
        inode = nodestack.pop()
        downstream = self.downstreamThalwegs(inode)
        collapseThalwegNode(self, inode)
        if downstream:
            for it in downstream:
                i = self.toNode(it)
                if i >= 0:
                    nodestack.append(i)

def pruneThalwegs(self, threshold):
    # pruning thalwegs makes hills no longer valid
    # they should be all removed
    
    # start from the springs
    springlist = [inode for inode in self.nodedict if self.isSpring(inode)]
    thalwegstack = [it for inode in springlist for it in self.downstreamThalwegs(inode)]
    while thalwegstack:
        #inode = springlist.pop()
        it = thalwegstack.pop()
        if self.thalwegdict[it]['accumulation'] < threshold:
            # delete the thalweg
            fromnode = self.fromNode(it)
            tonode = self.toNode(it)
            downthalweglist = self.downstreamThalwegs(tonode)
            # if we have a df.SPRING, the network has a single flow
            # there is either one downstream or none
            #print("fnode", fromnode, "tnode", tonode, "thalweg", it, downthalweglist)
            if len(downthalweglist) == 0:
                self.nodedict[fromnode]['thalweg'].remove(it)
                self.nodedict[tonode]['thalweg'].remove(-it)
                del self.thalwegdict[it]
            if len(downthalweglist) == 1:
#            else:
                downthalweg = downthalweglist[0]
                mergeDales(self, tonode, it, downthalweg)
                # disconnect the thalweg from its from node and to node
                if self.thalwegdict[it]['flowdirection']:
                    self.nodedict[fromnode]['thalweg'].remove(it)
                    self.nodedict[tonode]['thalweg'].remove(-it)
                else:
                    self.nodedict[fromnode]['thalweg'].remove(-it)
                    self.nodedict[tonode]['thalweg'].remove(it)
                # delete the thalweg
                del self.thalwegdict[it]
                if it in self.daledict:
                    print(it, downthalweglist, 'thalweg erased but not dale')
                upthalweglist = self.upstreamThalwegs(tonode)
                if not upthalweglist:
                    thalwegstack.append(downthalweg)
           # if all thalwegs and ridges are deleted, delete the node
            if not self.nodedict[fromnode]['thalweg'] and not self.nodedict[fromnode]['ridge']:
                del self.nodedict[fromnode]
#           nodestodelete.append(fromnode)
#    for inode in nodestodelete:
#        del self.nodedict[inode]
            
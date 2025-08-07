# coding=utf-8

#import time

#from qgis.gui import *
#from PyQt5.QtGui import *
#from PyQt5.QtCore import *

#import shapely.geometry

#from deffunction import *
from deffunction import PIT, PEAK, SADDLE

class BilinearSurfaceNetwork:
    # a class describing a surface network composed of
    # nodedict: a dictionary of critical points in the network
    # thalwegdict: a dictionary of thalwegs connecting at critical points

    # constructor building an empty network
    def __init__(self):
        self.nodedict = {}
        self.nodeidx = {}
        self.thalwegdict = {}
        self.ridgedict = {}
        self.nodekey = 0
        self.ridgekey = 1
        self.thalwegkey = 1
    
    # constructor building the network from a terrain
    def buildFromTerrain(self, terrain):
        self.nodedict = {}
        self.thalwegdict = {}
        self.ridgedict = {}
        self.terrain = terrain
        
        print('Saddle computation')
        saddlenodelist, saddleedgelist, saddlecelllist = self.terrain.computeBilinearSaddles()
        print(len(saddlenodelist), len(saddleedgelist), len(saddlecelllist))
        self.mergeSaddles(saddlenodelist, saddleedgelist, saddlecelllist)
        print('Pit and peak computation')
        self.computePits()
        self.computePeaks()
        print('Initialise critical lines')
        #self.initialiseCriticalLines()
        print('March along thalwegs')
        #self.marchThalwegs()
        print('March along ridges')
#        self.marchRidges()
        
#        print('we order thalwegs around nodes in clockwise direction')
#        self.orderThalwegsAroundNodes()
#        print('we flip the diagonals towards the highest cell point')
#        terrain.saddleAndThalwegAwareDiagonalisation()
#        print('we compute peaks')
#        print('we compute the ridges initiated at each saddle')
#        self.createRidges()
        
    def mergeSaddles(self, saddlenodelist, saddleedgelist, saddlecelllist):
        """
        Create the saddle dictionary from two lists of saddle.

        Parameters
        ----------
        saddlenodelist : coordinates of saddles located on grid nodes
        saddleedgelist : coordinates of saddles located on cell edges
        saddlecelllist : coordinates of saddles located in cells

        Returns
        -------
        None.

        """
        pixelclass = self.terrain.pixelclass
        
        for s in saddlenodelist:
            pixelclass[s[0],s[1]] = SADDLE
            self.nodedict[self.nodekey] = {
                    "ij": s,
                    "z": self.terrain.dtm[s[0],s[1]],
                    "thalweg": [],
                    "ridge": [],
                    "type": SADDLE,
                    "position": "node"
                    }
            self.nodekey += 1
        
        for s in saddleedgelist:
            self.nodedict[self.nodekey] = {
                    "ij": s,
                    "z": self.terrain.getBilinearHeight(s[0],s[1]),
                    "thalweg": [],
                    "ridge": [],
                    "type": SADDLE,
                    "position": "edge"
                    }
            self.nodekey += 1
        
        for s in saddlecelllist:
            self.nodedict[self.nodekey] = {
                    "ij": s,
                    "z": self.terrain.getBilinearHeight(s[0],s[1]),
                    "thalweg": [],
                    "ridge": [],
                    "type": SADDLE,
                    "position": "cell"}
            self.nodekey += 1
            
    # computation of pits from bilenear terrain
    def computePits(self):
        # matrix dimensions
        pixelclass = self.terrain.pixelclass

        pitlist = self.terrain.computeBilinearPits()
        # we now add pits to the node list
        for p in pitlist:
            (i,j) = p
            pixelclass[i,j] = PIT
            self.nodedict[self.nodekey] = {
                'ij': (i,j),
                'z': self.terrain.dtm[i,j],
                'ridge': [],
                'thalweg': [],
                'type': PIT
            }
            self.nodeidx[p] = self.nodekey # add the pit to index
            self.nodekey += 1

        # add the virtual pit
        self.nodedict[-1] = {
            'ij' : [],
            'thalweg' : [], 
            'ridge' : [],
            'type' : PIT
        }
        

    # computation of peaks from bilinear terrain
    def computePeaks(self):
        # matrix dimensions
        pixelclass = self.terrain.pixelclass

        peaklist = self.terrain.computeBilinearPeaks()
        # we now add peaks to the node list
        for p in peaklist:
            (i,j) = p
            pixelclass[i,j] = PEAK
            self.nodedict[self.nodekey] = {
                'ij': (i,j),
                'z': self.terrain.dtm[i,j],
                'ridge': [],
                'thalweg': [],
                'type': PEAK
            }
            self.nodeidx[p] = self.nodekey # add the peak to index
            self.nodekey += 1

    # initiate critical lines from each saddle
    # there are exactly two ridges and two thalwegs for each saddle
    def initialiseCriticalLines(self):
        """
        Compute first segments of thalwegs and ridges starting from a saddle.
        
        Computation depends of the type of saddle.
        For node saddles, segments are alined with four edges.
        For edge saddles, two segments are along one edge.
        For node saddles, four segments are at 45 degrees

        Returns
        -------
        None.

        """
        # no thalwegkey 0 because key sign indicates direction
        self.thalwegkey = 1
        self.ridgekey = 1
        
        saddlelist = [i for i in self.nodedict if self.nodedict[i]['type'] == SADDLE]
        for ipt in saddlelist:
            pt = self.nodedict[ipt]
            # three cases to start with: 
            # the saddle is on a node, along an edge or inside a cell
            plist = [None] * 4
            if pt['position'] == 'node':
                i, j = pt['ij']
                # a critical line along each edge
                if i >= 1:
                    # along edge [-1, 0]
                    l = [0, self.terrain.zeros[i-1,j-1][0]]
                    if j < self.terrain.n - 1:
                        l.append(self.terrain.zeros[i-1,j][0])
                    ii = max(l)
                    plist[0] = (i-1+ii, j)
                    # along edge [0, 1]
                    l = [1]
                    if j < self.terrain.n - 1:
                        if self.terrain.zeros[i-1,j][1] > 0:
                            l.append(self.terrain.zeros[i-1,j][1])
                        if i < self.terrain.m -1 and self.terrain.zeros[i,j][1] > 0:
                            l.append(self.terrain.zeros[i,j][1])
                    jj = min(l)
                    plist[2] = (i, j+jj)
                else:
                    plist[0] = (-1, j)
                    jj = 1
                    if j < self.terrain.n - 1 and self.terrain.zeros[i,j][1] > 0:
                        jj = min((1, self.terrain.zeros[i,j][1]))
                    plist[2] = (0, j+jj)
                
                if j >= 1:
                    # along edge [1, 0]
                    l = [1]
                    if i < self.terrain.m - 1:
                        if j < self.terrain.n - 1 and self.terrain.zeros[i,j][0] > 0:
                            l.append(self.terrain.zeros[i,j][0])
                        if self.terrain.zeros[i,j-1][0] > 0:
                            l.append(self.terrain.zeros[i,j-1][0])
                    ii = min(l)
                    plist[1] = (i+ii, j)
                    # along edge [0, -1]
                    l = [0, self.terrain.zeros[i-1,j-1][1]]
                    if i < self.terrain.m - 1:
                        l.append(self.terrain.zeros[i,j-1][1])
                    jj = max(l)
                    plist[3] = (i, j-1+jj)
                else:
                    ii = 1
                    if i < self.terrain.m - 1 and self.terrain.zeros[i,j][0] > 0:
                        ii = min((1, self.terrain.zeros[i,j][0]))
                    plist[1] = (i + ii, 0)
                    plist[3] = (i, -1)
                
            if pt['position'] == "edge":
                ii, jj = pt['ij']
                i = int(ii)
                j = int(jj)
                i0, j0 = self.terrain.zeros[i,j]
                # need to check if i=m-1 and if a zero in the adjacent cell
                if i == ii:
                    plist[0] = (i, j)
                    #plist[1] = along a diagonal
                    #plist[2] = along the other diagonal
                    plist[3] = (i, j+1)
                if i+1 == ii:
                    plist[0] = (i+1, j+1)
                    #plist[1] = along a diagonal
                    #plist[2] = along the other diagonal
                    plist[3] = (i+1, j)
                # do the same thing for j==jj and j+1==j
            
            if pt['position'] == 'cell':
                # initiate the four critical lines
                # they are segments oriented along diagonal and intersecting 
                # borders of the cell
                ii, jj = pt['ij']
                i = int(ii)
                j = int(jj)
                i0, j0 = self.terrain.zeros[i, j]
                c1 = -i0 + j0
                c2 = -i0 - j0
                if i0 > j0:
                    plist[0] = (1, 1+c1)
                    plist[1] = (-c1, 0)
                else:
                    plist[0] = (0, c1)
                    plist[1] = (1-c1, 1)
                if i0 > 1-j0:
                    plist[2] = (1, -1-c2)
                    plist[3] = (-1-c2, 1)
                else:
                    plist[2] = (0, -c2)
                    plist[3] = (-c2, 0)
                
                plist = [(i + p[0], j + p[1]) for p in plist]
                
            # we’ll put the ridges first
            ii, jj = plist[0]
            z = self.terrain.getBilinearHeight(ii, jj)
            if z <= pt['z']:
                plist = plist[2:]+plist[0:2]
                
            # create the two thalwegs and the two ridges
            for p in plist[0:2]:
                ii, jj = p
                z = self.terrain.getBilinearHeight(ii, jj)
                polylist = [pt['ij'], (ii, jj)]
                self.ridgedict[self.ridgekey] = {
                'start' : ipt,
                'polyline' : polylist,
                'end' : -1,
                }
                pt['ridge'].append(self.ridgekey)
                self.ridgekey +=1

            for p in plist[2:]:
                ii, jj = p
                z = self.terrain.getBilinearHeight(ii, jj)
                polylist = [pt['ij'], (ii, jj)]
                self.thalwegdict[self.thalwegkey] = {
                'start' : ipt,
                'polyline' : polylist,
                'end' : -1,
                }
                pt['thalweg'].append(self.thalwegkey)
                self.thalwegkey +=1

    def reachedPit(self, ii, jj):
        if not self.terrain.isInSubPixel(ii, jj):
            return True
        i = int(ii)
        j = int(jj)
        if i == ii and j == jj:
            return self.terrain.isPit(i, j)
        return False
        
    def reachedPeak(self, ii, jj):
        if not self.terrain.isInSubPixel(ii, jj):
            return False
        i = int(ii)
        j = int(jj)
        if i == ii and j == jj:
            return self.terrain.isPeak(i, j)
        return False
        
    def marchThalwegs(self):
        # start with the thalwegs
        for it in self.thalwegdict:
#            if it != 50:
#                continue
            t = self.thalwegdict[it]
            polylist = t['polyline']
            ij = polylist[-1]
            ii = ij[0]
            jj = ij[1]
#            print('thalweg', it)
            counter = 0
            while not self.reachedPit(ii, jj):
                i = int(ii)
                j = int(jj)
#                print('in while', ii, jj)
                # check if the point is on an edge or on a node
                # the point should not be in a cell
                # we have to check the special case where we reach an existing saddle
                # and the case where two thalwegs join
                
                # if the point is on a node
                if i == ii and j == jj:
#                    print('computeNodeDownSlope')
                    # we take the cell containing the steepest slope downward
                    (slopecell, position) = self.terrain.computeNodeDownSlope(i, j)
                    
                    # now, we trace the next element
#                    print('slopecell', slopecell, 'position', position, ii, jj)
                    if position == 'edge':
                        (ii,jj) = self.terrain.getNextZeroAlongEdge((i,j), slopecell)
                    else:
                        (ii, jj) = self.terrain.traceDownGradient((i,j), slopecell)
#                        print('after traceDownGradient', it, ii, jj)
#                        break
                    polylist.append((ii,jj))
                else:
                # if the point is on an edge
                # we need to check on which edge we are (along i or j)
                    if (i == ii) or (j == jj):
#                        print('computeEdgeDownSlope')
                        downslope, position = self.terrain.computeEdgeDownSlope(ii, jj)
#                        print('downslope', downslope, 'position', position, ii, jj)
                        if position == 'edge':
                            (ii, jj) = downslope
                        else:
                            (ii, jj) = self.terrain.traceDownGradient((ii,jj), downslope)
#                            print('after traceDownGradient', it, ii, jj)
#                            break
                        polylist.append((ii, jj))
                    else:
                        print("We're neither on an edge nor at a node")
                        print(it, ii, jj)
                        break
                counter += 1
                ###########################################################
                if counter == 1000:
                    print('counter max', it)
                    break
                
            if not self.terrain.isInSubPixel(ii, jj):
                self.nodedict[-1]['thalweg'].append(it)
            elif self.reachedPit(ii, jj):
                inode = self.nodeidx[(ii,jj)]
                self.nodedict[inode]['thalweg'].append(it)
                t['end'] = inode

    def marchRidges(self):
        for it in self.ridgedict:
#            if it != 5:
#                continue
            t = self.ridgedict[it]
            polylist = t['polyline']
            ij = polylist[-1]
            ii = ij[0]
            jj = ij[1]
            print('ridge', it, t)
            counter = 0
            while not self.reachedPeak(ii, jj):
                i = int(ii)
                j = int(jj)
#                print('in while', ii, jj)
                # check if the point is on an edge or on a node
                # the point should not be in a cell
                # we have to check the special case where we reach an existing saddle
                # and the case where two ridges join
                
                # if the point is on a node
                if i == ii and j == jj:
#                    print('computeNodeUpSlope')
                    # we take the cell containing the steepest slope downward
                    (slopecell, position) = self.terrain.computeNodeUpSlope(i, j)
                    
                    # now, we trace the next element
#                    print('slopecell', slopecell, 'position', position, ii, jj)
                    if position == 'edge':
                        (ii,jj) = self.terrain.getNextZeroAlongEdge((i,j), slopecell)
                    else:
                        (ii, jj) = self.terrain.traceUpGradient((i,j), slopecell)
#                        print('after traceUpGradient', it, ii, jj)
#                        break
                    polylist.append((ii,jj))
                else:
                # if the point is on an edge
                # we need to check on which edge we are (along i or j)
                    if (i == ii) or (j == jj):
#                        print('computeEdgeUpSlope')
                        upslope, position = self.terrain.computeEdgeUpSlope(ii, jj)
#                        print(it, 'upslope', upslope, 'position', position, ii, jj)
                        if position == 'edge':
                            (ii, jj) = upslope
                        else:
                            (ii, jj) = self.terrain.traceUpGradient((ii,jj), upslope)
#                            print('after traceUpGradient', it, ii, jj)
#                            break
                        polylist.append((ii, jj))
                    else:
                        print("We're neither on an edge nor at a node")
                        print(it, ii, jj)
                        break
                counter += 1
                if counter == 1000:
                    print('counter max', it)
                    break
                
            if self.reachedPeak(ii, jj):
                inode = self.nodeidx[(ii,jj)]
                self.nodedict[inode]['ridge'].append(it)
                t['end'] = inode


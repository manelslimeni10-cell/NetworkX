# coding=utf-8
#from math import *
#from pylab import *

#from qgis.core import *
#from PyQt5.QtCore import *

from deffunction import *
from iomodule import readRasterDTM

class BilinearTerrain:
    # class describing a terrain defined by:
    # m, n: number of rows and columns of the terrain
    # x_size, y_size: raster resolution
    # upper_left_x, upper_left_y: coordinates of top left corner
    # dtm: an mxn array of elevations
    # pixelclass: an mxn array with a morphometric class for each pixel
    # neighbour: an mxn array with the list of neighbours of each pixel
    # diag: an m-1xn-1 array storing the orientation of each diagonal

    # constructor loading a raster from a file
    def __init__(self, chemin):
        readRasterDTM(chemin, self)
        print(self.m, 'rows', self.n, 'columns')
        print('nodata =', self.nodata)
        outside = False
        self.pixelclass = ones((self.m, self.n))
        for i in range(self.m):
            for j in range(self.n):
                if self.dtm[i, j] > self.nodata:  # if the pixel is not nodata, copy it in A
                    self.pixelclass[i, j] = SLOPE
                else:
                    self.pixelclass[i, j] = NOTIN
                    outside = True


        # if there are no pixel outside, the boundary is the border of the raster
        if not outside:
            self.boundary = [(i, -1) for i in range(-1, self.m)] + [(self.m, j) for j in range(-1, self.n)] \
                          + [(i, self.n) for i in range(self.m, -1, -1)] + [(-1, j) for j in range(self.n, -1, -1)]
            self.inbound = [(i, 0) for i in range(0, self.m)] + [(self.m - 1, j) for j in range(0, self.n)] \
                         + [(i, self.n - 1) for i in range(self.m - 1, 0, -1)] + [(0, j) for j in range(self.n - 1, 0, -1)]
        else:
            self.boundary, self.inbound = self.detectBoundary()
        
        # initialises an array containing values zeroing each gradient composant.
        # for a mxn grid, we have (m-1)(n-1) cells
        self.zeros = zeros((self.m-1, self.n-1), object)
        self.computeGradientZeros()

    # function returning the height of a point
    # this function is there to be called as a key
    def getHeight(self, ij):
        return self.dtm[ij]

    # transform raster index into point coordinates
    def fromIndexToCoordinates(self, i, j):
        x = j * self.x_size + self.upper_left_x + self.x_size / 2
        y = i * self.y_size + self.upper_left_y + self.y_size / 2
        return x, y

    # transform raster point coordinates into index
    def fromCoordinatesToIndex(self, x, y):
        j = (x - self.upper_left_x) / self.x_size - 0.5
        i = (y - self.upper_left_y) / self.y_size - 0.5
        return int(i), int(j)

    # check if a point is inside or outside the terrain
    def isInside(self, i, j):
        return self.isInDomain(i, j) and self.pixelclass[i, j] > OUT

    def isInSubPixel(self, i, j):
        return self.isInSubPixelDomain(i, j) and self.pixelclass[int(i), int(j)] > OUT

    def isInDomain(self, i, j):
        return (i >= 0) and (i < self.m) and (j >= 0) and (j < self.n)

    def isInSubPixelDomain(self, i, j):
        return (i >= 0) and (i <= self.m - 1) and (j >= 0) and (j <= self.n - 1)

    # define the boundary line surrounding the terrain
    # we need both an outer boundary and an inner boundary for sorting thalwegs
    def detectBoundary(self):
        # computation of the outter boundary
        instart, jnstart = (0, 0)
        while self.pixelclass[instart, jnstart] == NOTIN:
            self.pixelclass[instart, jnstart] = OUT
            instart += 1
            if instart == self.m:
                instart = 0
                jnstart += 1
        # instart,jnstart is the first pixel inside the terrain
        istart = instart - 1
        jstart = jnstart
        invldr = ((1, 0), (0, 1), (-1, 0), (0, -1))
        ldr = ldr4
        boundary = self.walkBoundary(istart, jstart, invldr)
        boundary.reverse()  # because we turn in the opposite direction around the global virtual pit

        # fill all outter pixels
        outstack = boundary[:]
        while outstack:
            (i, j) = outstack.pop()
            if self.isInDomain(i, j) and self.pixelclass[i, j] == NOTIN:
                self.pixelclass[i, j] = OUT
                pxlaround = [(i + di, j + dj) for (di, dj) in ldr4]
                outstack.extend(pxlaround)
        # all pixels in holes are considered inside
        for i in range(self.m):
            for j in range(self.n):
                if self.pixelclass[i, j] == NOTIN:
                    self.pixelclass[i, j] = SLOPE

        # computation of the inner boundary
        # istart,jstart is the first pixel inside the terrain
        istart = instart
        jstart = jnstart
        inbound = self.walkInbound(istart, jstart, ldr)
        inbound.reverse()

        return boundary, inbound

    #
    def walkBoundary(self, istart, jstart, ldr):
        g = deque(ldr)
        boundary = []
        i = istart
        j = jstart
        b = False
        #counter = 0
        # istart, jstart is outside the terrain
        while not b:
            boundary.append((i, j))
            #        if (i>=0) and (i<self.m) and (j>=0) and (j<self.n):
            #            self.pixelclass[i,j] = OUT
            pxlaround = [(i + di, j + dj) for (di, dj) in g]
            #            if (i,j) == (1284,524):
            #                print(counter, pxlaround)
            #                break
            nexti = 4
            for ipxl, pxl in enumerate(pxlaround):
                if not self.isInside(pxl[0], pxl[1]):
                    nexti = ipxl
                    break
            if nexti == 4:
                break
            #            print(i,j, pxlaround, nexti)
            (i, j) = pxlaround[nexti]
            g.rotate(-nexti + 1)
            b = ((i, j) == (istart, jstart))
        return boundary

    def walkInbound(self, istart, jstart, ldr):
        inbound = []
        g = deque(ldr)
        i = istart
        j = jstart
        b = False
        # istart, jstart is now outside the terrain
        while not b:
            inbound.append((i, j))
            pxlaround = [(i + di, j + dj) for (di, dj) in g]
            #        print('pxl', i, j, self.pixelclass[i,j], 'neighb', pxlaround)
            nexti = 4
            for ipxl, pxl in enumerate(pxlaround[:-1]):
                if self.isInside(pxl[0], pxl[1]):
                    nexti = ipxl
                    break
            if nexti == 4:
                break
            (i, j) = pxlaround[nexti]
            g.rotate(-nexti + 1)
            b = ((i, j) == (istart, jstart))
        return inbound

    # get all neighbour points according to ldr
    def getAllNeighbourHeights(self, i, j, ldr=ldr4):
        l = len(ldr)
        v = [0] * l
        for k in range(l):
            dr = ldr[k]
            ik = i + dr[0]
            jk = j + dr[1]
            if self.isInside(ik, jk):
                #            if ((ik>=0) and (ik<self.m) and (jk>=0) and (jk<self.n)):
                v[k] = self.dtm[ik, jk]
            else:
                v[k] = self.nodata
        return v

    ###################### below are functions required for bilinear surface computation
    
    # compute the height of z(ii,jj) by bilinear interpolation
    def getBilinearHeight(self, ii, jj):
        if not self.isInSubPixel(ii, jj):
            return self.nodata
        i = int(ii)
        j = int(jj)
        di = ii - i
        dj = jj - j
        dzi = 0
        dzi1 = 0
        
        if j == self.n - 1:
            dzi = self.dtm[i, j]
            if i == self.m - 1:
                z = dzi
                return z
            dzi1 = self.dtm[i + 1, j]
        else:
            dzi = (1 - dj) * self.dtm[i, j] + dj * self.dtm[i, j + 1]
            if i == self.m - 1:
                z = dzi
                return z
            dzi1 = (1 - dj) * self.dtm[i + 1, j] + dj * self.dtm[i + 1, j + 1]
        z = (1 - di) * dzi + di * dzi1
        return z

    def computeNodeSlopes(self, i, j):
        z = self.dtm[i, j] # height of node (i,j)
        # calculate gradient at node in four cells instead
        v = self.getAllNeighbourHeights(i, j) # heights of four neighbours
        v = [vk - z for vk in v] # height difference with (i,j)
        # v stores signed slope along edge, w stores square slope along diagonal
        w = [v[k]*v[k] + v[k-1]*v[k-1] for k in range(4)]
        return v, w
    
    def computeNodeUpSlope(self, i, j):
        v, w = self.computeNodeSlopes(i, j)
        # check if some slopes are negative
        for k in range(4):
            if v[k] < 0: # set negative slope to 0 so that they cannot be max
                v[k] = 0
                w[k] = 0
                w[k-1] = 0
            else:
                v[k] = v[k]*v[k]
        # take the max slope
        maxedgeslope = max(v)
        maxcellslope = max(w)
        if maxcellslope > maxedgeslope:
            d = w.index(maxcellslope)
            celllist = [(i-1,j), (i,j), (i,j-1), (i-1, j-1)]
            cd = celllist[d]
            if self.isInside(cd[0], cd[1]):
                return cd, 'cell'
        d = v.index(maxedgeslope)
        return ldr4[d], 'edge'

    def computeNodeDownSlope(self, i, j):
        v, w = self.computeNodeSlopes(i, j)
        # check special case where no slope is negative
        mn = min(v)
#        print("computeNodeDownSlope", v, w)
        if mn >= 0: # case to be considered: if two slopes are 0
            v = [v[0],v[3],v[1],v[2]]
            d = v.index(mn)
            return order4[d], 'edge'
        for k in range(4):
            if v[k] > 0:
                v[k] = 0
                w[k] = 0
                w[k-1] = 0
            else:
                v[k] = v[k]*v[k]
        # deal with a case where v[k]=0 and w[k]!=0
        for k in range(4):
            if v[k] == 0 and v[k-1] ==0:
                w[k] = 0
        # take the max slope
        maxedgeslope = max(v)
        maxcellslope = max(w)
        # if max slope is through the cell
        if maxcellslope > maxedgeslope:
            d = w.index(maxcellslope)
            celllist = [(i-1,j), (i,j), (i,j-1), (i-1, j-1)]
            cd = celllist[d]
#            print("computeNodeDownSlope cd=", cd)
            # special case where the point is exactly on a ridge
            if v[d] == v[d-3]:
                saddle = self.zeros[cd[0], cd[1]]
                if saddle[0] > 0 and saddle[1] > 0:
                # check fourth corner of the cell cd
#                corner = [(i-1,j+1), (i+1,j+1), (i+1,j-1), (i-1, j-1)]
#                co = corner[d]
#                if self.dtm[co[0], co[1]] - self.dtm[i,j] > v[d]:
                    print('Problem at ', i, j)
                    return ldr4[d], 'edge'
            if self.isInside(cd[0], cd[1]):
                return cd, 'cell'
        d = v.index(maxedgeslope)
        return ldr4[d], 'edge'

    def computeEdgeUpSlope(self, ii, jj):
        # we need to check the gradient in each neighbouring cell
        # and the slope along each edge
        i = int(ii)
        j = int(jj)
        position = 'cell'
        upslope = (0,0)
        if (i == ii):
            gradj = self.dtm[i,j+1] - self.dtm[i,j]
            # compute the gradient in cell (i - 1, j) with ii = 1
            gradi1 = 0
            if i > 0:
                d = self.dtm[i-1,j]-self.dtm[i,j]-self.dtm[i-1,j+1]+self.dtm[i,j+1]
                gradi1 = d*(jj-j) - self.dtm[i-1,j] + self.dtm[i,j]
            if abs(gradi1) < epsilon:
                gradi1 = 0
            
            # compute the gradient in cell (i, j) with ii = 0
            gradi2 = 0
            if i < self.m - 1:
                d = self.dtm[i,j]-self.dtm[i+1,j]-self.dtm[i,j+1]+self.dtm[i+1,j+1]
                gradi2 = d*(jj-j) - self.dtm[i,j] + self.dtm[i+1,j]
            if abs(gradi2) < epsilon:
                gradi2 = 0
#            print(gradi1, gradi2, gradj)

            # if both gradi are of the same sign, we have a transition
            # if positive, upslope is towards cell (i, j)
            if gradi1 >= 0 and gradi2 > 0:
                upslope = (i, j)
            # if negative, upslope is towards cell (i-1, j)
            elif gradi1 < 0 and gradi2 <= 0:
                upslope = (i-1, j)
            
            # if both are of opposite sign with grad1 < 0, we are in a thalweg
            elif gradi1 < 0 or gradi2 > 0:
                if gradi1 < -gradi2:
                    upslope = (i-1, j)
                else:
                    upslope = (i, j)
            # last case: we are on a ridge
            else:
                # we look at how far the line should go along the edge
                j1 = -1
                j2 = -1
                if i > 0:
                    j1 = self.zeros[i-1,j][1] + j
                if i < self.m - 1:
                    j2 = self.zeros[i,j][1] + j
                nextj = 0
                if (gradj < 0): # go up towards (i, j)
                    # we go to the next zero that is smaller than jj
                    nextj = j
                    if j1 > nextj and j1 < jj:
                        nextj = j1
                    if j2 > nextj and j2 < jj:
                        nextj = j2
                else:
                    nextj = j + 1
                    if j1 > jj:
                        nextj = j1
                    if j2 > jj and j2 < nextj:
                        nextj = j2
                upslope = (i, nextj)
                position = 'edge'
#            else:
#                print('error in computeEdgeDownSlope', ii, jj)
            return upslope, position

        if (j == jj):
            gradi = self.dtm[i+1,j] - self.dtm[i,j]
            # compute the gradient in cell (i, j-1) with jj = 1
            gradj1 = 0
            if j > 0:
                d = self.dtm[i,j-1]-self.dtm[i,j]-self.dtm[i+1,j-1]+self.dtm[i+1,j]
                gradj1 = d*(ii-i) - self.dtm[i,j-1] + self.dtm[i,j]
            if abs(gradj1) < epsilon:
                gradj1 = 0
            
            # compute the gradient in cell (i, j) with jj = 0
            gradj2 = 0
            if j < self.n - 1:
                d = self.dtm[i,j]-self.dtm[i,j+1]-self.dtm[i+1,j]+self.dtm[i+1,j+1]
                gradj2 = d*(ii-i) - self.dtm[i,j] + self.dtm[i,j+1]
            if abs(gradj2) < epsilon:
                gradj2 = 0
#            print(gradj1, gradj2, gradi)
#            print(self.dtm[i,j-1], self.dtm[i,j], self.dtm[i+1,j-1], self.dtm[i+1,j])
#            print(self.dtm[i,j], self.dtm[i,j+1], self.dtm[i+1,j], self.dtm[i+1,j+1])

            # if both gradj are of the same sign, we have a transition
            # if positive, upslope is towards cell (i, j)
            if gradj1 >= 0 and gradj2 > 0:
                upslope = (i, j)
            # if negative, downslope is towards cell (i, j-1)
            elif gradj1 < 0 and gradj2 <= 0:
                upslope = (i, j-1)
            
            # if both are of opposite sign with grad1 < 0, we are in a thalweg
            elif gradj1 < 0 or gradj2 > 0:
                if gradj1 < -gradj2:
                    upslope = (i, j-1)
                else:
                    upslope = (i, j)

            # last case: we are on a ridge
            else:
                # we look at how far the line should go along the edge
                i1 = -1
                i2 = -1
                if j > 0:
                    i1 = self.zeros[i,j-1][0] + i
                if j < self.n - 1:
                    i2 = self.zeros[i,j][0] + i
                nexti = 0
                if (gradi < 0): # go up towards (i, j)
                    # we go to the next zero that is smaller than ii
                    nexti = i
                    if i1 > nexti and i1 < ii:
                        nexti = i1
                    if i2 > nexti and i2 < ii:
                        nexti = i2
                else:
                    nexti = i + 1
                    if i1 > ii:
                        nexti = i1
                    if i2 > ii and i2 < nexti:
                        nexti = i2
                upslope = (nexti, j)
                position = 'edge'
#            else:
#                print('error in computeEdgeDownSlope', ii, jj)
            return upslope, position

    def computeEdgeDownSlope(self, ii, jj):
        # we need to check the gradient in each neighbouring cell
        # and the slope along each edge
        i = int(ii)
        j = int(jj)
        position = 'cell'
        downslope = (0,0)
        if (i == ii):
            if (i == 0):
                return (-1, jj), 'edge'
            if (i == self.m - 1):
                return (self.m, jj), 'edge'
            gradj = self.dtm[i,j+1] - self.dtm[i,j]
            # compute the gradient in cell (i - 1, j) with ii = 1
            d = self.dtm[i-1,j]-self.dtm[i,j]-self.dtm[i-1,j+1]+self.dtm[i,j+1]
            gradi1 = d*(jj-j) - self.dtm[i-1,j] + self.dtm[i,j]
            if abs(gradi1) < epsilon:
                gradi1 = 0
            
            # compute the gradient in cell (i, j) with ii = 0
            d = self.dtm[i,j]-self.dtm[i+1,j]-self.dtm[i,j+1]+self.dtm[i+1,j+1]
            gradi2 = d*(jj-j) - self.dtm[i,j] + self.dtm[i+1,j]
            if abs(gradi2) < epsilon:
                gradi2 = 0
#            print(gradi1, gradi2, gradj)

            # if both gradi are of the same sign, we have a transition
            # if positive, downslope is towards cell (i-1, j)
            if gradi1 > 0 and gradi2 >= 0:
                downslope = (i-1, j)
            # if negative, downslope is towards cell (i, j)
            elif gradi1 <= 0 and gradi2 < 0:
                downslope = (i, j)
            
            # if both are of opposite sign with grad1 > 0, we are on a ridge
            elif gradi1 > 0 or gradi2 < 0:
                if gradi1 > -gradi2:
                    downslope = (i-1, j)
                else:
                    downslope = (i, j)
            # last case: we are in a talweg
            else:
#            elif gradi1 < 0 or gradi2 > 0:
                # we look at how far the line should go along the edge
                j1 = self.zeros[i-1,j][1] + j
                j2 = self.zeros[i,j][1] + j
                nextj = 0
                if (gradj >= 0): # go down towards (i, j)
                    # we go to the next zero that is smaller than jj
                    nextj = j
                    if j1 > nextj and j1 < jj:
                        nextj = j1
                    if j2 > nextj and j2 < jj:
                        nextj = j2
                else:
                    nextj = j + 1
                    if j1 > jj:
                        nextj = j1
                    if j2 > jj and j2 < nextj:
                        nextj = j2
                downslope = (i, nextj)
                position = 'edge'
#            else:
#                print('error in computeEdgeDownSlope', ii, jj)
            return downslope, position

        if (j == jj):
            if (j == 0):
                return (ii, -1), 'edge'
            if (j == self.n - 1):
                return (ii, self.n), 'edge'

            gradi = self.dtm[i+1,j] - self.dtm[i,j]
            # compute the gradient in cell (i, j-1) with jj = 1
            d = self.dtm[i,j-1]-self.dtm[i,j]-self.dtm[i+1,j-1]+self.dtm[i+1,j]
            gradj1 = d*(ii-i) - self.dtm[i,j-1] + self.dtm[i,j]
            if abs(gradj1) < epsilon:
                gradj1 = 0
            
            # compute the gradient in cell (i, j) with jj = 0
            d = self.dtm[i,j]-self.dtm[i,j+1]-self.dtm[i+1,j]+self.dtm[i+1,j+1]
            gradj2 = d*(ii-i) - self.dtm[i,j] + self.dtm[i,j+1]
            if abs(gradj2) < epsilon:
                gradj2 = 0
#            print("gradients:", gradj1, gradj2, gradi)
#            print(self.dtm[i,j-1], self.dtm[i,j], self.dtm[i+1,j-1], self.dtm[i+1,j])
#            print(self.dtm[i,j], self.dtm[i,j+1], self.dtm[i+1,j], self.dtm[i+1,j+1])

            # if both gradj are of the same sign, we have a transition
            # if positive, downslope is towards cell (i, j-1)
            if gradj1 > 0 and gradj2 >= 0:
                downslope = (i, j-1)
            # if negative, downslope is towards cell (i, j)
            elif gradj1 <= 0 and gradj2 < 0:
                downslope = (i, j)
            
            # if both are of opposite sign with grad1 > 0, we are on a ridge
            elif gradj1 > 0 or gradj2 < 0:
                if gradj1 > -gradj2:
                    downslope = (i, j-1)
                else:
                    downslope = (i, j)

            # last case: we are in a talweg
            else:
#            elif gradj1 < 0 or gradj2 > 0:
                # we look at how far the line should go along the edge
                i1 = self.zeros[i,j-1][0] + i
                i2 = self.zeros[i,j][0] + i
                nexti = 0
                if (gradi >= 0): # go down towards (i, j)
                    # we go to the next zero that is smaller than ii
                    nexti = i
                    if i1 > nexti and i1 < ii:
                        nexti = i1
                    if i2 > nexti and i2 < ii:
                        nexti = i2
                else:
                    nexti = i + 1
                    if i1 > ii:
                        nexti = i1
                    if i2 > ii and i2 < nexti:
                        nexti = i2
                downslope = (nexti, j)
                position = 'edge'
#            else:
#                print('error in computeEdgeDownSlope', ii, jj)
            return downslope, position

    # compute the gradient at a point inside a cell
    def cellGradient(self, ii, jj, i0, j0):
        if not self.isInSubPixel(i0+ii, j0+jj):
            return self.nodata
        pt = self.dtm[i0:i0+2, j0:j0+2]
        d = pt[0,0]-pt[1,0]-pt[0,1]+pt[1,1]
        gradi = d*jj - pt[0,0] + pt [1,0]
        gradj = d*ii - pt[0,0] + pt [0,1]
        return gradi, gradj

    # compute a gradient ascent to a maximum point in a cell
    # ij starting point
    # ij0 cell corner (0, 0)
    def traceUpGradient(self, ij, ij0):
        i0 = ij0[0]
        j0 = ij0[1]
        if self.dtm[i0, j0] == self.nodata:
            return ij0
        i = ij[0] - i0
        j = ij[1] - j0
        stop = False
        while not stop:
            gradi, gradj = self.cellGradient(i, j, i0, j0)
            length = sqrt(gradi * gradi + gradj * gradj)
            inew = i + step * gradi/length
            jnew = j + step * gradj/length
#            print(gradi, gradj)
            # check if a point is outside the cell. If it is, set it to the border
            if inew > 1:
                jnew = j + (jnew - j)*(1 - i)/(inew - i)
                inew = 1
            elif inew < 0:
                jnew = j - i*(jnew - j)/(inew - i)
                inew = 0
            if jnew > 1:
                inew = i + (inew - i)*(1 - j)/(jnew - j)
                jnew = 1
            elif jnew < 0:
                inew = i - j*(inew - i)/(jnew - j)
                jnew = 0
            # round to 0 or 1 if needed
            if inew < epsilon:
                inew = 0
                stop = True
            elif 1-inew < epsilon:
                inew = 1
                stop = True
            if jnew < epsilon:
                jnew = 0
                stop = True
            elif 1-jnew < epsilon:
                jnew = 1
                stop = True
            i = inew
            j = jnew
        
#        print(ij, ij0, i, j)
        return (i0+i, j0+j)
    
    # compute a gradient descent to a minimum point in a cell
    # ij starting point
    # ij0 cell corner (0, 0)
    def traceDownGradient(self, ij, ij0):
        i0 = ij0[0]
        j0 = ij0[1]
        if self.dtm[i0, j0] == self.nodata:
            return ij0
        i = ij[0] - i0
        j = ij[1] - j0
        stop = False
        while not stop:
            gradi, gradj = self.cellGradient(i, j, i0, j0)
            length = sqrt(gradi * gradi + gradj * gradj)
            inew = i - step * gradi/length
            jnew = j - step * gradj/length
#            print(gradi, gradj)
            # check if a point is outside the cell. If it is, set it to the border
            if inew > 1:
                jnew = j + (jnew - j)*(1 - i)/(inew - i)
                inew = 1
            elif inew < 0:
                jnew = j - i*(jnew - j)/(inew - i)
                inew = 0
            if jnew > 1:
                inew = i + (inew - i)*(1 - j)/(jnew - j)
                jnew = 1
            elif jnew < 0:
                inew = i - j*(inew - i)/(jnew - j)
                jnew = 0
            # round to 0 or 1 if needed
            if inew < epsilon:
                inew = 0
                stop = True
            elif 1-inew < epsilon:
                inew = 1
                stop = True
            if jnew < epsilon:
                jnew = 0
                stop = True
            elif 1-jnew < epsilon:
                jnew = 1
                stop = True
            i = inew
            j = jnew
        
#        print(ij, ij0, i, j)
        return (i0+i, j0+j)
    
    # return the next zero along an edge starting from a given point
    def getNextZeroAlongEdge(self, ij, d):
        i = int(ij[0]) # we must have integer values, no floating number
        j = int(ij[1])

        if d == (-1, 0):
            if i > 0:
                l = [0]
                l.append(self.zeros[i-1, j-1][0])
                if j < self.n - 1:
                    l.append(self.zeros[i-1, j][0])
                ii = max(l)
                return (i-1+ii, j)
            else:
                return (-1, j)

        if d == (0, 1):
            if i > 0:
                l = [1]
                if j < self.n - 1:
                    if self.zeros[i-1,j][1] > 0:
                        l.append(self.zeros[i-1,j][1])
                    if i < self.m -1 and self.zeros[i,j][1] > 0:
                        l.append(self.zeros[i,j][1])
                jj = min(l)
                return (i, j+jj)
            else:
                jj = 1
                if j < self.n - 1 and self.zeros[i,j][1] > 0:
                    jj = min((1, self.zeros[i,j][1]))
                return (0, j+jj)

        if d == (1, 0):
            if j >= 1:
                l = [1]
                if i < self.m - 1:
                    if j < self.n - 1 and self.zeros[i,j][0] > 0:
                        l.append(self.zeros[i,j][0])
                    if self.zeros[i,j-1][0] > 0:
                        l.append(self.zeros[i,j-1][0])
                ii = min(l)
                return (i+ii, j)
            else:
                ii = 1
                if i < self.m - 1 and self.zeros[i,j][0] > 0:
                    ii = min((1, self.zeros[i,j][0]))
                return (i + ii, 0)

        if d == (0, -1):
            if j >= 1:
                l = [0, self.zeros[i-1,j-1][1]]
                if i < self.m - 1:
                    l.append(self.zeros[i,j-1][1])
                jj = max(l)
                return (i, j-1+jj)
            else:
                return (i, -1)
            
    def computeGradientZeros(self):
        """ 
        Computes values of the dtm zeroing the x and y derivatives.
        
        Since each cell is parameterised on [0,1], the function zeroes if the
        value is in this interval.
        If both derivatives vanish, there is a saddle in the cell.
        """
        for i in range(self.m -1):
            for j in range(self.n - 1):
                pt = self.dtm[i:i+2, j:j+2]
                if self.nodata in pt:
                    self.zeros[i,j] = (-1, -1)
                    continue
                d = pt[0,0]-pt[1,0]-pt[0,1]+pt[1,1]
                if d == 0:
                    zeroi = -1
                    zeroj = -1
                else:
                    zeroi = (pt[0,0]-pt[0,1])/d
                    zeroj = (pt[0,0]-pt[1,0])/d
                    if zeroi > 1 or zeroi < 0:
                        zeroi = -1
                    if zeroj > 1 or zeroj < 0:
                        zeroj = -1
#                    if zeroi >= 1 or zeroi <= 0: # we skip the edge case
#                        zeroi = -1
#                    if zeroj >= 1 or zeroj <= 0:
#                        zeroj = -1
                self.zeros[i,j]= (zeroi,zeroj)
                
    def computeBilinearSaddles(self):
        """
        Computes saddles as points where both derivatives vanish

        If a derivative vanishes for x or y = 0 or 1, the saddle is on the
        border of the cell and requires special processing. This case is an
        artefact occuring when two adjacent points are at the same elevation.
        
        Returns
        -------
        saddlenodelist : coordinates of saddles located on nodes.
        saddleedgelist : coordinates of saddles located on edges.
        saddlecelllist : coordinates of saddles located inside a cell.
        """
        saddlecelllist = [] # list of saddles located inside a cell
        saddleedgelist = [] # list of saddles located on an edge
        for i in range(self.m - 1):
            for j in range(self.n - 1):
                zeroi, zeroj = self.zeros[i,j]
                if zeroi == 0:
                    if zeroj == 0:
                        if self.dtm[i, j] >= self.dtm[i-1, j] and self.dtm[i, j] >= self.dtm[i, j-1] and self.dtm[i-1, j-1] > self.dtm[i-1, j] and self.dtm[i-1, j-1] > self.dtm[i, j-1]:
                            saddlecelllist.append((i - 0.5, j - 0.5))
                        if self.dtm[i, j] < self.dtm[i-1, j] and self.dtm[i, j] < self.dtm[i, j-1] and self.dtm[i-1, j-1] <= self.dtm[i-1, j] and self.dtm[i-1, j-1] <= self.dtm[i, j-1]:
                            saddlecelllist.append((i - 0.5, j - 0.5))
                    if zeroj == 1:
                        if self.dtm[i, j+1] >= self.dtm[i-1, j+1] and self.dtm[i, j+1] >= self.dtm[i, j] and self.dtm[i-1, j] > self.dtm[i-1, j+1] and self.dtm[i-1, j] > self.dtm[i, j]:
                            saddlecelllist.append((i - 0.5, j + 0.5))
                        if self.dtm[i, j+1] < self.dtm[i-1, j+1] and self.dtm[i, j+1] < self.dtm[i, j] and self.dtm[i-1, j] <= self.dtm[i-1, j+1] and self.dtm[i-1, j] <= self.dtm[i, j]:
                            saddlecelllist.append((i - 0.5, j + 0.5))
                if zeroi == 1:
                    if zeroj == 0:
                        if self.dtm[i+1, j] >= self.dtm[i, j] and self.dtm[i+1, j] >= self.dtm[i+1, j-1] and self.dtm[i, j-1] > self.dtm[i, j] and self.dtm[i, j-1] > self.dtm[i, j-1]:
                            saddlecelllist.append((i + 0.5, j - 0.5))
                        if self.dtm[i+1, j] < self.dtm[i, j] and self.dtm[i+1, j] < self.dtm[i+1, j-1] and self.dtm[i, j-1] <= self.dtm[i, j] and self.dtm[i, j-1] <= self.dtm[i, j-1]:
                            saddlecelllist.append((i + 0.5, j - 0.5))
                    if zeroj == 1:
                        if self.dtm[i+1, j+1] >= self.dtm[i, j+1] and self.dtm[i+1, j+1] >= self.dtm[i+1, j] and self.dtm[i, j] > self.dtm[i, j+1] and self.dtm[i, j] > self.dtm[i+1, j]:
                            saddlecelllist.append((i + 0.5, j + 0.5))
                        if self.dtm[i+1, j+1] < self.dtm[i, j+1] and self.dtm[i+1, j+1] < self.dtm[i+1, j] and self.dtm[i, j] <= self.dtm[i, j+1] and self.dtm[i, j] <= self.dtm[i+1, j]:
                            saddlecelllist.append((i + 0.5, j + 0.5))
                if zeroi > 0 and zeroj > 0 and zeroi < 1 and zeroj < 1:
                    saddlecelllist.append((i + zeroi, j + zeroj))
                if zeroj > 0 and zeroj < 1:
                    if zeroi == 0 and self.dtm[i+1, j] > self.dtm[i, j] and self.dtm[i+1, j+1] < self.dtm[i, j+1]:
                        saddleedgelist.append((i + zeroi, j+zeroj))
                    if zeroi == 1 and self.dtm[i, j] > self.dtm[i+1, j] and self.dtm[i, j+1] < self.dtm[i+1, j+1]:
                        saddleedgelist.append((i + zeroi, j+zeroj))
                if zeroi > 0 and zeroi < 1:
                    if zeroj == 0 and self.dtm[i, j+1] > self.dtm[i, j] and self.dtm[i+1, j+1] < self.dtm[i, j]:
                        saddleedgelist.append((i + zeroi, j+zeroj))
                    if zeroj == 1 and self.dtm[i, j] > self.dtm[i, j+1] and self.dtm[i+1,j] < self.dtm[i+1,j+1]:
                        saddleedgelist.append((i + zeroi, j+zeroj))
                #((zeroj == 0 or zeroj == 1) and zeroi > 0):
                
                    
        saddlenodelist = [] # list of saddles located on nodes (integer coordinates)
        for i in range(self.m):
            for j in range(self.n):
                cross = self.getAllNeighbourHeights(i, j)
                dz = [z - self.dtm[i, j] for z in cross]
                if 0 in dz:
                    if dz[0] == 0 and dz[2] < 0 and dz[1] >= 0 and dz[3] > 0:
                        saddlenodelist.append((i,j))    
                    elif dz[3] == 0 and dz[1] < 0 and dz[2] >= 0 and dz[0] > 0:
                        saddlenodelist.append((i,j))    
                    elif dz[1] == 0 and dz[3] > 0 and dz[0] <= 0 and dz[2] < 0:
                        saddlenodelist.append((i,j))
                    elif dz[2] == 0 and dz[0] > 0 and dz[3] <= 0 and dz[1] < 0:
                        saddlenodelist.append((i,j))
                elif dz[0] * dz[1] < 0 and dz[0] * dz[2] > 0 and dz[1] * dz[3] > 0:
                    saddlenodelist.append((i, j))
        return saddlenodelist, saddleedgelist, saddlecelllist

    def isPeak(self, i, j):
        cross = self.getAllNeighbourHeights(i, j)
        maxcross = max(cross)
        z = self.dtm[i,j]

        if z > maxcross:
            return True
        elif z == maxcross:
            if (i == self.m-1 or z > self.dtm[i+1,j]) and (j == self.n-1 or z > self.dtm[i,j+1]):
                return True
        return False
        
    def isPit(self, i, j):
        cross = self.getAllNeighbourHeights(i, j)
        mincross = min(cross)
        z = self.dtm[i,j]

        if z < mincross:
            return True
        elif z == mincross:
            if z < self.dtm[i-1,j] and z < self.dtm[i,j-1]:
                return True
        return False
        
    def computeBilinearPeaks(self):
        peaklist = []
        for i in range(self.m):
            for j in range(self.n):
                if self.isPeak(i, j):
                    peaklist.append((i,j))
#                cross = self.getAllNeighbourHeights(i, j)
#                maxcross = max(cross)
#                z = self.dtm[i,j]
#
#                if z > maxcross:
#                    peaklist.append((i,j))
#                elif z == maxcross:
#                    if z > self.dtm[i+1,j] and z > self.dtm[i,j+1]:
#                        peaklist.append((i,j))
        return peaklist

    def computeBilinearPits(self):
        pitlist = []
        for i in range(self.m):
            for j in range(self.n):
                if self.isPit(i, j) and self.isInside(i,j):
                    pitlist.append((i,j))
#                cross = self.getAllNeighbourHeights(i, j)
#                mincross = min(cross)
#                z = self.dtm[i,j]
#
#                if z < mincross:
#                    pitlist.append((i, j))
#                elif z == mincross:
#                    if z < self.dtm[i-1,j] and z < self.dtm[i,j-1]:
#                        pitlist.append((i,j))
        return pitlist

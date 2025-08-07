# coding=utf-8
"""
valleygraph.py:
    Class defining a graph of depressions.
    
    author: Eric Guilbert
"""
import math
import numpy as np
import deffunction as df
import extendedsurfacenetwork
from depressiongraph import DepressionGraph

class ValleyGraph(DepressionGraph):
    """
    A class defining a set of depressions connected into a graph
    A depression is built as an aggregation of dales coming from the ESN
    A depression is delineated by a set of ridges
    A depression is characterised by a pit and an outlet. 
    The pit is the lowest pit of the depression and the outlet is the 
    lowest saddle on the border of the depression.
    In the depression graph, nodes are depressions 
    and adjacency is defined by shared saddles so that an edge is defined
    by a saddle and two depressions sharing the saddle. Since a saddle can
    be connected to more than two depressions, the same saddle can be found
    in several edges. Two depressions can share several saddles so just the
    depressions is not enough to define the edge.
    """
    
    def buildValleyGraph(self, order = 'order', threshold = 0):
        self.buildPuddleGraph()
        self.addValleyOrder(order)
        self.computeAllSkeletons()
        valley = self.getExitValleys()
        for v in valley:
            self.buildValleySystem(v, threshold)
        
    def addValleyOrder(self, order = 'order'):
        """
        Add an attribute with an order value to each depression. The order
        is the highest Strahler order or the Horton order of thalwegs in a 
        depression. Other orders could be defined

        Parameters
        ----------
        order : text, optional
            Name of the stream order used in the attribution. Possible values are 
            - 'order', default value, the Strahler order.
            - 'horton', the Horton order

        Returns
        -------
        None.

        """
        self.order = order
        thalwegdict = self.esn.thalwegdict
        for idep, dep in self.depdict.items():
            dales = dep['dale']
            itmax = max(dales, key = lambda it: thalwegdict[it][order])
            dep['order'] = thalwegdict[itmax][order]
    
    def getExitValleys(self):
        lastv = set()
        for v in self.depdict:
            lower = self.getLowerDep(v)
            if not lower:
                continue
            if lower == -1:
                lastv.add(v)
        return lastv

    def getValleyEnds(self, order):
        valley = [i for i in self.depdict if self.depdict[i]['order'] == order]
        lastv = set()
        for v in valley:
            lower = self.getLowerDep(v)
            if not lower:
                continue
            if lower == -1:
                lastv.add(v)
            else:
                nextorder = self.depdict[lower]['order']
                if nextorder > order:
                    lastv.add(v)
        return lastv
        
    def computeSkeleton(self, depid):
        """
        Compute the skeleton of a depression. It is a sequence of thalwegs 
        starting from the outlet and having the highest horton order
        The function also defines the attribute inlet if the skeleton is defined
        It is the node at the other end of the skeleton

        Parameters
        ----------
        depid : integer
            Depression id.
            
        Returns
        -------
        None.

        """
        order = self.order
        network = self.esn
        dep = self.depdict[depid]
        outlet = dep['outlet']
        dale = dep['dale']
        thalweg = network.upstreamThalwegs(outlet)
        #thalweg = dale.intersection(network.nodedict[outlet]['thalweg'])
        # there may be several thalwegs, take the highest order, then accumulation
        amax = -1
        itmax = -1
        for it in thalweg:
            t = network.thalwegdict[it]
            if t[order] == dep['order']:
                amax = t['accumulation']
                itmax = it
            elif t['accumulation'] > amax:
                amax = t['accumulation']
                itmax = it
        # if there is no thalweg with a high enough order, we stop
        if itmax == -1:
            print('stop skeleton', depid)
            return None
        # we got the first thalweg of the skeleton
        skeleton = []
        node = network.fromNode(itmax)
        it = itmax
        while it in dale:
            skeleton.append(it)
            upstream = network.upstreamThalwegs(node)
            if not upstream:
                dep['skeleton'] = skeleton
                inlet = network.fromNode(it)
                dep['inlet'] = inlet
                return -1
            thalweg = {i for i in upstream if network.thalwegdict[i][order] == dep['order']}
            if not thalweg:
                thalweg = set(upstream)
            amax = -1
            itmax = -1
            for it in thalweg:
                t = network.thalwegdict[it]
                if t['accumulation'] > amax:
                    amax = t['accumulation']
                    itmax = it
            it = itmax
            node = network.fromNode(it)
        dep['skeleton'] = skeleton
        inlet = network.toNode(it)
        dep['inlet'] = inlet
        return inlet
        
    def computeAllSkeletons(self):
        """
        Loop on all depressions to compute the skeleton

        Parameters
        ----------
        None.

        Returns
        -------
        None.

        """
        for idep in self.depdict:
            self.computeSkeleton(idep)
            
    def buildValley(self, firstdep):
        """
        Build a valley starting from a given depression
        The algorithm first computes the skeleton of the valley, which is the
        series of thalwegs having the same Horton order. It also gets the series
        of depressions along the skeleton.
        Then, it merges all the depressions into a single depression that
        forms the valley.

        Parameters
        ----------
        firstdep : indeger
            id of the depression at the bottom of the valley.

        Returns
        -------
        None.

        """
        superdep = self.depdict[firstdep]
        if 'inlet' not in superdep:
            print("no inlet", firstdep, superdep)
        node = superdep['inlet']
        order = superdep['order']
        depid = firstdep
        valley = []
        while node:
            # if the inlet is not a saddle, we stop, we reached the end
            if not node in self.saddledict:
                break
            # take the depressions connected to the inlet
            edge = self.saddledict[node]
            dep = {d for e in edge for d in e if d != depid}
            # among them, keep the one with the same order
            dep = {d for d in dep if self.depdict[d]['outlet'] == node and self.depdict[d]['order'] == order}
            if not dep:
                #print('buildValley: no dep', firstdep, depid, node)
                break
            if len(dep) > 1:
                print('buildValley: several deps', firstdep, depid, node, dep)
            for idep in dep:
                node = self.depdict[idep]['inlet']
                valley.append(idep)
                depid = idep
        for idep in valley:
            self.mergeDepressions(firstdep, idep)
            subdep = self.depdict[idep]
            superdep['skeleton'].extend(subdep['skeleton'])
            superdep['inlet'] = subdep['inlet']
            del self.depdict[idep]

    def extendValleySides(self, depid, threshold = 0):
        if not depid in self.depdict:
            return False
        network = self.esn
        dep = self.depdict[depid]

        # get the edges        
        edge = dep['edge']
        # get the adjacent deps
        depl = {d for e in edge for d in e if d != depid}
        saddle = {self.edgedict[e] for e in edge}
        # do not keep the outlet (not on the sides)
        saddle.remove(dep['outlet'])
        # keep only the deps whose outlet is on the edge
        depl = {d for d in depl if self.depdict[d]['outlet'] in saddle}

        border = self.getBorder(depid)        
        # set of deps to merge        
        sidedep = set()
        # for each dep in depl, get the ridges between dep and depid
        for d in depl:
            b = self.getBorder(d)
            inter = border.intersection(b)
            while inter:
                ridge = inter.pop()
                hill = network.ridgedict[ridge]['hill']
                peak = network.getPeak(hill)
                pit = self.depdict[d]['pit']
                dz = network.nodedict[peak]['z'] - network.nodedict[pit]['z']
                #dz = network.getHillHeight(hill)
                if dz < threshold:
                    sidedep.add(d)
        
        while sidedep:
            idep = sidedep.pop()
            # attention, c'est casse-gueule
            if self.extendValleySides(idep, threshold):
                self.mergeDepressions(depid, idep)
                del self.depdict[idep]
        return True

    def extendValleySidesOld(self, depid, threshold = 0):
        network = self.esn
        dep = self.depdict[depid]
        # get the ridges on the border of the valley
#        border = self.getBorder(depid)
        # get the saddles on the border
#        startnode = {network.ridgedict[r]['start'] for r in border}
#        saddle = {i for i in startnode if i in self.saddledict}

        edge = dep['edge']
        saddle = {self.edgedict[e] for e in edge}
        # do not keep the outlet and the inlet (not on the sides)
        saddle.remove(dep['outlet'])
        saddle.remove(dep['inlet'])
        sidedep = set()
        
        for i in saddle:
            # check the slope towards the saddle
            thalwegset = set(network.nodedict[i]['thalweg'])
            thalwegset.intersection_update(dep['dale'])
            toosteep = False
            for t in thalwegset:
                if network.thalwegdict[t]['slope'] > threshold:
                    toosteep = True
            if toosteep:
                continue
            # the inlet has to be the outlet of the adjacent depression
            edge = self.saddledict[i]
            depl = {d for e in edge for d in e if d != depid}
            for d in depl:
                if self.depdict[d]['outlet'] == i:
                    sidedep.add(d)
        while sidedep:
            idep = sidedep.pop()
            # attention, c'est casse-gueule
            self.extendValleySides(idep, threshold)
            self.mergeDepressions(depid, idep)
            del self.depdict[idep]
    
    def buildValleySystem(self, depid, threshold = 0):
        # build the main valley
        if depid == -1:
            return set()
        if not depid in self.depdict:
            return set()
        self.buildValley(depid)
        n = len(self.depdict)
        n1 = n + 1
        while n < n1:
            n1 = n
            self.extendValleySides(depid, threshold)
            n = len(self.depdict)
        dep = self.depdict[depid]
        edge = dep['edge']
        saddle = {self.edgedict[e] for e in edge}
        saddle.remove(dep['outlet'])
        depset = {d for e in edge for d in e if d != depid and self.depdict[d]['outlet'] in saddle}
        valleyset = {depid}
        while depset:
            idep = depset.pop()
            system = self.buildValleySystem(idep, threshold)
            valleyset.update(system)
        return valleyset
    
    def getSkeletonProfile(self, depid):
        network = self.esn
        skeleton = self.depdict[depid]['skeleton']
        # take all the nodes along the skeleton
        node = [network.toNode(i) for i in skeleton]
        # the last node is missing
        node.append(network.fromNode(skeleton[-1]))
        # compute the linear reference along the nodes and create points (s,z)
        i = iter(node)
        n = next(i)
        p = network.nodedict[n]['ij']
        firstpoint = (0, network.nodedict[n]['z'])
        length = 0
        profile = [firstpoint]
        while n := next(i, None):
            q = network.nodedict[n]['ij']
            dx = q[0] - p[0]
            dy = q[1] - p[1]
            length += math.sqrt(dx*dx +dy*dy)
            profile.append((length, network.nodedict[n]['z']))
            p = q
        return profile

    def simplifyValleyNetwork(self, depid):
        network = self.esn
        dep = self.depdict[depid]
        # get all the springs
        spring = self.getSprings(depid)
        inlet = dep['inlet']
        if inlet in spring:
            spring.remove(inlet)
        dale = dep['dale']
        # get all the thalwegs connected to the springs
        # get the next nodes
        while spring:
            tlist = []
            for i in spring:
                tlist.extend(network.downstreamThalwegs(i))
            nextnode = {network.toNode(t) for t in tlist}
            # these thalwegs can be removed from dale
            dale.difference_update(tlist)
            # keep the nodes whose upper thalwegs are not in the dale
            spring = set()
            for i in nextnode:
                tlist = network.upstreamThalwegs(i)
                if not dale.intersection(tlist):
                    spring.add(i)
        

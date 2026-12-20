"""Geometric nulls conditional on an observed partition by proximity."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .connectivity import _points, _sweep, groups


@dataclass(frozen=True)
class Partition:
    points: np.ndarray
    labels: np.ndarray
    link: float
    pairs: np.ndarray
    lengths: np.ndarray
    count: int

    @classmethod
    def build(cls,points,link):
        p = _points(points)
        n,label = groups(p,link)
        pairs = cKDTree(p).query_pairs(link,output_type="ndarray")
        lengths = np.linalg.norm(p[pairs[:,0]]-p[pairs[:,1]],axis=1)
        return cls(p,label,link,pairs,lengths,n)

    def rotate(self,rng,max_proposals=10000):
        """Independent Haar group rotations, rejecting new intergroup links.

        Rejection can be expensive or impossible beyond very small linking
        distances. Do not return an unconditioned proposal on failure.
        """
        rejected_edges = 0
        for attempt in range(1,max_proposals+1):
            rotations = Rotation.from_quat(rng.normal(size=(self.count,4)))
            result = rotations[self.labels].apply(self.points)
            pairs = cKDTree(result).query_pairs(self.link,output_type="ndarray")
            new = int(np.sum(self.labels[pairs[:,0]]!=self.labels[pairs[:,1]]))
            if new:
                rejected_edges += new
            else:
                if len(pairs)!=len(self.pairs):
                    raise ArithmeticError("a near-tied distance changed the partition")
                return result,attempt,rejected_edges
        raise RuntimeError("conditional sampler exhausted the proposal budget")

    def check(self,draw):
        """Report largest absolute radius and intra-edge distance errors."""
        r0 = np.linalg.norm(self.points,axis=1)
        r = np.linalg.norm(draw,axis=1)
        d = np.linalg.norm(draw[self.pairs[:,0]]-draw[self.pairs[:,1]],axis=1)
        return np.max(np.abs(r0-r)),np.max(np.abs(self.lengths-d),initial=0.)

    def bounds(self):
        """Bounds for r50 and r90 after replacing each group by its centroid."""
        weights = np.bincount(self.labels)
        cm = np.zeros((self.count,3))
        np.add.at(cm,self.labels,self.points)
        cm /= weights[:,None]
        delta = np.linalg.norm(self.points-cm[self.labels],axis=1)
        radius = np.zeros(self.count)
        np.maximum.at(radius,self.labels,delta)
        var = np.bincount(self.labels,weights=delta**2)/weights
        tree = cKDTree(cm)
        bound = max(radius)
        limit = max(self.link,np.ptp(cm,axis=0).max()*1.4/np.cbrt(self.count))
        while True:
            # All edges whose lower bound could affect the answers are included
            # once even the upper solution is <= limit.
            edges = tree.query_pairs(limit+2*bound,output_type="ndarray")
            i,j = edges.T
            d = np.linalg.norm(cm[i]-cm[j],axis=1)
            ans = {}
            for key,values in (("upper",np.sqrt(d*d+var[i]+var[j])),
                               ("centroid",d.copy()),
                               ("lower",np.maximum(0.,d-radius[i]-radius[j]))):
                values[values==0] = np.nextafter(0.,1.)
                graph = coo_matrix((values,(i,j)),shape=(self.count,self.count))
                x = _sweep(self.count,minimum_spanning_tree(graph).tocoo(),np.empty(0),weights)
                if x is None or x[0][1]>limit:
                    break
                ans[key] = x[0]
            if len(ans)==3:
                ans["upper"] = np.maximum(self.link,ans["upper"])
                ans["max_radius"] = bound
                return ans
            limit *= 2

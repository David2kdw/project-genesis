import itertools
from fractions import Fraction
import unittest

import numpy as np

from experiments.micro import sweep
from experiments.motifs import PATH,PAW,enumerate_edges,transitions
from genesis.gates import change_at_zero,merger,path_leaf
from genesis.dilution import S,_negative_exp
from genesis.smallreach import (canonical,contrast,graph_from_edges,interval,
                                members,pair_polynomial)


class MotifTests(unittest.TestCase):
    def test_expansion(self):
        for n in range(2,5):
            options = list(itertools.combinations(range(n),2))
            for mask in range(1<<len(options)):
                arcs = [options[i] for i in members(mask)]
                a = graph_from_edges(n,arcs)
                deg = [v.bit_count() for v in a]
                def reciprocal_sum(i):
                    return sum(Fraction(1,deg[j]) for j in members(a[i]))
                for j in members(((1<<len(options))-1)^mask):
                    u,v = options[j]
                    b = graph_from_edges(n,[*arcs,options[j]])
                    base,p = contrast(a,b)
                    f = -Fraction(sum(j*c for j,c in p.items()),base)
                    s = Fraction(sum(j*j*c for j,c in p.items()),2*base*base)
                    self.assertEqual((f,s),change_at_zero(deg[u],deg[v],reciprocal_sum(u),reciprocal_sum(v)))

    def test_tree_error(self):
        for n in range(2,5):
            for a,b in transitions(n):
                base,p = contrast(a,b)
                f = -Fraction(sum(j*c for j,c in p.items()),base)
                s = Fraction(sum(j*j*c for j,c in p.items()),2*base*base)
                for m in (Fraction(1,100000),Fraction(1,100),Fraction(1,10),Fraction(1,8)):
                    lo,hi = interval(base,p,m)
                    e2,e3,e4 = (_negative_exp(i*m) for i in (2,3,4))
                    short = [(f*m*e2[j]+(s+2*f)*m*m*e3[j])/S for j in (0,1)]
                    rem = 48*m**3*e4[0]/S/(1-6*m)
                    self.assertLessEqual(hi-short[0],rem)
                    self.assertLessEqual(short[1]-lo,rem)

    def test_random_masks(self):
        # Compare sparse subset coefficients to explicit enumeration, also
        # for asymmetric target sets.
        rng = np.random.default_rng(30248)
        for _ in range(20):
            n = 5
            g = tuple(sum(1<<j for j in range(n) if i!=j and rng.random()<.26)
                      for i in range(n))
            base,p = pair_polynomial(g)
            self.assertEqual(p,enumerate_edges(g,base))

    def test_four(self):
        unit,poly = contrast(PATH,PAW)
        self.assertGreater(interval(unit,poly,6)[0],0)
        self.assertLess(interval(unit,poly,12)[1],0)
        self.assertEqual(sum(transitions(4).values()),192)

    def test_merger_finite(self):
        # Collapse clique members into equivalent classes, or retain all IDs.
        for k,l in [(2,1),(3,1),(3,2)]:
            n = 2*(k+1)
            right = k+1
            a = list(itertools.combinations(range(1,k+1),2))+[(0,i) for i in range(1,l+1)]
            old = a+[(u+right,v+right) for u,v in a]
            new = old+[(0,right)]
            base,p = contrast(graph_from_edges(n,old),graph_from_edges(n,new))
            for m in (Fraction(1,10),1,5):
                low,high = interval(base,p,m)
                left,right_value = merger(k,l,m)
                self.assertLessEqual(max(low,left),min(high,right_value))
        self.assertLess(merger(32,2,Fraction(1,2))[1],0)

    def test_path_gain(self):
        for h in (1,2,3):
            n = 2*h+2
            old = [(i,i+1) for i in range(2*h)]
            new = old+[(h,n-1)]
            base,p = contrast(graph_from_edges(n,old),graph_from_edges(n,new))
            for t in (Fraction(1,4),Fraction(2,3)):
                # z = exp(-m/L) and all existing degrees divide 6.
                self.assertTrue(all((6*j)%base==0 for j in p))
                value = sum(c*t**(6*j//base) for j,c in p.items())
                self.assertEqual(value,path_leaf(h,t))
        self.assertGreater(path_leaf(61),0)
        self.assertLess(path_leaf(62),0)

    def test_sweep(self):
        x = np.column_stack([[0.,.85,1.75,2.69],np.zeros((4,2))])
        counts,excluded,hits = sweep(x)
        self.assertEqual(sum(counts.values()),6)
        self.assertEqual(hits,1)
        self.assertEqual(counts[PATH,PAW,False],1)
        self.assertFalse(excluded)
        _,ties,_ = sweep(np.column_stack([np.arange(5),np.zeros((5,2))]))
        self.assertEqual(ties["ties"],9)

    def test_canonical(self):
        g = [(0,1),(0,2),(1,2),(2,3),(3,4)]
        key = canonical(graph_from_edges(5,g))
        for p in itertools.permutations(range(5)):
            self.assertEqual(key,canonical(graph_from_edges(5,[(p[i],p[j]) for i,j in g])))


if __name__=="__main__":
    unittest.main()

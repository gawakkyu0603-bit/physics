# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
import unittest
from pc99_horodecki_exact import CORR, PAIRS, marginal, ratio, target
from threshold import balanced, inspect, lower, triples, witness


class Sharing(unittest.TestCase):
    def test_four(self):
        a = inspect(4,4)
        self.assertEqual(a["mismatches_by_slot"], [0]*4)
        self.assertEqual(a["entries_checked"],324)
        self.assertEqual(a["weights_and_support_sizes"],
                         [(F(1,63),36)]+[(w,1) for w in [F(1,7),0]*3])

    def test_five_gap(self):
        ts = triples(4)
        self.assertEqual(len(set(ts)),15)
        for sign in [-1,1]:
            r = min(ratio(t,sign) for t in ts)
            self.assertEqual(r,F(11,6))
            self.assertEqual({t for t in ts if ratio(t,sign)==r},
                             {(2,1,1),(1,2,1),(1,1,2)})
            self.assertEqual(CORR*r,F(11,63))
            self.assertEqual(CORR*r-3*target(4,(0,2),(0,2)), F(2,63))
        with self.assertRaises(ValueError):
            witness(5,4)

    def test_five_boundary(self):
        a = inspect(5,F(34,9))
        self.assertEqual(a["entries_checked"],405)
        self.assertEqual(a["mismatches_by_slot"], [0]*5)
        self.assertEqual(a["weights_and_support_sizes"],
                         [(F(1,378),80)]*3+[(w,1) for w in [F(23,189),0]*3])

    def test_formula(self):
        self.assertEqual([lower(m) for m in range(1,6)],[0,F(2,3),1,1,F(11,9)])
        for m in range(1,42):
            for sign in [-1,1]:
                costs = {t:ratio(t,sign) for t in triples(m-1)}
                best = min(costs.values())
                self.assertEqual(best*F(2,3),lower(m))
                self.assertEqual(sorted(t for t in costs if costs[t]==best),balanced(m))
            if m>=3:
                n = m-1
                self.assertGreater(n*n, (n+n*n//3-1)*lower(m)*F(3,2))

    def test_other_endpoints_and_interior(self):
        for m in range(1,7):
            for alpha in [lower(m), F(5,2), 5-lower(m)]:
                terms = witness(m,alpha)
                self.assertEqual(sum(c*len(s) for c,s in terms),1)
                for slot in range(m):
                    mat = marginal(terms,slot)
                    for p in PAIRS:
                        for q in PAIRS:
                            self.assertEqual(mat[p,q],target(alpha,p,q))
                    for a,b in PAIRS:
                        self.assertEqual(sum(mat[(a,j),(b,j)] for j in range(3)),F(a==b,3))

    def test_ppt_boundary(self):
        # Partial transpose in the receiver index.
        pt = {((a,j),(b,k)):target(4,(a,k),(b,j)) for a,j in PAIRS for b,k in PAIRS}
        for a in range(3):
            i,j = (a,(a+1)%3),((a+1)%3,a)
            self.assertEqual([21*pt[p,q] for p in [i,j] for q in [i,j]],[4,2,2,1])
            self.assertEqual(pt[i,i]*pt[j,j]-pt[i,j]*pt[j,i],0)
            self.assertEqual(pt[(a,a),(a,a)],CORR)
        self.assertEqual(sum(bool(v) for v in pt.values()),15)


if __name__ == "__main__":
    unittest.main()

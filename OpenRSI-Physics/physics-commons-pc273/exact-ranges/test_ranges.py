# SPDX-License-Identifier: Apache-2.0
import unittest
from fractions import Fraction as F
from certify import blocks, det, perturb, recover
from pc273_exact_ranges import features


class Ranges(unittest.TestCase):
    def test_six_witnesses(self):
        for d, cases in [(5, [[3,3,3,2,2],[3,3,3,3,2],[3]*5]),
                         (4, [[3,3,2,2],[3,3,3,2],[3]*4])]:
            for n, expected in enumerate(cases, 3*d-2):
                self.assertEqual(blocks(n,d), expected)
                self.assertEqual(sum(expected), n)
                self.assertEqual(max(expected), 3)

    def test_projectors(self):
        for tp in [False, True]:
            rows = features(tp)
            self.assertEqual(det(rows), F(1,4) if tp else 1)
            for i, coeff in enumerate(recover(rows)["projector_coefficients"]):
                for j, row in enumerate(rows):
                    self.assertEqual(sum(c*x for c,x in zip(coeff,row)), int(i==j))
            if tp:
                self.assertTrue(all(u+v == 1 for u,v,_,_ in rows))

    def test_uniform_ranges(self):
        for d in [4,5]:
            for k in range(2,101):
                for n in range(k*d-2,k*d+1):
                    sizes = blocks(n,d)
                    self.assertEqual(max(sizes), k)
                    self.assertTrue(min(sizes)>0 and sum(sizes)==n)

    def test_sharpness_and_collision(self):
        for t in [F(1,10**30),F(1,10**6),F(1),F(10**6)]:
            a = perturb(t)
            self.assertNotEqual(a["before"]["determinant"],0)
            self.assertEqual(a["after_distinct"]["determinant"], F(1,4))
            self.assertEqual(max(a["after_sizes"]),2*max(a["before_sizes"]))
            r = a["before"]["rows"]
            self.assertEqual(det([r[1]]+r[1:]), 0)


if __name__ == "__main__":
    unittest.main()

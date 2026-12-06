"""Isolated correctness checks for the discrete frontier comparison."""
from itertools import product
import unittest
import frontier as f


def point(name, side, ms, q, high=None):
    return f.Point(name,side,.9*ms,ms,1.1*ms,q,high or q)


class Check(unittest.TestCase):
    def setUp(self):
        self.p = [point('a','aspect',1,(3,2)), point('b','aspect',5,(1,2)),
                  point('c','control',2,(2,1)), point('d','control',3,(1,1))]

    def test_caps_cover_all_winner_pairs(self):
        def winners(row):
            return tuple(tuple((row[s] or {}).get('modes',[])) for s in f.SIDES)
        found = {winners(r) for r in f.thresholds(self.p)}
        expected = {winners(f.compare(self.p,q)) for q in product(range(5),repeat=2)} - {((),())}
        self.assertEqual(found,expected)
        r = f.compare(self.p,(3,2))
        self.assertEqual(r['control_over_aspect'],[1.8/1.1,2.,2.2/.9])
        self.assertLess(f.compare(self.p,(1,2))['control_over_aspect'][2],1)
        self.assertIsNone(f.compare(self.p,(1,1))['control_over_aspect'])

    def test_cost_preserves_tradeoffs(self):
        rows = f.budgets(self.p+[point('trade','aspect',6,(2,1))])
        self.assertFalse(rows[0]['control'])
        self.assertEqual(rows[-1]['aspect'],['b','trade'])
        self.assertEqual(rows[-1]['control'],['d'])

    def test_band_must_contain_whole_interval(self):
        p = self.p+[point('uncertain','control',.5,(0,0),(3,2))]
        rows = f.bands(('x','y'),p,dict(check=dict(lower=dict(x=1,y=1),upper=dict(x=3,y=2))))
        self.assertEqual(rows[0]['band']['control']['modes'],['c'])
        self.assertEqual(rows[0]['ceiling']['control']['modes'],['uncertain'])
        self.assertEqual(f.compare(p,(2,2))['control']['modes'],['c'])

    def test_invalid(self):
        for value in (float('nan'),-1,float('inf')):
            with self.assertRaises(ValueError):
                point('a','control',1,(value,1))
        with self.assertRaises(ValueError):
            f.bands(('x','y'),self.p,dict(missing=dict(upper=dict(x=3))))
        with self.assertRaises(ValueError):
            point('a','control',1,(2,1),(1,1))

    def test_town(self):
        fields,p,bounded = f.load()
        self.assertFalse(bounded)
        self.assertEqual(len(fields),14)
        self.assertNotIn('direct',{x.mode for x in p})
        self.assertEqual(len(p),8)
        self.assertTrue(all((x.best<=x.mean<=x.slow) for x in p))


if __name__=='__main__':
    unittest.main()

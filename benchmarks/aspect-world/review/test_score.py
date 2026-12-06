import unittest
import numpy as np
from score import timing,frontier,display,summary
class Tests(unittest.TestCase):
    def test_deadline_and_gap(self):
        t=timing([dict(begin_us=100,done_us=4100),dict(begin_us=4300,done_us=8300)])
        self.assertEqual(t['late'],1)
        self.assertAlmostEqual(t['mean'],4.1)
        with self.assertRaises(ValueError): timing([dict(begin_us=100,done_us=4100)]*2)
    def test_joint(self):
        def p(t,x,y,k):return dict(clock=dict(mean=t),space=dict(rms=x),change=dict(rms=y),tier=k)
        c=frontier([p(5,2,11,'a'),p(9,8,8,'b')])
        self.assertEqual(c['fastest']['8'],'b')
        self.assertEqual(c['fastest']['12'],'a')
        self.assertIsNone(c['best'][str(25/6)])
        self.assertEqual(c['best'][str(1000/60)],'b')
    def test_signed(self):
        self.assertEqual(summary(np.array([-510,255]))['extreme'],-510)
        self.assertEqual(display(np.array([-1.,0.,1.])).tolist(),[0,0,219])
if __name__=='__main__': unittest.main()

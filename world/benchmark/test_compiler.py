"""Check benchmark decisions and launch plumbing without new rendering."""
import contextlib, io, json, os, subprocess, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

sys.dont_write_bytecode=True
import compiler as c


def cell(name,first=1,warm=1,bound=0,peak=0,replayed=True):
    return [dict(room='first',mode=name,**r) for r in (
        dict(mean_ms=dict(launch_first=first,after_first=warm),plan=dict(max_bound=bound)),
        dict(pixels=[0,int(not replayed)]),
        dict(pair=0,delta_peak=[0,peak]),dict(pair=31,delta_peak=[0,0]))]


class CompilerSweep(unittest.TestCase):
    def test_sequence(self):
        a = c.np.array([[[0,255,0]]],dtype='u1')
        b = c.np.array([[[0,0,255]]],dtype='u1')
        with patch.object(c.run,'rgb',lambda x:x):
            q = c.sequence_error([a,b],[b,a],254)
            self.assertEqual(q,dict(peak=[255,510],peak_frame_xy=[0,0,0],changed=[2,1],above=[2,1],observations=[2,1]))
            self.assertEqual(c.sequence_error([a,b],[b,a],255)['above'],[0,0])

    def test_optical(self):
        self.assertEqual(c.optical_grid([4,0,1]),
            ['legacy','generic','O1@0','O2@0','O2@4','O2@1','geometry','bound_geometry','combined'])
        self.assertIn('--hard-rays', c.run.MODES['default'])
        self.assertNotIn('--hard-rays', c.run.MODES['legacy'])
        self.assertIn('--full-camera', c.run.MODES['generic'])
        self.assertIn('--math-effort', c.run.MODES['combined'])
        self.assertNotIn('--math-effort', c.run.MODES['O2@0'])
        rows = cell('legacy',warm=3)+cell('O2@1',warm=1,peak=1)+cell('combined',warm=.5)
        for r in rows:
            if r['mode']=='O2@1' and 'plan' in r:
                r['plan']['tolerance']=1
        for limit,winner in [(0,'legacy'),(1,'O2@1')]:
            with contextlib.redirect_stdout(io.StringIO()) as out:
                c.lifetime(rows,100,limit,1,True)
            self.assertEqual(json.loads(out.getvalue())['lowest_sampled_cost'],winner)

    def test_payback(self):
        q = dict(after_first=1,build_ms=5)
        base = dict(after_first=3)
        self.assertEqual(c.payback([q],[base])['poses_to_repay'],3)
        self.assertIsNone(c.payback([base],[q])['poses_to_repay'])

    def test_worker(self):
        rows = (cell('legacy',warm=3)+cell('merge',first=20)+cell('E1@0',peak=1)+
                cell('E2@0.005',bound=.001)+cell('unstable',replayed=False)+
                cell('unpaired')[:-1]+cell('query'))
        args = ['compiler','--rooms','first','--lifetimes','1','100']
        with tempfile.TemporaryDirectory() as d, patch.dict(os.environ,GODOT='test',ASPECT_SCRATCH=d), \
             patch.object(sys,'argv',args), patch.object(c,'references') as refs, \
             patch.object(c,'sweep',return_value=rows) as run, contextlib.redirect_stdout(io.StringIO()) as out:
            c.main(worker=True)
            refs.assert_called_once()
            self.assertEqual(len(run.call_args.args[2]),9)
        early,late = map(json.loads,out.getvalue().splitlines())
        self.assertEqual(set(early['predicted_total_ms']),{'legacy','merge'})
        self.assertEqual(early['lowest_sampled_cost'],'legacy')
        self.assertEqual(late['lowest_sampled_cost'],'merge')

    def test_failed_child_cleans_scratch(self):
        with tempfile.TemporaryDirectory() as d:
            env=dict(os.environ,GODOT='unused',BLENDER=str(Path(d)/'missing-blender'),TMPDIR=d)
            q=subprocess.run([sys.executable,'-B',c.SOURCE,'--rooms','first'],env=env,
                             capture_output=True,text=True)
            self.assertNotEqual(q.returncode,0)
            self.assertIn('missing-blender',q.stderr)
            self.assertFalse(list(Path(d).glob('aspect-check-*')))


if __name__=='__main__':
    unittest.main()

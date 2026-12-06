"""Small lifecycle checks, without persistent output."""
import sys
sys.dont_write_bytecode=True
import os,signal,subprocess,tempfile,time,unittest
from pathlib import Path
from unittest.mock import patch
import contextlib,io
import routine
sys.path.insert(0,str(routine.HERE.parent))
import budget

class Lifecycle(unittest.TestCase):
    def test_live_size(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            asset=root/'assets/imports'
            asset.mkdir(parents=True)
            (asset/'input').write_bytes(b'excluded')
            (root/'link').symlink_to(asset)
            sample=root/'new-output'
            sample.write_bytes(b'123')
            os.link(sample,root/'alias')
            self.assertEqual(budget.measure(root),3)
            sample.write_bytes(b'12345')
            self.assertEqual(budget.measure(root),5)

    def test_limit(self):
        with tempfile.TemporaryDirectory() as d, patch.object(budget,'ROOT',Path(d)):
            (Path(d)/'one').write_bytes(b'x')
            for addition,status in [(budget.LIMIT-1,0),(budget.LIMIT,1)]:
                with patch.object(sys,'argv',['budget','--additional',str(addition)]):
                    with contextlib.redirect_stdout(io.StringIO()):
                        self.assertEqual(budget.main(),status)

    def test_managed_exit_and_interrupt(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            sentinel=root/'unowned'
            sentinel.write_text('preserve')
            for interrupt,code_out in [(False,0),(False,17),(True,130)]:
                # Substitute a child that creates a partial artifact, then fails or waits.
                code="""import routine,sys
original=routine.execute
script=sys.argv[1]
def child(cmd,t):
    original([sys.executable,'-c',script,str(t)],t)
routine.execute=child
sys.argv[1:]=[]
sys.exit(routine.main())
"""
                script="import pathlib,sys,time; (pathlib.Path(sys.argv[1])/'partial').touch(); "
                script+='time.sleep(60)' if interrupt else f'sys.exit({code_out})'
                with subprocess.Popen([sys.executable,'-B','-c',code,script],cwd=routine.HERE,
                    env=dict(os.environ,TMPDIR=d),stderr=subprocess.PIPE,text=True) as proc:
                    if interrupt:
                        for _ in range(200):
                            if list(root.glob('aspect-check-*/partial')): break
                            time.sleep(.025)
                        self.assertTrue(list(root.glob('aspect-check-*/partial')))
                        proc.send_signal(signal.SIGTERM)
                    _,err=proc.communicate(timeout=10)
                    self.assertEqual(proc.returncode,code_out,err)
                self.assertEqual(list(root.iterdir()),[sentinel])
                self.assertEqual(sentinel.read_text(),'preserve')

if __name__=='__main__': unittest.main()

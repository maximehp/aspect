"""Share byte-identical native builds inside one disposable multi-scene test only."""
import sys
sys.dont_write_bytecode=True
import subprocess,shlex,shutil,datetime
import spatialopt as s
def cache(d):
    def build(args,*,check):
        e=args[1].parent
        s.need(check and args==['sh',e/'build.sh'],'unexpected compiler')
        h={k:v for k,v in s.run.files(e).items() if not k.endswith('.metal')}
        dest=d/s.v.comparison.fingerprint(h)
        if dest.exists():shutil.copy2(dest,e/'world')
        else:
            subprocess.run(args,check=True)
            shutil.copy2(e/'world',dest)
    def prepare(e):
        src=s.run.WORLD/'engine';h=s.run.files(src)
        e.mkdir(parents=True)
        for k in h:shutil.copy2(src/k,e/k)
        s.need(h==s.run.files(e)==s.run.files(src),'source changed')
        build(['sh',e/'build.sh'],check=True)
        s.run.put(e/'freeze.json',dict(source=h,binary=s.run.sha(e/'world')))
    s.M.cached_build=build;s.run.build=prepare
def batch(d):
    script='import spatialopt_batch as b,sys;b.cache(b.s.Path(sys.argv.pop(1)));sys.exit(b.s.scratch.managed(b.s.main))'
    for line in sys.stdin:
        args=shlex.split(line,comments=True)
        if args:print(datetime.datetime.now().isoformat(),args,flush=True)
        if args:subprocess.run([sys.executable,'-B','-c',script,d,*args],check=True)
if __name__=='__main__':sys.exit(s.scratch.managed(batch))

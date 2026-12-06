"""Launch a disposable Godot project with the Aspect viewport adapter."""
import argparse, hashlib, importlib.util, os, secrets, shutil, signal, subprocess, sys, tempfile, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORLD = HERE.parents[1]
ROOT = WORLD.parent
REV = '2afdbf6102e56e429d5b50937876d285e825c489'
DIGEST = 'e0c4ee4e7b27cf937da953acba2081d6fa8b7fe4ce768849be8344f5caec3c28'
URL = f'https://codeload.github.com/thearst3rd/godot4-marble-game/zip/{REV}'
GODOT = Path('Godot.app/Contents/MacOS/Godot')
def run(args, **kw):
    subprocess.run(list(map(str,args)),check=True,**kw)

def acquire(cache,need_game,need_godot):
    cache.mkdir(parents=True,exist_ok=True,mode=0o700)
    z=cache/'game.zip'
    if need_game:
        if not z.exists():
            with tempfile.TemporaryDirectory(dir=cache) as td:
                tmp=Path(td)/z.name
                run(['curl','-fLsS',URL,'-o',tmp])
                if hashlib.sha256(tmp.read_bytes()).hexdigest()!=DIGEST: raise ValueError('game digest mismatch')
                tmp.replace(z)
        if hashlib.sha256(z.read_bytes()).hexdigest()!=DIGEST: raise ValueError('game digest mismatch')
    if need_godot:
        if not (cache/GODOT).exists():
            with tempfile.TemporaryDirectory(dir=cache) as td:
                run(['bash',ROOT/'benchmarks/aspect-world/third-party/acquire.sh'],cwd=td)
                (Path(td)/'Godot.app').rename(cache/'Godot.app')
        run(['codesign','--verify','--deep','--strict',cache/'Godot.app'])
        if not subprocess.check_output([cache/GODOT,'--version'],text=True).strip().startswith('4.7.2.stable.official.ed1daf0bf'):
            raise ValueError('unexpected Godot version')

def launch(work,a,extra):
    cache=a.cache.resolve()
    if not a.game or not a.godot: acquire(cache,not a.game,not a.godot)
    engine=(a.godot or cache/GODOT).resolve()
    project=work/'project'
    session=work/'session'
    session.mkdir(mode=0o700)
    if a.game:
        shutil.copytree(a.game,project,ignore=shutil.ignore_patterns('.godot','.git'))
    else:
        with zipfile.ZipFile(cache/'game.zip') as z: z.extractall(work)
        (work/('godot4-marble-game-'+REV)).rename(project)
    world=None
    if not a.native and a.mode=='aspect':
        if a.world: world=a.world.resolve()
        else:
            src=work/'engine'
            src.mkdir()
            for f in (WORLD/'engine').iterdir():
                if f.is_file() and f.suffix in ('.mm','.metal','.h','.sh'): shutil.copy2(f,src)
            run(['sh',src/'build.sh'])
            world=src/'world'
    names=[('AspectHost','host.gd')]
    if a.check_menu: names.append(('MenuCheck','menu_check.gd'))
    if a.qa:
        names.append(('AspectQA','qa.gd'))
        prep=HERE/'prepare.py'
        if prep.exists():
            spec=importlib.util.spec_from_file_location('prepare',prep)
            mod=importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            mod.prepare(project)
    for _,f in names:
        target=project/('aspect_'+f)
        if target.exists(): raise FileExistsError(target)
        shutil.copy2(HERE/f,target)
    cfg=project/'project.godot'
    lines=cfg.read_text().splitlines()
    if '[autoload]' not in lines: lines+=['','[autoload]']
    i=lines.index('[autoload]')+1
    while i<len(lines) and not lines[i].lstrip().startswith('['): i+=1
    lines[i:i]=[f'{n}="*res://aspect_{f}"' for n,f in names]+['']
    cfg.write_text('\n'.join(lines)+'\n')
    env=dict(os.environ,ASPECT_KEEP_PACKET=str(int(bool(a.work))),ASPECT_SESSION=str(session),ASPECT_MODE=a.mode,ASPECT_WORLD=str(world or ''),
             ASPECT_NATIVE=str(int(a.native)),ASPECT_SOURCE=str(WORLD/'engine'),
             ASPECT_TOKEN=secrets.token_hex(32),HOME=str(work/'home'))
    Path(env['HOME']).mkdir()
    # Import in an isolated copy. Keep the game's own renderer settings except
    # the common Metal driver, native gameplay dimensions and benchmark pacing.
    common=[engine,'--path',project,'--rendering-driver','metal']
    print("Importing disposable game copy...",flush=True)
    run([*common,'--editor','--quiet','--import','--audio-driver','Dummy','--display-driver','headless','--log-file',session/'import.log'],env=env)
    if a.native: run(['sh',HERE/'native/build.sh',engine,project])
    args=[*common,'--resolution','1280x720','--log-file',session/'game.log']
    if a.qa: args+=['--fixed-fps','60','--disable-vsync','--audio-driver','Dummy']
    print("Launching "+a.mode+"...",flush=True)
    run([*args,'--',*extra],env=env)
    if (session/'failure').exists(): raise RuntimeError((session/'failure').read_text())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['godot','aspect'],default='aspect')
    for name in ('work','game','godot','world'): p.add_argument('--'+name,type=Path)
    p.add_argument('--cache',type=Path,default=Path.home()/'Library/Caches/Aspect/Godot-4.7.2')
    p.add_argument('--native',action='store_true',help='use the in-process Metal bridge')
    p.add_argument('--check-menu',action='store_true',help='exercise level menus and restart')
    p.add_argument('--qa',action='store_true',help='forward remaining arguments to the comparison harness')
    a,extra=p.parse_known_args()
    if a.native and (a.mode!="aspect" or a.world): p.error("--native requires Aspect without --world")
    if a.check_menu and a.qa: p.error("choose a single check")
    if extra and not a.qa: p.error('unexpected arguments')
    signal.signal(signal.SIGTERM,lambda *_:sys.exit(143))
    signal.signal(signal.SIGHUP,lambda *_:sys.exit(129))
    if a.work:
        a.work.mkdir(parents=True,exist_ok=True)
        launch(a.work.resolve(),a,extra)
    else:
        with tempfile.TemporaryDirectory(prefix='aspect-live-') as td: launch(Path(td),a,extra)
if __name__=='__main__':main()

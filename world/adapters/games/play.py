"""Launch Adrian Bednarek's original game in a disposable project copy."""
import argparse, hashlib, json, os, shutil, signal, subprocess, sys, tempfile, time, zipfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
AD=HERE.parent/'godot'
sys.dont_write_bytecode=True
sys.path.insert(0,str(AD))
import launch
REV='6d3752547aafc8ec8cd935e08c65e5285e439fa0'
NAME='I_am_good-horror3D_game'
URL=f'https://codeload.github.com/AdrianBednarek1/{NAME}/zip/{REV}'
SHA='73a9331c4af1cfeb6a813a8e6b9378379752f29e84e9f658ce066401f915e00b'
CACHE=Path.home()/'Library/Caches/Aspect'
GDIR=CACHE/'Godot-4.7.2'
LEVEL='res://scenes/glavne_scene/level1.tscn'
SAMPLES=(0,1,145,146,228,229,245,246,260,261,275,276,290,291)

def run(*cmd,**kw):
    subprocess.run([str(x) for x in cmd],check=True,**kw)

def game():
    dest=CACHE/('I-am-good-'+REV)
    if not dest.is_dir():
        with tempfile.TemporaryDirectory(dir=CACHE) as d:
            z=Path(d)/'game.zip'
            run('curl','-fLsS',URL,'-o',z)
            if hashlib.sha256(z.read_bytes()).hexdigest()!=SHA:raise ValueError('game digest mismatch')
            root=NAME+'-'+REV+'/'
            with zipfile.ZipFile(z) as f:
                for n in f.namelist():
                    if n==root+'LICENSE' or n.startswith(root+'iam-good/') and not n.lower().endswith(('.tmp','.rar','.mpeg')):
                        f.extract(n,d)
            (Path(d)/root).rename(dest)
    return dest/'iam-good'

def setup(work,source=None,qa=False,install=True):
    launch.acquire(GDIR,False,True)
    godot=GDIR/launch.GODOT
    p=work/'project'
    shutil.copytree(source or game(),p,ignore=shutil.ignore_patterns('.git','.godot'))
    if qa:
        # Only QA substitutes the playback completion clock. Audio runs in wall time.
        f=p/'scripts/Svetiljka_objekt.gd'
        s=f.read_text()
        if s.count('await audio_stream_player_3d.finished')!=1:raise ValueError('unexpected pickup')
        f.write_text(s.replace('await audio_stream_player_3d.finished','await get_tree().create_timer(POKUPI_ITEM.get_length()).timeout'))
    cfg=p/'project.godot'
    for name,role in [('size','NativeSize')]+([('route','GameProbe')] if qa else []):
        file='aspect_'+name+'.gd'
        shutil.copyfile(HERE/(name+'.gd'),p/file)
        cfg.write_text(cfg.read_text().replace('[autoload]','[autoload]\n'+role+'="*res://'+file+'"'))
    run(godot,'--path',p,'--headless','--import','--log-file',work/'import.log',stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    if install:run(sys.executable,'-B',AD/'install.py','install',p,'--enable','--godot',godot)
    return p

def command(project,out,mode,qa=False,swap=True,capture=False,movie=False,count=296):
    env=dict(os.environ,ASPECT_SESSION=str(out),ASPECT_MODE='godot' if mode in ('original','audit') else 'aspect',
             ASPECT_NATIVE='1',ASPECT_NATIVE_ONLY=str(int(mode=='original')),ASPECT_KEEP_PACKET=str(int(capture)),
             ASPECT_LIGHTING='physical' if mode=='physical' else 'authored')
    env['ASPECT_HARD_RAYS']='1' if mode=='hard' else '0'
    args=[str(GDIR/launch.GODOT),'--path',str(project),'--rendering-driver','metal','--windowed','--resolution','1280x720',
          '--log-file',str(out/'run.log')]
    if qa:
        env.update(GAME_QA=str(out),GAME_CAPTURE=str(int(capture)),GAME_MOVIE=str(int(movie)),GAME_COUNT=str(count),
                   GAME_SWAP=str(int(swap)),GAME_SAMPLES=','.join(map(str,SAMPLES)))
        args+=['--fixed-fps','30','--disable-vsync','--audio-driver','Dummy','--quit-after',str(count*2+80),LEVEL]
    return args,env

def install_block(root,project):
    # Only alter the disposable project. Keep the cached plugin and upstream assets intact.
    stage=root/'blocked'
    py=[sys.executable,'-B']
    subprocess.run(py+[HERE/'block.py',HERE.parents[1],stage],check=True)
    subprocess.run(py+[AD/'install.py','uninstall',project],check=True)
    subprocess.run(py+[stage/'world/adapters/godot/install.py','install',project,
                       '--enable','--godot',GDIR/launch.GODOT],check=True)

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--mode',choices=['original','aspect','physical','shadows','hard'],default='hard')
    a.add_argument('--check-menu',action='store_true')
    opt=a.parse_args()
    mode=opt.mode
    if mode=='hard':
        print('Hard rays can leave rooms nearly black because opaque fixtures block the game lights. '
              'Use --mode aspect for authored lighting or --mode original for Godot.',flush=True)
    with tempfile.TemporaryDirectory(prefix='aspect-house-') as d:
        root=Path(d)
        print('Preparing a disposable game project. First use downloads the pinned game and Godot.',flush=True)
        p=setup(root,install=mode!='original')
        if mode=='shadows':
            print('Experimental direct shadows override the authored light visibility. Some gameplay cues become much darker.',flush=True)
            install_block(root,p)
        if opt.check_menu:
            shutil.copyfile(HERE/'menu.gd',p/'aspect_menu.gd')
            cfg=p/'project.godot'
            cfg.write_text(cfg.read_text().replace('[autoload]','[autoload]\nMenuProbe="*res://aspect_menu.gd"'))
        args,env=command(p,root,mode)
        # The original control has no Aspect plugin. Both get identical resolution.
        with (root/'console').open('w') as f:
            try:subprocess.run(args,env=env,check=True,stdout=f,stderr=f,timeout=150 if opt.check_menu else None)
            except subprocess.CalledProcessError:
                print((root/'console').read_text(errors='replace')[-2000:],file=sys.stderr)
                raise
        if opt.check_menu:
            if 'MENU TO NATIVE GAME PASSED' not in (root/'console').read_text(errors='replace'):raise RuntimeError('menu smoke incomplete')
            print(mode,'menu click reached eight native gameplay frames')
        if (root/'failure').exists():raise RuntimeError((root/'failure').read_text())

if __name__=='__main__':
    for sig in (signal.SIGTERM,signal.SIGHUP):signal.signal(sig,lambda *_:sys.exit(143))
    main()

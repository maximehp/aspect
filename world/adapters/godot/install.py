"""Install a self-contained local editor plugin. Close Godot for CLI changes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parents[1] / 'engine'
GODOT = Path.home() / 'Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot'
ENTRY = 'AspectHost="*res://addons/aspect/host.gd"'
MANIFEST = '.aspect-package.json'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def register(cfg, enabled):
    data = cfg.read_bytes().decode()
    nl = '\r\n' if '\r\n' in data else '\n'
    lines = data.splitlines(keepends=True)
    found = [i for i, line in enumerate(lines) if re.match(r'^\s*AspectHost\s*=', line)]
    names={ENTRY}
    uid=cfg.parent/'addons/aspect/host.gd.uid'
    if uid.is_file() and not uid.is_symlink():
        names.add('AspectHost="*'+uid.read_text().strip()+'"')
    if any(lines[i].strip() not in names for i in found):
        raise ValueError('A different AspectHost already exists')
    if 'res://addons/aspect/plugin.cfg' in data:
        raise ValueError('Disable Aspect in Project Settings > Plugins first')
    if bool(found) == enabled:
        return
    if enabled:
        pos = next((i for i,s in enumerate(lines) if s.strip()=='[autoload]'),None)
        if pos is None:
            lines.append(nl+'[autoload]'+nl+ENTRY+nl)
        else:
            lines.insert(pos+1,nl+ENTRY+nl)
    else:
        del lines[found[0]]
    with tempfile.NamedTemporaryFile(dir=cfg.parent,delete=False) as f:
        tmp=Path(f.name)
        f.write(''.join(lines).encode())
    try:
        shutil.copymode(cfg,tmp)
        os.replace(tmp,cfg)
    finally:
        tmp.unlink(missing_ok=True)


def install(addon, godot):
    if addon.exists():
        raise FileExistsError(f'Refusing to overwrite {addon}')
    addon.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=addon.parent) as tmp:
        a=Path(tmp)/'aspect'
        native=a/'runtime'
        native.mkdir(parents=True)
        # Keep the editor's recursive extension scanner away from runtime code.
        (native/'.gdignore').touch()
        subprocess.run(['sh',HERE/'native/build.sh',godot,native],check=True)
        ext=native/'aspect.gdextension'
        ext.write_text(ext.read_text().replace('res://libaspect.dylib','res://addons/aspect/runtime/libaspect.dylib'))
        (native/'aspect_bridge.gd').rename(a/'aspect_bridge.gd')
        for name in ('host.gd','plugin.cfg','plugin.gd','NOTICE.txt'):
            shutil.copy2(HERE/name,a/name)
        for source in [*ENGINE.glob('*.metal'), ENGINE/'shared.h']:
            shutil.copy2(source,native/source.name)
        files={str(p.relative_to(a)):digest(p) for p in a.rglob('*') if p.is_file()}
        (a/MANIFEST).write_text(json.dumps(files,sort_keys=True))
        a.rename(addon)


def verify(addon,remove=False):
    marker=addon/MANIFEST
    if not marker.is_file() or marker.is_symlink():
        raise ValueError('No installation marker')
    files=json.loads(marker.read_text())
    permitted=set(files)|{MANIFEST}|{f+'.uid' for f in files if f.endswith('.gd')}
    for p in addon.rglob('*'):
        name=str(p.relative_to(addon))
        if p.is_symlink() or (name!='runtime' and name not in permitted):
            raise ValueError(f'Unexpected extra path {p}. Move it out before changing installation.')
    for name,sha in files.items():
        p=addon/name
        if not p.resolve().is_relative_to(addon) or digest(p)!=sha:
            raise ValueError(f'Modified file {p}. Preserve edits first.')
    if remove:
        for p in sorted(addon.rglob('*'),reverse=True):
            p.rmdir() if p.is_dir() else p.unlink()
        addon.rmdir()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=('install','enable','disable','uninstall'))
    ap.add_argument('project',type=Path)
    ap.add_argument('--godot',type=Path,default=GODOT)
    ap.add_argument('--enable',action='store_true',help='register autoload directly during install')
    args=ap.parse_args()
    root=args.project.resolve()
    cfg=root/'project.godot'
    addon=root/'addons/aspect'
    if not cfg.is_file() or cfg.is_symlink() or addon.parent.is_symlink() or addon.is_symlink():
        ap.error('expected a local Godot project with no linked installation paths')
    if args.action=='install':
        install(addon,args.godot.resolve())
        if args.enable: register(cfg,True)
    elif args.action=='disable':
        register(cfg,False)
    elif args.action=='enable':
        verify(addon)
        register(cfg,True)
    else:
        verify(addon)
        register(cfg,False)
        verify(addon,True)
    print(args.action,addon)


if __name__=='__main__': main()

"""Exercise the installed plugin on pinned Marble in a disposable project."""
import argparse
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import zipfile

sys.dont_write_bytecode = True
import launch

HERE = Path(__file__).resolve().parent
EDITOR_TEST = '''@tool
extends EditorPlugin

func _enter_tree():
    call_deferred("test")

func test():
    await get_tree().create_timer(1.5).timeout
    var want = OS.get_environment("CHECK_PLUGIN") == "on"
    EditorInterface.set_plugin_enabled("aspect", want)
    if EditorInterface.is_plugin_enabled("aspect") != want or ClassDB.class_exists("AspectMetal"):
        get_tree().quit(4)
        return
    if ProjectSettings.has_setting("autoload/AspectHost") != want:
        get_tree().quit(5)
        return
    # Godot schedules the project settings write after a toggle. Allow it to flush.
    await get_tree().create_timer(2.0).timeout
    print("Editor toggle passed")
    get_tree().quit()
'''


def check(root, package):
    cache = Path.home()/'Library/Caches/Aspect/Godot-4.7.2'
    launch.acquire(cache, True, True)
    godot = cache/launch.GODOT
    with zipfile.ZipFile(cache/'game.zip') as game:
        game.extractall(root)
    project = root/('godot4-marble-game-'+launch.REV)
    addon = project/'addons/aspect'
    home = root/'home'
    home.mkdir()
    env = {k:v for k,v in os.environ.items() if not k.startswith('ASPECT_')}
    env['HOME'] = str(home)

    def invoke(*args, token='', **extra):
        result = subprocess.run(args, cwd=root, env=dict(env, **extra),
                                capture_output=True, text=True, timeout=150)
        if result.returncode or token not in result.stdout or 'SCRIPT ERROR' in result.stderr:
            raise RuntimeError((result.stdout+result.stderr)[-4000:])
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        if token:
            print(token)

    def cli(action):
        invoke(sys.executable, HERE/'install.py', action, project, '--godot', godot)

    if package:
        shutil.copytree(package, addon)
    else:
        cli('install')
    cli('enable')
    cli('disable')
    verify = project/'addons/verify'
    verify.mkdir()
    (verify/'plugin.cfg').write_text('[plugin]\nname="Check"\ndescription="Test"\nauthor="Aspect"\nversion="1"\nscript="verify.gd"\n')
    (verify/'verify.gd').write_text(EDITOR_TEST)
    shutil.copy2(HERE/'menu_check.gd', project/'check.gd')
    cfg = project/'project.godot'
    cfg.write_text(cfg.read_text().replace('[autoload]', '[autoload]\nMenuCheck="*res://check.gd"'))
    game = [godot, '--path', project, '--log-file', root/'game.log']
    invoke(*game, '--headless', '--editor', '--import')
    cfg.write_text(cfg.read_text()+'\n[editor_plugins]\nenabled=PackedStringArray("res://addons/verify/plugin.cfg")\n')
    editor = game+['--headless', '--editor', '--quit-after', '600']
    invoke(*editor, CHECK_PLUGIN='on', token='Editor toggle passed')
    invoke(*game, '--rendering-driver', 'metal', '--resolution', '1280x720', '--audio-driver', 'Dummy',
           '--disable-vsync', '--quit-after', '500', token='Menu, four level loads, pause, resume, restart and exit passed')
    invoke(*editor, CHECK_PLUGIN='off', token='Editor toggle passed')
    cli('uninstall')
    if addon.exists() or 'AspectHost=' in cfg.read_text():
        raise RuntimeError('Plugin survived removal')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--package', type=Path, help='copy a built addons/aspect instead of compiling')
    args = parser.parse_args()
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, signal.default_int_handler)
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp), args.package)

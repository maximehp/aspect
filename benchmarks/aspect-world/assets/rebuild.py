"""Reconstruct distributed development inputs in scratch and verify every byte."""
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request

from presets import build

HERE = Path(__file__).resolve().parent
TOWN = ('https://raw.githubusercontent.com/godotengine/godot-demo-projects/'
        '281a99f02178db944bcddef39aa694e3bfbe354a/3d/truck_town/')
ROOMS = 'https://benedikt-bitterli.me/resources/mitsuba/'


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def rebuild(root):
    hashes = {}
    for line in (HERE/'SOURCE-SHA256').read_text().splitlines():
        expected, name = line.split()
        path = root/name
        hashes[path.name] = expected
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix == '.md':
            if digest(HERE/name) != expected:
                raise ValueError(f'Notice differs for {name}')
            continue
        url = TOWN + 'town/model/' + name.removeprefix('source/town/') if name.startswith('source/town/') else ROOMS + path.name
        with urllib.request.urlopen(url, timeout=90) as response, path.open('xb') as out:
            shutil.copyfileobj(response, out)
        if digest(path) != expected:
            raise ValueError(f'Download differs for {name}')
    for scene, archive in [('first', 'living-room'), ('second', 'kitchen')]:
        build(archive, root/scene, hashes[archive+'.zip'], root/'source')
    subprocess.run([sys.executable, HERE/'import_gltf.py', root/'source/town/town_model.gltf',
                    root/'town_view', *'--eye 7 11 -53 --target -13 3 -71 --scale 9 --move-node 12 --move-node 15 --move-node 18'.split()], check=True)
    for scene in ('first', 'second', 'town_view'):
        subprocess.run(['diff', '-rq', HERE/scene, root/scene], check=True)
        print(scene, 'matched')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        rebuild(Path(tmp))

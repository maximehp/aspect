"""Instrument only the temporary QA copy. Leave interactive game code untouched."""
from pathlib import Path

def prepare(project):
    path = Path(project)/'src/objects/gem.gd'
    text = path.read_text()
    clock = 'Time.get_ticks_msec()'
    if text.count(clock) != 1:
        raise ValueError('Review game clock before comparing builds')
    path.write_text(text.replace(clock, 'int(Engine.get_process_frames()*1000.0/60.0)'))

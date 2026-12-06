"""Check point-map cutout traversal in a built World player. No external assets."""
import json
import math
from pathlib import Path
import struct
import sys

here = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(here.parent / 'benchmark'))
from scratch import execute, managed


def check(root):
    # A light at the origin looks along +Z through 80 rejected layers.
    # Move an accepted cutout behind the wall, in front of the stack and
    # exactly onto a rejected layer. Equality at the cutoff must pass.
    vertices, draws = bytearray(), []
    for material, obj, depths in [(0, 0, [1+i/64 for i in range(80)]),
                                  (1, 1, [3]), (2, 0, [4])]:
        draws.append(dict(first=len(vertices)//32, count=3*len(depths),
                          material=material, object=obj))
        for z in depths:
            for x, y in [(-1, -1), (1, -1), (0, 1)]:
                vertices.extend(struct.pack('<8f', x, y, z, 0, 0, -1, 0, 0))
    (root/'vertices.bin').write_bytes(vertices)
    (root/'indices.bin').write_bytes(b''.join(struct.pack('<I', i) for i in range(len(vertices)//32)))
    materials = [dict(base=[1, 1, 1, alpha], metallic=0, roughness=1, cutoff=cut)
                 for alpha, cut in [(0, .5), (.5, .5), (1, -1)]]
    scene = root/'scene.json'
    scene.write_text(json.dumps(dict(materials=materials, draws=draws)))
    zero = [0, 0, 0]
    frames = [dict(eye=zero, forward=[0, 0, 1], right=[1, 0, 0], up=[0, 1, 0],
                   lights=[dict(position=zero, power=[1]*3)], ambient=zero, tint=[1]*3,
                   offsets=[zero, [0, 0, dz]]) for dz in (0, 2, -2.5, -2)]
    (root/'frames.json').write_text(json.dumps(frames))
    for mode in ('layered', 'query-maps'):
        out = root/mode
        execute([str(here/'world'), '--legacy-packet','--scene', str(scene), '--out', str(out),
                 '--'+mode, '--shadow-size', '128', '--save-depth'], root)
        for i, z in enumerate((3, 4, .5, 1)):
            data = (out/f'{i:06}.depth').read_bytes()
            depth = struct.unpack_from('<f', data, 4*((4*128+64)*128+64))[0]
            if not math.isclose(depth, .02/z, rel_tol=2e-6) or struct.unpack_from('<f', data)[0]:
                raise ValueError(f'{mode} pose {i} expected +Z depth {.02/z} and +X miss, got {depth}')
    # At a shared depth the first admitted primitive wins. Contrasting
    # emissive materials isolate ownership from illumination differences.
    frames[0]['offsets'][1][2] = 1
    frames[0]['lights'][0]['power'] = zero
    (root/'frames.json').write_text(json.dumps(frames[:1]))
    materials[1]['emissive'] = [1, 0, 0]
    materials[2]['emissive'] = [0, 1, 0]

    def image(name, order, *flags):
        scene.write_text(json.dumps(dict(materials=materials, draws=[draws[i] for i in order])))
        out = root/name
        execute([str(here/'world'), '--legacy-packet','--scene', str(scene), '--out', str(out),
                 '--auto', '--reflect', '--shadow-size', '128', '--capture', *flags], root)
        # Compare encoded scanlines from the same ImageIO writer, ignoring metadata.
        data = (out/'000000.png').read_bytes()
        pos, pixels = 8, bytearray()
        while pos < len(data):
            size = int.from_bytes(data[pos:pos+4], 'big')
            if data[pos+4:pos+8] == b'IDAT':
                pixels.extend(data[pos+8:pos+8+size])
            pos += size+12
        if not pixels:
            raise ValueError('empty PNG')
        return pixels

    red = image('red', [0, 1])
    green = image('green', [0, 2])
    if (red == green or image('auto', [0, 1, 2]) != red
            or image('override', [0, 2, 1], '--query-maps', '--full-camera') != green):
        raise ValueError('equal-depth winner changed')
    print('Moving cutout depth and coincident camera ownership passed.')


if __name__ == '__main__':
    sys.exit(managed(check))

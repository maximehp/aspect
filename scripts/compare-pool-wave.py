# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "matplotlib"]
# ///
"""Compare independently simulated traces on a common clock, with no phase adjustment."""
import argparse
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


STEP = .03
TIME = STEP * np.arange(1, 361)
DRIVE = TIME <= .720001
RETURN = (TIME >= 3.5) & (TIME <= 9.5)
LOADS = ('force_x', 'force_y', 'torque')
GAUGES = ('near', 'across', 'wall', 'cork_water', 'cork')


def raw(path):
    data = np.genfromtxt(path, names=True, delimiter=',')
    assert np.all(np.isfinite(data.view(np.float64))) and np.all(np.diff(data['time']) > 0), path
    return data


def sample(data, times=TIME):
    t = np.r_[0., data['time']]
    assert t[-1] >= times[-1] - 1e-8
    values = {}
    for key in data.dtype.names[1:]:
        if key in LOADS:
            # Loads are interval averages. Interpolate impulse, then difference it.
            impulse = np.r_[0., np.cumsum(np.diff(t) * data[key])]
            values[key] = np.diff(np.interp(np.r_[0., times], t, impulse)) / STEP
        else:
            values[key] = np.interp(times, t, np.r_[0., data[key]])
    return values


def difference(a, b):
    return {key: v - b[key] for key, v in a.items()}


def relative_error(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def feature(a, low, high, sign):
    pick = np.flatnonzero((TIME >= low) & (TIME <= high))
    idx = pick[np.argmax(sign * a[pick])]
    return {'mm': float(1000 * a[idx]), 's': float(TIME[idx])}


def main(directory, output):
    def read(name):
        return raw(directory / (name + '.csv'))

    pairs = {'reference': ('p2-12-.52', 'p2-24-.52'),
             'aspect': ('draft12', 'draft24'), 'previous': ('a12', 'a24')}
    # Optional diagnostics preserve earlier iterations without making them
    # prerequisites for reproducing the primary measurements.
    for name, files in {
        'reference_mesh_065': ('p2-12-.65', 'p2-24-.65'),
        'reference_mesh_083': ('p2-12-.83', 'p2-24-.83'),
        'aspect_before_draft': ('fix12', 'fix24'),
        'aspect_before_pressure_derivative': ('panel-final12', 'panel-final24'),
        'aspect_cutoff_8': ('b-12-8', 'b-24-8')
    }.items():
        if all((directory / (f + '.csv')).exists() for f in files):
            pairs[name] = files
    records, absolute, echoes = {}, {}, {}
    bundle = {'time_s': TIME}
    for name, files in pairs.items():
        data = [read(f) for f in files]
        short, long = map(sample, data)
        echo = difference(short, long)
        absolute[name], echoes[name] = short, echo
        records[name] = {
            'drive_peak_abs_common_bin': {k: float(max(abs(short[k][DRIVE]))) for k in LOADS},
            'native_peak_horizontal_N': float(max(abs(data[0]['force_x']))),
            'held_peak_abs_horizontal_3p5_to_9p5_N': float(max(abs(short['force_x'][RETURN]))),
            'far_wall_peak_abs_horizontal_3p5_to_9p5_N': float(max(abs(echo['force_x'][RETURN]))),
            'wall_crest': feature(short['wall'], 3.6, 4.2, 1),
            'near_paddle_return_trough': feature(echo['near'], 6.6, 7.25, -1),
            'cork_return_crest': feature(echo['cork'], 8.5, 9.25, 1),
            'total_peak_abs_cork_mm': float(1000 * max(abs(short['cork']))),
            'drive_load_relative_rms': {k: relative_error(short[k][DRIVE], absolute['reference'][k][DRIVE]) for k in LOADS},
            'return_relative_rms': {k: relative_error(echo[k][RETURN], echoes['reference'][k][RETURN]) for k in (*GAUGES, 'force_x')},
        }
        if name in ('reference', 'aspect', 'previous'):
            for wall, values in [(12, short), (24, long)]:
                for key, series in values.items():
                    bundle[f'{name}_{wall}_{key}'] = series
    report = {'pool_m': [12, 5, 2], 'cork_xz_m': [8.4, 3.55], 'stroke_m': .1,
              'paddle_held_from_s': .72, 'end_s': 10.8, 'comparison_bin_s': STEP,
              'echo_definition': '12 m pool minus same stroke, observer and body positions in 24 m pool',
              'reference': 'Quadratic tetrahedra, 0.015 s, 3 poses, mesh multiplier 0.52',
              'aspect': '1990 paddle panels, 503/998 surface modes in 12/24 m, 5 poses, 0.01 s',
              'return_window_s': [3.5, 9.5], 'records': records}
    quiet = read('quiet')
    report['quiet_reference_max_abs'] = {k: float(max(abs(quiet[k]))) for k in quiet.dtype.names[1:]}
    assert not any(report['quiet_reference_max_abs'].values())
    browser, full = read('browser'), read('draft12')
    assert np.allclose(browser['time'], full['time'], atol=1e-9, rtol=0)
    report['packed_runtime_max_abs_vs_full'] = {k: float(max(abs(browser[k] - full[k]))) for k in browser.dtype.names[1:]}
    if (directory / 'p2-36-.65.csv').exists() and 'reference_mesh_065' in records:
        control = difference(sample(read('p2-24-.65')), sample(read('p2-36-.65')))
        report['extended_control_24_minus_36_mm'] = {
            k: {'max_abs': float(max(abs(control[k][RETURN])) * 1000),
                'rms': float(np.sqrt(np.mean(control[k][RETURN]**2)) * 1000)} for k in GAUGES}
    for name, default in [('time-pose', 'p2-12-.83'), ('blade-fine', 'p2-12-.52')]:
        if (directory / (name + '.csv')).exists() and (directory / (default + '.csv')).exists():
            a, b = [sample(read(f), TIME[DRIVE]) for f in (name, default)]
            report[name] = {'compared_with': default, 'drive_load_relative_rms': {k: relative_error(a[k], b[k]) for k in LOADS},
                            'peak_abs_drive': {k: float(max(abs(a[k]))) for k in LOADS},
                            'aspect_drive_load_relative_rms': {k: relative_error(absolute['aspect'][k][DRIVE], a[k]) for k in LOADS}}
    output.mkdir(exist_ok=True, parents=True)
    (output / 'pool-wave-comparison.json').write_text(json.dumps(report, indent=2) + '\n')
    with gzip.GzipFile(output / 'pool-wave-traces.csv.gz', 'wb', mtime=0) as f:
        np.savetxt(f, np.column_stack(list(bundle.values())), fmt='%.10g', delimiter=',', header=','.join(bundle), comments='')
    fig, axes = plt.subplots(2, 2, figsize=(10, 5.7), layout='constrained')
    for ax, title, key, limits, is_echo in [
            (axes[0, 0], 'Horizontal water force on the paddle', 'force_x', (0, .9), False),
            (axes[0, 1], 'Surface at the far wall', 'wall', (2.5, 5), False),
            (axes[1, 0], 'Returning wave near the paddle', 'near', (5.5, 8.5), True),
            (axes[1, 1], 'Cork lift caused by the far wall', 'cork', (6, 9.5), True)]:
        for name, color, style in [('reference', '#233b4c', '-'), ('aspect', '#bc4a21', '--')]:
            y = (echoes if is_echo else absolute)[name][key]
            label = 'Independent 3D solve' if name == 'reference' else 'Aspect'
            shown = (TIME >= limits[0] - STEP) & (TIME <= limits[1] + STEP)
            if key == 'force_x':
                edges = np.r_[TIME[shown][0] - STEP, TIME[shown]]
                ax.stairs(y[shown], edges, baseline=None, linestyle=style, color=color, lw=1.7, label=label)
            else:
                ax.plot(TIME[shown], y[shown] * 1000, style, color=color, lw=1.7, label=label)
        ax.set(xlim=limits, xlabel='Time from start of stroke (s)', ylabel='Force (N)' if key == 'force_x' else 'Displacement (mm)')
        ax.set_title(title, loc='left', fontsize=11, weight='bold')
        ax.grid(alpha=.17)
        ax.spines[['top', 'right']].set_visible(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9, loc='outside upper center', ncols=2)
    fig.savefig(output / 'pool-wave-comparison.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    main(args.directory, args.output)

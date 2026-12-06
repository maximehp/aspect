"""List or test public inputs for World finite-source studies.

Run from a clean copy with an installed Python environment. Staging is
temporary. No local game checkout, user cache or Godot installation is needed.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / 'world/benchmark'))
import scratch


def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def public_files(domains=False):
    def checked(path):
        p = root
        for name in path.parts:
            p /= name
            if name == '..' or p.is_symlink():
                raise ValueError(f'unsafe package member {path}')
        if not p.is_file():
            raise ValueError(f'missing package member {path}')
        return p

    world = Path('world')
    bench = Path('benchmarks/aspect-world')
    files = [world / 'default.args', bench / 'INPUT.md', bench / 'assets/README.md']
    files += [bench / 'assets/source/town' / n for n in ('LICENSE.md', 'README.md')]
    files += [bench / 'review' / f'{n}.py' for n in ('inputs', 'cycles', 'score')]
    files += [world / 'benchmark' / f'{n}.py' for n in
              ('run', 'common', 'comparison', 'reference', 'scratch')]
    files += [world / 'strategy' / f'{n}.py' for n in
              ('check_signed', 'source_frontier', 'source_history', 'signed_light',
               'signed_return', 'finite', 'surface_bounce', 'collective_light',
               'collective_return', 'aperture_replay')]
    files += [world / 'strategy' / n for n in
              ('SOURCE_FRONTIER.md', 'SIGNED_LIGHT.md', 'SIGNED_RETURN.md')]
    files += [world / 'strategy' / n for n in ('source_view.py', 'source_frontier.csv')]
    engine = checked(world / 'engine/build.sh').parent
    # Include these three public SDK targets explicitly so an archive
    # preserving relative symlinks also works outside this checkout.
    links = {'aspect_skin.h':'include/aspect/skin.h', 'aspect_skin.metal':'metal/skin.metal',
             'masked.metal':'metal/masked.metal'}
    aliases = []
    for p in engine.iterdir():
        if p.suffix not in ('.h', '.mm', '.metal') and p.name != 'build.sh':
            continue
        if p.is_symlink():
            target = links.get(p.name)
            if not target or p.readlink() != Path('../../sdk') / target:
                raise ValueError(f'unexpected engine alias {p}')
            files.append(Path('sdk') / target)
            aliases.append(p)
        else:
            files.append(p.relative_to(root))
    packets = ['town_view']
    if domains:
        packets.extend(['second','first'])
        files += [Path('sdk/PROVENANCE.md'), world/'benchmark/README.md']
        files += [world/'import_gltf.py', bench/'assets/common.py']
        files += [world/'benchmark'/n for n in ('residual.py','beams.py','compiler.py')]
        files += [bench/'third-party'/n for n in (
            'run.py', 'present/build.sh', 'present/present.gdextension', 'present/present.mm',
            'player/display.gd', 'player/display.txt', 'player/main.gd', 'player/main.tscn',
            'player/material.txt', 'player/project.godot', 'player/witness.gd', 'player/witness.txt')]
        files += [world/'strategy'/n for n in (
            'check_persistent.py', 'persistent.py', 'primary_laws.py', 'transfer_bundle.py', 'shrink_trace.py',
            'PERSISTENT.md', 'MOMENT.md', 'MOMENT_PROTOCOL.md', 'MOMENT_SCOPE.md',
            'MOMENT_EXTENSION.md', 'MOMENT_OPERATION.md', 'MOMENT_PACKED.md',
            'moment.py', 'moment_arc.py', 'moment_review.py',
            'moment_chart.py', 'moment.metal', 'moment_arc.metal', 'moment_audit.metal',
            'moment_bound.metal', 'moment_fused.metal', 'moment_town.csv', 'moment_second.csv',
            'moment_direct.csv', 'moment_confirmation.csv', 'moment_direct_confirmation.csv',
            'moment_packed.csv', 'moment_packed_chart.py', 'moment_town_direct.csv', 'EXTERNAL_CURRENT.md',
            'EXTERNAL_PROTOCOL.md', 'EXTERNAL_RAY.md', 'external_ray.py', 'external_lambert.py',
            'external_ray.csv', 'external_current.py', 'external_current.csv')]
        files += [world/'strategy'/n for n in (
            'SHARED.md','SHARED_PROTOCOL.md','shared_run.py','shared_summary.py','shared_verify.py',
            'shared_cause.py','shared_walk.py','shared_audit.metal','shared_cause.metal',
            'shared_contacts.metal','shared_front.metal','shared_pack.metal','shared_packets.metal',
            'shared_shell.metal','shared_slab.metal','shared_walk.metal','shared_decisions.csv',
            'shared_high_town.csv','shared_high_second.csv','shared_stages.csv','shared_times.csv','POLICY.md','POLICY_PROTOCOL.md','policy.py',
            'policy_audit.py','policy_bits.py','policy_checks.py','policy_review.py','policy_bits.h',
            'policy_bits.metal','VISIBILITY_PROTOCOL.md','VISIBILITY_TRANSFER.md','visibility_consumer.cpp',
            'visibility_transfer.py','visibility_screen.py','VISIBILITY_CHECKS.md','check_policy.py')]
        files += [world/'strategy'/n for n in (
            'COLLECTIVE.md','COLLECTIVE_PROTOCOL.md','collective.py','collective_append.py',
            'collective_audit.py','collective_external.py','collective_fan.py','collective_pack.py',
            'collective_review.py','check_queue.py','QUEUE_GREY.md','QUEUE_CHECKS.md','queue_grey.csv',
            'FAIR.md','FAIR_PROTOCOL.md','fair.py','fair_bvh.py','fair_chart.py','fair_check.py',
            'fair_summary.py','fair.csv','fair.metal','fair_donor.metal',
            'REACH.md','REACH_PROTOCOL.md','REACH_SECTOR.md','REACH_SECTOR_PROTOCOL.md','reach.py','reach_accuracy.py',
            'reach_compile.py','reach_cost.py','reach_external.py','reach_frames.py','reach_probe.py',
            'reach_replay.py','reach_residual.py','reach_retry.py','reach_sector.py','reach_sites.py',
            'reach_summary.py','reach_point.metal','reach_reduce.metal','reach_sector.metal',
            'reach_sector_audit.metal','reach_shell.metal','reach_census.csv','reach_cost.csv',
            'reach_probe.csv','reach_times.csv','reach_variants.csv')]
        files += [world/'strategy'/('collective_'+prefix+scene+'.csv')
                  for scene in ('town','second','sponza') for prefix in ('','stages_','audit_')]
        files += [world/'strategy'/('policy_'+scene+suffix+'.csv')
                  for scene in ('town','second','sponza') for suffix in ('','_stages','_audit')]
        files += [world/'strategy'/n for n in (
            'policy_town_material.csv','policy_town_material_audit.csv','policy_second_forced.csv',
            'policy_second_forced_audit.csv','policy_second_rejoin.csv','visibility_cpu.csv',
            'visibility_first.csv','visibility_sponza.csv','visibility_previous.csv','visibility_followup.csv')]
        files += [world/'strategy'/n for n in (
            'CLEARANCE.md', 'CLEARANCE_EDGE.md', 'CLEARANCE_PROTOCOL.md', 'NATIVE_HOST.md',
            'NATIVE_HOST_PROTOCOL.md', 'PROGRESSIVE.md', 'PROGRESSIVE_PROTOCOL.md',
            'PROGRESS_CHECKS.md', 'check_progress.py', 'clearance.metal', 'clearance_audit.metal',
            'clearance_batch.py', 'clearance_decisions.csv', 'clearance_edge.metal',
            'clearance_edge.py', 'clearance_edge_decisions.csv', 'clearance_edge_stages.csv',
            'clearance_edge_audit.metal', 'clearance_edge_summary.py',
            'clearance_edge_test.py', 'clearance_edge_times.csv', 'clearance_family.py',
            'clearance_history.metal', 'clearance_history.py', 'clearance_local.metal',
            'clearance_motion.csv', 'clearance_narrow.metal', 'clearance_narrow.py',
            'clearance_neighbor.h', 'clearance_neighbor.metal', 'clearance_neighbor.py',
            'clearance_neighbor_bins.csv', 'clearance_neighbor_stages.csv',
            'clearance_neighbor_summary.py', 'clearance_neighbor_times.csv', 'clearance_oracle.csv',
            'clearance_replay.py', 'clearance_run.py', 'clearance_slab.metal', 'clearance_stages.csv',
            'clearance_summary.py', 'clearance_times.csv', 'clearance_verify.py',
            'clearance_wave.metal', 'clearance_witness.py', 'native_first.csv', 'native_host.h',
            'native_host.metal', 'native_host.mm', 'native_host.py', 'native_order.py',
            'native_second.csv', 'native_town.csv', 'native_truth.cpp', 'progress.py',
            'progress_audit.py', 'progress_build.py', 'progress_cells.metal', 'progress_effect.py', 'progress_effect.csv', 'progress_repair_clock.csv',
            'progress_extend.py', 'progress_first.csv', 'progress_first_audit.csv',
            'progress_first_queries.csv', 'progress_first_screen.csv', 'progress_fixed.metal',
            'progress_guard.csv', 'progress_guard.metal', 'progress_guard.py',
            'progress_guard_audit.csv', 'progress_head.metal', 'progress_integral.metal',
            'progress_joint.metal', 'progress_joint.py', 'progress_late.py', 'progress_reader.metal',
            'progress_repair.csv', 'progress_repair_audit.csv', 'progress_response.csv',
            'progress_review.py', 'progress_second.csv', 'progress_second_audit.csv',
            'progress_second_edits.csv', 'progress_second_queries.csv', 'progress_second_stages.csv',
            'progress_sponza.csv', 'progress_sponza_audit.csv', 'progress_sponza_queries.csv',
            'progress_sponza_screen.csv', 'progress_stress.csv', 'progress_stress_audit.csv',
            'progress_stress_queries.csv', 'progress_stress_returns.csv', 'progress_town.csv',
            'progress_town_audit.csv', 'progress_town_queries.csv', 'progress_town_stages.csv',
            'progress_witness.py')]
        files += [world/'strategy'/n for n in (
            'SURVIVING.md','SURVIVING_PROTOCOL.md','surviving.metal','surviving.py',
            'surviving_audit.csv','surviving_check.metal','surviving_clock.csv','surviving_delta.csv',
            'surviving_four.metal','surviving_hook.metal','surviving_image.csv','surviving_images.py',
            'surviving_kitchen.png','surviving_pair.metal','surviving_reduce.py','surviving_ring.metal',
            'surviving_screen.sh','surviving_stages.csv','surviving_test.py')]
        files += [world/'benchmark'/n for n in ('hard.py','ordered.py')]
        files += [Path('sdk')/n for n in (
            'CONTACT.md','include/aspect/contact.h','include/aspect/shifted.h','include/aspect/aperture.h',
            'tests/contact.cpp','tests/contact.cl','tests/contact_codegen.py')]
        files += [world/'strategy'/n for n in (
            'CYCLES_CONTACT.md', 'CYCLES_CONTACT_PROTOCOL.md', 'RESIDUAL_CHECKS.md', 'SURVIVOR.md',
            'SURVIVOR_PROTOCOL.md', 'SURVIVOR_RUN.md', 'check_residual.py', 'component.py',
            'component_first.csv', 'component_second.csv', 'contact_review.py', 'cycles_adopt.py',
            'cycles_contact.metal', 'cycles_extra.metal', 'cycles_first.csv', 'cycles_patch.py',
            'cycles_second.csv', 'cycles_spatial.metal', 'cycles_truth.py', 'surviving_exit.py',
            'surviving_exit.png',
            'survivor.metal', 'survivor.py', 'survivor_allguard.csv', 'survivor_audit.py',
            'survivor_bank.h', 'survivor_big.csv', 'survivor_big_audit.csv', 'survivor_big_extrema.csv',
            'survivor_big_images.csv', 'survivor_draw.metal', 'survivor_exact.h',
            'survivor_exact.metal', 'survivor_extrema.csv', 'survivor_extrema.py',
            'survivor_face.metal', 'survivor_focus.csv', 'survivor_guard.csv', 'survivor_guard.py',
            'survivor_guard_check.py', 'survivor_images.py', 'survivor_islands.py', 'survivor_join.csv',
            'survivor_join_images.csv', 'survivor_join_stages.csv', 'survivor_kitchen.csv',
            'survivor_kitchen_audit.csv', 'survivor_kitchen_images.csv', 'survivor_linear.csv',
            'survivor_linear.py', 'survivor_lower.csv', 'survivor_lower.py', 'survivor_narrow.csv',
            'survivor_predicate.py', 'survivor_replay.py', 'survivor_review.py', 'survivor_screen.csv',
            'survivor_screen_audit.csv', 'survivor_small.csv', 'survivor_small_audit.csv',
            'survivor_small_extrema.csv', 'survivor_small_images.csv', 'survivor_sponza.csv',
            'survivor_sponza_audit.csv', 'survivor_sponza_images.csv', 'survivor_town.csv',
            'survivor_town_audit.csv', 'survivor_town_images.csv', 'survivor_witness.csv',
            'survivor_witness.py')]
        # Positive integration studies. List only the intended public inputs.
        files += [Path('sdk')/n for n in (
            'RADIANCE.md','include/aspect/lens.h','include/aspect/radiance.h',
            'tests/lens.cl','tests/lens.cpp','tests/radiance.cl','tests/radiance.cpp','tests/test_opencl.h')]
        files += [world/'strategy'/n for n in (
            'CYCLES_POSITIVE.md', 'CYCLES_POSITIVE_PROTOCOL.md', 'PAYABLE.md',
            'PAYABLE_PROTOCOL.md', 'PAYABLE_RUN.md', 'POSITIVE.md', 'POSITIVE_CHECKS.md',
            'POSITIVE_PROTOCOL.md', 'SPHERE_LIGHTS.md', 'check_positive.py', 'cycles_lens.metal',
            'cycles_moment_checks.py', 'cycles_moment_first.csv', 'cycles_moment_patch.py',
            'cycles_moment_review.py', 'cycles_moment_second.csv', 'cycles_positive.metal',
            'cycles_positive.py', 'cycles_terminal.metal', 'cycles_terminal.py', 'payable.h',
            'payable.metal', 'payable.py', 'payable_ak_audit.csv', 'payable_aperture.csv',
            'payable_audit.py', 'payable_branch_second_audit.csv', 'payable_branch_town_audit.csv',
            'payable_cap_second.csv', 'payable_cap_second_stages.csv', 'payable_cap_town.csv',
            'payable_clear.metal', 'payable_clear.mm', 'payable_clear.py',
            'payable_clear_second.csv', 'payable_clear_town.csv', 'payable_correction.csv',
            'payable_deep.csv', 'payable_deepcheck_audit.csv', 'payable_delivery_sponza_audit.csv',
            'payable_delivery_town_audit.csv', 'payable_depth.metal', 'payable_factors.csv',
            'payable_focus.csv', 'payable_group_audit.csv', 'payable_history.csv',
            'payable_images.py', 'payable_late.csv', 'payable_linear_second.csv',
            'payable_local.py', 'payable_low.csv', 'payable_more_linear.csv', 'payable_peak.csv',
            'payable_polar.csv', 'payable_polar_linear.csv', 'payable_quad.py',
            'payable_rebind_audit.csv', 'payable_return.csv', 'payable_second.csv',
            'payable_select.py', 'payable_shared.metal', 'payable_sponza.csv',
            'payable_sponza_images.csv', 'payable_stream.py', 'payable_tiles.py',
            'payable_town.csv', 'payable_town_checked.csv', 'payable_wide.csv',
            'payable_wide_linear.csv', 'positive.metal', 'positive_audit.metal',
            'positive_audit.py', 'positive_check.py', 'positive_curve.metal', 'positive_dense.py',
            'positive_frontier.py', 'positive_jet.metal', 'positive_late.metal',
            'positive_native.csv', 'positive_operations.csv', 'positive_packed.metal',
            'positive_packed.py', 'positive_reference.py', 'positive_remaining.metal',
            'positive_second.png', 'positive_select.metal', 'positive_single.metal',
            'positive_stream.metal', 'positive_stream.py', 'positive_town.png',
            'positive_world.metal', 'positive_world.py', 'sphere_lights.py')]
        # Execution and receiver-domain studies
        files += [world/'strategy'/n for n in (
            'EXECUTION.md', 'EXECUTION_CHECKS.md', 'EXECUTION_PROTOCOL.md', 'EXECUTION_RESULTS.md',
            'EXECUTION_RUN.md', 'HOST_EXEC.md', 'HOST_EXEC_PROTOCOL.md', 'SPATIAL_OPT.md',
            'SPATIAL_OPT_COST.md', 'SPATIAL_OPT_PROTOCOL.md', 'SPATIAL_OPT_RUN.md',
            'check_execution.py', 'execution.py', 'execution_ablate.csv', 'execution_bands.csv',
            'execution_baseline.csv', 'execution_baseline_stages.csv', 'execution_check.py',
            'execution_confirmation_ac.csv', 'execution_confirmation_sp_second.csv',
            'execution_confirmation_sp_sponza.csv', 'execution_confirmation_sp_town.csv',
            'execution_confirmation_x_sponza.csv', 'execution_confirmation_x_town.csv',
            'execution_cost.csv', 'execution_counters.py', 'execution_delivery_audit.csv',
            'execution_dense_wave.csv', 'execution_device.mm', 'execution_edge.csv',
            'execution_focus.csv', 'execution_focus.py', 'execution_focus.width.csv',
            'execution_frontier.py', 'execution_images.csv', 'execution_images.pair.csv',
            'execution_images.py', 'execution_images.sites.csv', 'execution_issue.csv',
            'execution_lanes.csv', 'execution_local.py', 'execution_low.csv', 'execution_pair.csv',
            'execution_peak.csv', 'execution_queue.py', 'execution_replay.py',
            'execution_schedule.metal', 'execution_schedule.py', 'execution_second.csv',
            'execution_sequence.py', 'execution_short.csv', 'execution_sponza.csv',
            'execution_sponza_bands.csv', 'execution_sponza_compact.csv',
            'execution_sponza_images.csv', 'execution_sponza_images.pair.csv',
            'execution_sponza_local.csv', 'execution_stages.csv', 'execution_summary.py',
            'execution_town.csv', 'execution_town_bands.csv', 'execution_town_compact.csv',
            'execution_town_images.csv', 'execution_town_images.pair.csv',
            'execution_town_local.csv', 'execution_variants.csv', 'execution_wave.csv',
            'execution_wave.metal', 'execution_wide.csv', 'execution_witness.py', 'hostexec.metal',
            'hostexec.py', 'hostexec_cell.metal', 'hostexec_check.metal', 'hostexec_checks.py',
            'hostexec_contact.metal', 'hostexec_curve.metal', 'hostexec_first.csv',
            'hostexec_keys_first.csv', 'hostexec_keys_second.csv', 'hostexec_material.metal',
            'hostexec_patch.py', 'hostexec_review.py', 'hostexec_second.csv',
            'hostexec_support.cpp', 'hostexec_uv.metal', 'spatialopt.metal', 'spatialopt.py',
            'spatialopt_audit.csv', 'spatialopt_batch.py', 'spatialopt_check.py',
            'spatialopt_clocks.csv', 'spatialopt_cross.py', 'spatialopt_events.py',
            'spatialopt_fit.metal', 'spatialopt_fused.py', 'spatialopt_image.py',
            'spatialopt_images.csv', 'spatialopt_phases.py', 'spatialopt_probe.metal',
            'spatialopt_probe.py', 'spatialopt_read.metal', 'spatialopt_ring.metal',
            'spatialopt_rings.py', 'spatialopt_seams.py', 'spatialopt_second.png',
            'spatialopt_sponza.png', 'spatialopt_stages.csv', 'spatialopt_town.png',
            'spatialopt_verify.py', 'spatialopt_wide_audit.csv', 'spatialopt_wide_images.csv')]
        files.append(world/'strategy/collective_warp_sponza.csv')
        files += [world / 'strategy' / ('domain_' + n + '.py') for n in
                  ('law', 'scene', 'visibility', 'reservoir', 'counts', 'frontier', 'plot',
                   'confirm', 'onward', 'readers')]
        files += [world / 'strategy' / n for n in (
            'contour_ceiling.py', 'contour_chart.py', 'contour_extreme.py',
            'contour_frontier.py', 'contour_law.py', 'contour_oracle.cpp',
            'contour_oracle.py', 'contour_review.py', 'occupied.py', 'occupied_contacts.py',
            'CONTOUR_PROTOCOL.md', 'CONTOUR_LAW.md', 'CONTOUR_FRONTIER.md',
            'CONTOUR_ORACLE.md', 'OCCUPIED.md', 'contour_town.csv', 'contour_second.csv',
            'contour_later_town.csv', 'contour_later_second.csv', 'contour_confirmation.csv')]
        files += [world / 'strategy' / n for n in
                  ('domain_reservoir.metal', 'DOMAIN_PROTOCOL.md', 'DOMAIN_EXTENSION.md', 'DOMAIN_SCENE.md',
                   'DOMAIN_FRONTIER.md', 'DOMAIN_LAW.md', 'domain_town.csv', 'domain_second.csv',
                   'domain_confirmation.csv')]
    for scene in packets:
        packet = bench / 'assets' / scene / 'SHA256SUMS'
        files.append(packet)
        for line in checked(packet).read_text().splitlines():
            h, name = line.split('  ', 1)
            if name != Path(name).name or digest(checked(packet.parent / name)) != h:
                raise ValueError(f'bad {scene} packet member {name}')
            files.append(packet.parent / name)
    return [checked(p) for p in sorted(files)] + sorted(aliases)


def crop(d):
    """Small independent replay using the same two published physical scores."""
    import source_frontier as f
    _, baseline = f.read_table(Path(__file__).with_name('source_frontier.csv'))
    poses = (0, 1)
    f.setup(d, True)
    ref = f.finite.cycles(d, (960, 1200))
    for key in ('S16', 'J16', 'F64', 'P16', 'V16', 'L16', 'T16'):
        f.set_mode(key)
        images = f.capture(d, key, poses)
        score = f.pair(*(f.image(images[i])[f.crop] - ref[i][0] for i in poses))
        previous = baseline[key][1][8:10]
        print(key, 'Cycles crop spatial / change', score, 'recorded', previous, flush=True)


def domain_crop(d, name):
    """Rebuild a moving pair, including history, in the staged directory."""
    import domain_frontier as f
    with Path(__file__).with_name('domain_' + name + '.csv').open() as records:
        baseline = {r['mode']: r for r in csv.DictReader(records)}
    modes = 'S16 A16 I16 R16 U16 P16 T16 O64 C64'.split()
    track, xy = f.setup(d, name, modes)
    x, y = xy
    f.finite.ids = track[:2]
    ref = f.finite.cycles(d, xy)
    first = {}
    for key in modes:
        images = f.capture(d, key, track, track[:2])
        if key[0] in 'IRU':
            first[key] = f.sf.image(images[track[0]]).astype('i2')
        pair = f.np.stack([f.sf.image(images[i])[y:y+240, x:x+240] - ref[i][0]
                           for i in track[:2]])
        scores = f.np.asarray(f.score(pair, True))
        previous = f.np.array([float(baseline[key]['cycles_' + m]) for m in
                               ('crop', 'cropMotion', 'cropPeak')])
        f.need(f.np.isfinite(scores).all(), 'nonfinite crop')
        print(name, key, 'spatial / change / peak', scores, 'delta', scores - previous,
              flush=True)
    for a, b in [('R16', 'I16'), ('U16', 'I16'), ('U16', 'R16')]:
        diff = f.np.abs(first[a] - first[b]).max(axis=2)
        y, x = f.np.unravel_index(diff.argmax(), diff.shape)
        print(name, 'reset', a, b, 'changed pixels', f.np.count_nonzero(diff),
              'peak', diff[y, x], 'xy', x, y, first[a][y, x], first[b][y, x])


def contour_check(d, name, crop):
    """Verify normal routing or compare against independent direct crop records."""
    import domain_frontier as f
    import occupied
    f.need(digest(Path(__file__).with_name('CONTOUR_PROTOCOL.md')) ==
           '87b4e40abe34b756419fc2f67f05a9107cd749f569a97a1ec75666a7dd1cfc91',
           'changed contour protocol')
    f.domain_ids.update(Y=34, V=35, K=36)
    modes = 'S16 T16 N16 Y16 V16 K16'.split()
    track, (x, y) = f.setup(d, name, modes)
    engine = d/'engine/world'
    print('build', f.comparison.fingerprint(f.run.files(engine.parent)), flush=True)
    if crop:
        baseline = {}
        for stem in ('contour_', 'contour_later_'):
            with Path(__file__).with_name(stem + name + '.csv').open() as records:
                baseline.update({r['mode']: r for r in csv.DictReader(records)})
        f.finite.ids = track[:2]
        ref = f.finite.cycles(d, (x, y))
        for key in modes:
            images = f.capture(d, key, track, track[:2])
            pair = f.np.stack([f.sf.image(images[i])[y:y+240, x:x+240] - ref[i][0]
                               for i in track[:2]])
            scores = f.np.asarray(f.score(pair, True))
            # Town did not acquire the revised branch in its historical
            # table. Compare that crop to the explicitly labelled control.
            row = baseline['X16' if name == 'town' and key == 'K16' and key not in baseline else key]
            previous = [float(row['cycles_' + m]) for m in ('crop', 'cropMotion', 'cropPeak')]
            f.need(f.np.isfinite(scores).all(), 'nonfinite crop')
            print(name, key, 'spatial / change / peak', scores,
                  'delta from', row['mode'], row['build'][:12], scores - previous, flush=True)
        return

    def frame(key, packet='sphere', frames=None):
        image = f.run.invoke(engine, d/packet, key, 1, 0, d/(packet+key), [0], frames=frames)[0]
        f.need(image.shape == (2160,3840,3) and image.max() > image.min(), key)
        print(key, f.run.digest(image)[:12], flush=True)
        return image

    def launch(packet, out, flags):
        return f.subprocess.run([engine, '--scene', d/packet/'scene.json', '--out', d/out,
                                 '--count', '1', '--save-frame', '0', *flags.split()],
                                capture_output=True, text=True, timeout=90)

    f.run.MODES['explicit'] = '--hard-rays'
    expected = frame('explicit', 'point')
    bare = launch('point', 'bare', '')
    bare.check_returncode()
    f.run.verify_profile(['--hard-rays'], bare.stdout, f.run.load(d/'point/scene.json'))
    f.need(f.np.array_equal(expected, f.run.rgb(d/'bare/000000.png')), 'implicit profile changed')
    f.run.MODES['occupied43'] = occupied.flags(43, 4)
    for key in modes + ['occupied43']:
        frame(key)
    if name == 'town':
        fallback_check(d, engine)
    for index, (flags, reason) in enumerate([
        (f.flags('K16').replace(' --camera-owner', ''), 'receiver domains require primary coverage'),
        (f.flags('V16').replace(' --emitter-aperture', ''), 'source experiments'),
        (occupied.flags(43, 4) + ' --emitter-coherent', 'deterministic spiral'),
        ('--emitter-method 37', 'unknown emitter method'),
    ]):
        result = launch('sphere', f'reject{index}', flags)
        f.need(result.returncode != 0 and reason in result.stderr, (reason, result.stderr))
        print('rejected', reason, flush=True)
    # A sequence can still contain a point-only pose. Check dispatch back
    # to point illumination at that pose with the contour shader loaded.
    poses = f.run.load(d/'sphere/frames.json')
    poses[0] = f.run.load(d/'point/frames.json')[0]
    mixed = d/'mixed.json'
    mixed.write_text(f.json.dumps(poses))
    f.run.MODES['mixed36'] = f.flags('K16')
    f.run.MODES['pointOnly'] = '--hard-rays --ordered-landings --bypass --camera-owner'
    f.need(f.np.array_equal(frame('mixed36', frames=mixed), frame('pointOnly', 'point')),
           'point-only pose changed inside the finite sequence')
    # This packet was generated inside the disposable staging directory.
    packet = d/'sphere/scene.json'
    data = f.run.load(packet)
    for material in data['materials']:
        material['cutoff'] = .5
    packet.write_text(f.json.dumps(data))
    blocked = launch('sphere', 'cutout', f.flags('K16'))
    f.need(blocked.returncode != 0 and 'rejects cutouts' in blocked.stderr, blocked.stderr)
    print('rejected cutouts', flush=True)


def without_physical_lookup(d, engine):
    import domain_frontier as f
    # No occupancy lookup can succeed with zero address width. Change the
    # disposable host only. Keep the same Metal, light samples and scene.
    forced = d/'forced'
    shutil.copytree(engine.parent, forced)
    host = forced/'occupied.h'
    old = 'data[lookup+tri/2][2*(tri%2)+1]=word(n);'
    code = host.read_text()
    f.need(code.count(old) == 1, 'changed lookup width')
    host.write_text(code.replace(old, old.replace('word(n)', 'word(0)')))
    f.subprocess.run(['sh', forced/'build.sh'], check=True)
    return forced


def fallback_check(d, engine):
    """Isolate chart admission from differences in the two compiled render paths."""
    import domain_frontier as f
    import occupied
    forced = without_physical_lookup(d, engine)

    def image(exe, key, method, direct):
        flags = occupied.flags(method, 4)
        f.run.MODES[key] = flags.replace('--surface-bounce 4 --donor-sky', '--bypass') if direct else flags
        return f.run.invoke(exe, d/'sphere', key, 1, 0, d/key, [0])[0].astype('i2')

    def diff(label, a, b):
        delta = f.np.abs(a-b).max(axis=2)
        y, x = f.np.unravel_index(delta.argmax(), delta.shape)
        print(label, 'changed pixels', f.np.count_nonzero(delta), 'peak', delta[y,x],
              'xy', x, y, a[y,x], b[y,x], flush=True)

    for direct in (False, True):
        tag = 'direct' if direct else 'onward'
        a = image(engine, tag+'Hardware', 0, direct)
        b = image(engine, tag+'Occupied', 40, direct)
        c = image(forced/'world', tag+'Fallback', 40, direct)
        diff(tag+' hardware vs occupied', a, b)
        diff(tag+' occupied vs forced', b, c)
        diff(tag+' hardware vs forced', a, c)
        if not direct:
            diff('hardware repeat', a, image(engine, 'hardwareAgain', 0, False))
            diff('occupied repeat', b, image(engine, 'occupiedAgain', 40, False))
            diff('forced repeat', c, image(forced/'world', 'forcedAgain', 40, False))


def main(d):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action', choices=['list', 'imports', 'smoke', 'crop', 'frames', 'confirm',
                                      'contour', 'contour-crop', 'persistent', 'queue', 'queue-grey','policy','policy-route','progress','residual','positive','execution'])
    ap.add_argument('--table',type=Path,help='new aggregate CSV path for queue-grey')
    ap.add_argument('--part',action='append',help='individual policy, progress, residual, positive or execution check, repeatable')
    ap.add_argument('--vase',type=Path,help='prepared public Vase packet for the residual compatibility check')
    ap.add_argument('--domain', choices=['town', 'second'],
                    help='stage the public aperture studies and run on this packet')
    args = ap.parse_args()
    action = args.action
    if args.vase and action!='residual':ap.error('--vase requires residual')
    if args.part and action not in ('progress','policy-route','residual','positive','execution'):ap.error('--part requires progress, residual, positive, execution or policy-route')
    if action in ('queue','queue-grey','policy','policy-route','progress','residual','positive','execution') and args.domain!='second':
        ap.error('these checks need --domain second to stage all public inputs')
    if (action=='queue-grey') != bool(args.table):
        ap.error('--table is required and valid only for queue-grey')
    if (action.startswith('contour') or action=='persistent') and not args.domain:
        ap.error('contour and persistent checks require --domain')
    if action == 'confirm' and args.domain != 'second':
        ap.error('confirm needs --domain second')
    for src in public_files(bool(args.domain)):
        name = src.relative_to(root)
        if action == 'list':
            print(name)
            continue
        dest = d / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dest, follow_symlinks=False)
    if action == 'list':
        return
    os.environ.pop('PYTHONPATH', None)
    os.environ.pop('ASPECT_CONTOUR_TABLES', None)
    os.environ.pop('ASPECT_MOMENT_TABLES', None)

    def execute(script, *args):
        cmd = [sys.executable, '-B', d / 'world/strategy' / script, *args]
        scratch.execute(cmd, d, cwd=d)

    if args.domain:
        if action=='execution':
            execute('check_execution.py', *('--part='+p for p in (args.part or [])))
        if action=='positive':
            execute('check_positive.py', *('--part='+p for p in (args.part or [])))
        if action=='residual':
            execute('check_residual.py', *('--part='+p for p in (args.part or [])),
                    *(['--vase',args.vase.absolute()] if args.vase else []))
        if action=='progress':
            execute('check_progress.py', *('--part='+p for p in (args.part or [])))
        if action=='policy-route':
            execute('check_policy.py', *('--part='+p for p in (args.part or [])))
        if action=='policy':
            try:
                execute('policy.py','check','town','--modes','N64 C64')
            finally:
                execute('policy.py','rebind','second','--modes','N64 B64 C64 F64 E64 R64','--walk','shell')
            from PIL import Image
            still=d/'policy-still.png'
            execute('policy.py','still','second','--modes','F64','--pose','6','--plate',still)
            with Image.open(still) as image:
                image.load()
                if image.size!=(3840,2160):raise ValueError('wrong native still size')
        if action=='queue':
            # A delivery threshold failure still needs an independent
            # routing report. Preserve the unsuccessful status.
            import subprocess
            try:
                execute('collective.py','check','second','--modes','N16')
            except subprocess.CalledProcessError:
                execute('check_queue.py')
                raise
            execute('check_queue.py')
        if action=='queue-grey':
            execute('check_queue.py','--grey',args.table.absolute())
        if action == 'persistent':
            execute('check_persistent.py', args.domain)
        if action.startswith('contour'):
            code = ('import check_signed as c; c.sys.exit(c.scratch.managed('
                    'lambda d:c.contour_check(d,c.sys.argv[1],c.sys.argv[2]=="contour-crop")))')
            scratch.execute([sys.executable, '-B', '-c', code, args.domain, action],
                            d, cwd=d / 'world/strategy')
        if action == 'imports':
            scratch.execute([sys.executable, '-B', '-c',
                             'import contour_frontier, contour_law, contour_oracle, '
                             'contour_review, contour_chart, contour_ceiling, contour_extreme, '
                             'occupied, occupied_contacts, persistent, primary_laws, transfer_bundle, shrink_trace, '
                             'moment, moment_arc, moment_chart, moment_packed_chart, moment_review, check_persistent, '
                             'external_ray, external_current, residual'], d, cwd=d / 'world/strategy')
            scratch.execute([sys.executable, '-B', '-c',
                             'import collective, collective_audit, collective_external, collective_fan, '
                             'collective_review, check_queue, fair, fair_check, fair_summary, '
                             'reach_accuracy, reach_compile, reach_cost, reach_external, reach_frames, '
                             'reach_probe, reach_replay, reach_retry, reach_sector, reach_sites, '
                             'shared_run, shared_walk, shared_cause, shared_verify, policy, policy_audit, '
                             'policy_bits, policy_checks, policy_review, visibility_screen, visibility_transfer, check_policy, '
                             'clearance_edge, clearance_neighbor, clearance_replay, progress, progress_guard, '
                             'progress_audit, native_host, native_order, check_progress, surviving, surviving_exit, '
                             'survivor, survivor_witness, survivor_guard_check, component, cycles_adopt, check_residual, check_positive, '
                             'positive_world, positive_packed, positive_reference, payable, payable_select, cycles_positive, '
                             'check_execution, execution_sequence, spatialopt, spatialopt_check, hostexec'],
                            d, cwd=d / 'world/strategy')
            execute('reach_replay.py','--check-source')
            scratch.execute([sys.executable, '-B', '-c',
                             'import persistent,reach_replay; '
                             'persistent.restore(reach_replay.prior(persistent.run.Path.cwd()))'],
                            d, cwd=d / 'world/strategy')
            execute('fair_check.py')
            scratch.execute([sys.executable, '-B', '-c',
                             'import external_ray as e; '
                             '[compile(e.adapter(b), "cycles.py", "exec") for b in (False,True)]'],
                            d, cwd=d / 'world/strategy')
            execute('domain_frontier.py', '--help')
            execute('domain_confirm.py', '--help')
            execute('domain_law.py', '--help')
            execute('domain_reservoir.py')
            execute('contour_review.py', '--compact')
        if action == 'smoke':
            execute('domain_frontier.py', 'smoke', '--scene', args.domain,
                    '--modes', 'S16 F16 A16 I16 R16 U16 P16 D64 M64 T16 O64 C64')
        if action == 'crop':
            code = ('import check_signed as c; c.sys.exit(c.scratch.managed('
                    'lambda d:c.domain_crop(d,c.sys.argv[1])))')
            scratch.execute([sys.executable, '-B', '-c', code, args.domain],
                            d, cwd=d / 'world/strategy')
        if action == 'confirm':
            table = d / 'confirmation.csv'
            execute('domain_confirm.py', d / 'world/strategy/domain_second.csv', table)
            print(table.read_text(), flush=True)
        if action == 'frames':
            table = d / 'replay.csv'
            common = ['--scene', args.domain, '--table', table]
            with (d / 'world/strategy' / ('domain_' + args.domain + '.csv')).open() as f:
                modes = [r['mode'] for r in csv.DictReader(f) if r['mode'] != 'split']
            for extended in (False, True):
                selected = [k for k in modes if k.startswith('C') == extended]
                execute('domain_frontier.py', 'time', *common,
                        '--modes', ' '.join(selected), *(['--extend'] if extended else []))
            execute('domain_frontier.py', 'counts', 'images', *common, '--extend')
            execute('domain_frontier.py', 'review', '--table', table)
            print(table.read_text(), flush=True)
        return
    if action == 'imports':
        for name in ('signed_light.py', 'signed_return.py', 'source_frontier.py'):
            execute(name, '--help')
    if action == 'smoke':
        execute('source_frontier.py', 'smoke')
        execute('signed_light.py', 'shutters', '--methods', '1', '14', '16')
        execute('signed_return.py', 'pilot')
    if action == 'crop':
        # Import the replay from the staged tree, even when this wrapper is
        # launched inside the original checkout. Keep the comparison numeric
        # across devices with different Cycles noise or shader compilation.
        code = 'import check_signed as c; c.sys.exit(c.scratch.managed(c.crop))'
        scratch.execute([sys.executable, '-B', '-c', code], d, cwd=d / 'world/strategy')
    if action == 'frames':
        execute('source_frontier.py', 'time', 'images')


if __name__ == '__main__':
    sys.exit(scratch.managed(main))

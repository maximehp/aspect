// An import is published as a unit. A newer file or pose cancels preparation.
import { openGLTF } from './gltf.js';
import { openPack } from './minecraft.js';
const examples = { robot: 'RobotExpressive.glb', lantern: 'SignalLanterns.zip' };
const $ = (id) => document.getElementById(id);
export function createImportControls(publish, reportFailure) {
  const asset = $('mesh-asset'),
    choice = $('mesh-choice'),
    time = $('mesh-time'),
    files = $('mesh-files'),
    status = $('mesh-status');
  let version = 0,
    worker,
    abort,
    current,
    published;
  function cancel() {
    version++;
    worker?.terminate();
    worker = null;
    abort?.(new DOMException('Replaced', 'AbortError'));
    abort = null;
  }
  function display(s) {
    if (!s) return;
    const { source, model, selected, fraction } = s;
    if (model === 'local') {
      let item = asset.querySelector('[value=local]');
      if (!item) {
        item = new Option('', 'local');
        asset.add(item);
      }
      item.textContent = source.name;
    }
    asset.value = model;
    const entries = source.entries ?? ['Rest pose', ...source.clips.map((c) => c.name)];
    choice.replaceChildren(...entries.map((v, i) => new Option(v, source.entries ? i : i - 1)));
    choice.value = String(selected);
    time.value = String(fraction);
    $('mesh-choice-row').hidden = entries.length <= 1;
    $('mesh-choice-label').textContent = source.entries ? 'Block model' : 'Pose';
    $('mesh-time-row').hidden = !source.clips?.[selected];
    $('mesh-clock').value = (((source.clips?.[selected]?.duration ?? 0) * fraction) / 1000).toFixed(2) + ' s';
  }
  async function load(model, local, pose) {
    cancel();
    const ticket = version;
    let source;
    try {
      status.textContent = 'Reading geometry…';
      if ((pose || (model === 'local' && !local)) && current?.model === model) source = current.source;
      else {
        if (!local) {
          const name = examples[model],
            r = await fetch(new URL('../../assets/imports/' + name, import.meta.url));
          if (!r.ok) throw Error('Could not read ' + name);
          local = [new File([await r.blob()], name)];
        }
        const roots = local.filter((f) => /\.(glb|gltf|zip)$/i.test(f.name));
        if (roots.length !== 1) throw Error('Choose one model or pack together with its companion files.');
        source = /\.zip$/i.test(roots[0].name) ? await openPack(roots[0]) : await openGLTF(roots[0], local);
      }
      if (ticket !== version) return;
      const wave = model === 'robot' ? source.clips?.findIndex((c) => c.name === 'Wave') : -1;
      const selected = pose?.selected ?? (source.entries ? 0 : (wave ?? -1)),
        fraction = pose?.fraction ?? (selected >= 0 && !source.entries ? 380 : 0);
      const previous = current;
      current = { model, source, selected, fraction };
      display(current);
      if (previous?.source !== source) previous?.source.close();
      if (model !== 'local') asset.querySelector('[value=local]')?.remove();
      const mesh = await source.snapshot(
        selected,
        ((source.clips?.[selected]?.duration ?? 0) * fraction) / 1000,
      );
      if (ticket !== version) return;
      status.textContent =
        'Preparing illumination for ' + mesh.triangles.length.toLocaleString() + ' triangles…';
      const packet = await new Promise((resolve, reject) => {
        abort = reject;
        worker = new Worker(new URL('../mesh/prepare-worker.js', import.meta.url), { type: 'module' });
        worker.onerror = (e) => reject(Error(e.message));
        worker.onmessage = ({ data }) => (data.error ? reject(Error(data.error)) : resolve(data));
        worker.postMessage(mesh);
      });
      if (ticket !== version) return;
      const details = source.entries
        ? source.entries[selected]
        : (source.clips[selected]?.name ?? 'Rest pose');
      status.textContent =
        source.format +
        ' · ' +
        mesh.triangles.length.toLocaleString() +
        ' source triangles. ' +
        source.notes.join(' ');
      published = { packet, caption: source.name + ' · ' + details };
      publish(packet, published.caption);
    } catch (e) {
      if (ticket === version) {
        display(current);
        status.textContent = e.message;
        reportFailure(e.message);
      }
    } finally {
      if (ticket === version) {
        worker?.terminate();
        worker = null;
        abort = null;
      }
      if (source && current?.source !== source) source.close();
    }
  }
  asset.onchange = () => load(asset.value);
  for (const picker of [files, $('mesh-folder')]) {
    picker.onchange = () => {
      if (picker.files.length) load('local', [...picker.files]);
      picker.value = '';
    };
  }
  $('mesh-folder-button').onclick = () => $('mesh-folder').click();
  choice.onchange = () =>
    load(current.model, null, { selected: Number(choice.value), fraction: Number(time.value) });
  time.oninput = () => {
    $('mesh-clock').value =
      (((current?.source.clips?.[Number(choice.value)]?.duration ?? 0) * Number(time.value)) / 1000).toFixed(
        2,
      ) + ' s';
  };
  time.onchange = () =>
    load(current.model, null, { selected: Number(choice.value), fraction: Number(time.value) });
  return {
    cancel,
    enter() {
      if (current) {
        display(current);
        if (published) publish(published.packet, published.caption);
        else load(current.model, null, { selected: current.selected, fraction: current.fraction });
        return;
      }
      const example = new URL(location.href).searchParams.get('asset');
      load(Object.hasOwn(examples, example) ? example : 'robot');
    },
  };
}

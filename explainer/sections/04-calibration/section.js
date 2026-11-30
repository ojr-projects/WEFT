// Section 04-calibration: "Significance testing and calibration". Thin loader (see DEV.md).
// section.html holds 9 closed <details class="c04-stage" data-stage="<key>">. The first time one opens, this file fetches
// stages/<key>.html (the prose), injects it, imports stages/<key>.js and calls its mount(body, ctx).
// All shared code (toy worlds, shuffling, scoring, runners, caches, drawing helpers, real-data loading) is in core.js.
import * as core from './core.js';
import * as sym from './symbols.js';

export const STAGES = ['shuffle', 'fences', 'maxone', 'bar', 'fwer', 'minp', 'tail', 'gates', 'blind'];
const HASH = /^#04-calibration\/([\w-]+)$/;

export function init(root, kit) {
  if (!root || !kit) return;
  core.setKit(kit);
  const ctx = { kit, core, sym, root, real: core.getReal };
  const state = new Map(); // key -> 'loading' | 'done'

  async function load(det) {
    const key = det.getAttribute('data-stage');
    if (!STAGES.includes(key) || state.has(key)) return;
    state.set(key, 'loading');
    const body = det.querySelector('.c04-stage-body');
    body.replaceChildren(kit.el('p', { class: 'sec-loading' }, 'Loading…'));
    try {
      const [html, mod] = await Promise.all([
        fetch(new URL(`stages/${key}.html`, import.meta.url)).then((r) => { if (!r.ok) throw new Error(`stages/${key}.html: ${r.status}`); return r.text(); }),
        import(new URL(`stages/${key}.js`, import.meta.url).href),
      ]);
      if (typeof mod.mount !== 'function') throw new Error(`stages/${key}.js has no mount()`);
      body.innerHTML = html;
      sym.scope(body);
      await mod.mount(body, ctx);
      state.set(key, 'done');
    } catch (e) {
      console.error(`[04-calibration] stage ${key}`, e);
      state.delete(key); // close and reopen to retry
      body.replaceChildren(kit.el('p', { class: 'sec-error' }, `This step could not be loaded (${e.message}). Close and reopen it to try again.`));
    }
  }

  const stages = () => [...root.querySelectorAll('details.c04-stage[data-stage]')];
  stages().forEach((det) => det.addEventListener('toggle', () => { if (det.open) load(det); }));
  // Stages opened before init ran (for example by the page's "Open all") still load.
  stages().forEach((det) => { if (det.open) load(det); });

  root.querySelectorAll('[data-c04-all]').forEach((b) => b.addEventListener('click', () => {
    const open = b.getAttribute('data-c04-all') === 'open';
    root.querySelectorAll('details.c04-stage').forEach((d) => { d.open = open; });
  }));

  // Deep link #04-calibration/<key>. index.html only opens panels whose id is the whole hash, so this works once the section has
  // been loaded (in-page links, hash changes, or a hash already present when the reader opens the panel).
  function openFromHash() {
    const mm = HASH.exec(location.hash);
    if (!mm) return;
    const det = root.querySelector(`details.c04-stage[data-stage="${mm[1]}"]`);
    if (!det) return;
    const panel = root.closest('details');
    if (panel && !panel.open) panel.open = true;
    det.open = true;
    setTimeout(() => det.scrollIntoView({ block: 'start', behavior: 'instant' }), 0);
  }
  addEventListener('hashchange', openFromHash);
  openFromHash();
}

// Exposed for the section's own checks (NOTES.md); not used by the page.
export { _engine } from './core.js';

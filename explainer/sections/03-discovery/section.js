// Section 03-discovery: "The discovery engine, step by step". Thin loader (see DEV.md).
// section.html holds 13 closed <details class="d3-stage" data-stage="<key>">. The first time one opens, this file fetches
// stages/<key>.html (the prose), injects it, imports stages/<key>.js and calls its mount(body, ctx).
import * as core from './core.js';
import * as sym from './symbols.js';

export const STAGES = ['stack', 'background', 'shape', 'count', 'order1', 'expected', 'gap', 'pattern', 'order3', 'groups', 'dd', 'dd-groups', 'scan'];
const HASH = /^#03-discovery\/([\w-]+)$/;

export function init(root, kit) {
  if (!root) return;
  const ctx = { kit, core, sym, root, toy: core.makeToy(), scen: core.makeScen() };
  const state = new Map(); // key -> 'loading' | 'done'

  async function load(det) {
    const key = det.getAttribute('data-stage');
    if (!STAGES.includes(key) || state.has(key)) return;
    state.set(key, 'loading');
    const body = det.querySelector('.d3-stage-body');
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
      console.error(`[03-discovery] stage ${key}`, e);
      state.delete(key); // close and reopen to retry
      body.replaceChildren(kit.el('p', { class: 'sec-error' }, `This step could not be loaded (${e.message}). Close and reopen it to try again.`));
    }
  }

  const stages = () => [...root.querySelectorAll('details.d3-stage')];
  stages().forEach((det) => det.addEventListener('toggle', () => { if (det.open) load(det); }));
  // Stages opened before init ran (for example by the page's "Open all") still load.
  stages().forEach((det) => { if (det.open) load(det); });

  root.querySelectorAll('[data-d3-all]').forEach((b) => b.addEventListener('click', () => {
    const open = b.getAttribute('data-d3-all') === 'open';
    stages().forEach((d) => { d.open = open; });
  }));

  // Deep link #03-discovery/<key>. index.html opens this section's panel for any hash starting "#03-discovery" (also on a
  // cold load); once the section has loaded, this opens the stage (in-page links, hash changes, or a hash already present).
  function openFromHash() {
    const mm = HASH.exec(location.hash);
    if (!mm) return;
    const det = root.querySelector(`details.d3-stage[data-stage="${mm[1]}"]`);
    if (!det) return;
    const panel = root.closest('details');
    if (panel && !panel.open) panel.open = true;
    det.open = true;
    setTimeout(() => det.scrollIntoView({ block: 'start', behavior: 'instant' }), 0);
  }
  addEventListener('hashchange', openFromHash);
  openFromHash();

  try { if (/selftest/.test(location.search)) core.selfTest(); } catch (e) { console.error(e); }
}

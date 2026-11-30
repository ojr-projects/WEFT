// Section 04-calibration, stage "gates". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; symbol layer added (J null runs, K false alarms, α, and the
// binomial check P(X ≥ K) with live steps for the gate shown).
import { KIT, Ln, S, T, axis, binom, binomTail, box, cap, clear, el, fmtP, tabbed, tile, withReal } from '../core.js';

// SY = ctx.sym and FM = the formula block ({el, set}); both set in mount() before anything is drawn.
let SY = null, FM = null;
const ALPHA = 0.05;

// a background-coloured outline behind a label, so the dashed αJ line does not run through it (the panel background is --bg)
const halo = (t) => { Object.assign(t.style, { stroke: 'var(--bg)', strokeWidth: '3px', paintOrder: 'stroke', strokeLinejoin: 'round' }); return t; };
const bc = (n, k) => { const f = SY.m.frac(n, k); f.setAttribute('linethickness', '0'); return SY.m.paren(f); };

/** The live "Step by step" items for K false alarms in J runs (rule = written pass limit, or null). */
function liveSteps(name, J, K, rule) {
  const m = SY.m, Jn = m.n(String(J), 'J'), Kn = (s = K) => m.n(String(s), 'K'), a = () => m.n('0.05', 'alpha');
  const e = ALPHA * J, pt = binomTail(J, K, ALPHA);
  const steps = [
    { note: `${name}: ${K} false alarm${K === 1 ? '' : 's'} in ${J} runs. If each run has a 1 in 20 chance, the expected number is`,
      math: m.math(m.i('α', 'alpha'), m.i('J', 'J'), m.o('='), a(), m.o('×'), Jn, m.o('='), m.n(e.toFixed(2).replace(/\.?0+$/, ''))) },
    { note: K === 0 ? 'Seeing 0 or more false alarms is certain, so there is nothing to explain.' : `The chance of ${K} or more by luck alone is one minus the chance of fewer:`,
      math: K === 0 ? m.math(m.i('P'), m.paren(m.i('X'), m.o('≥'), Kn()), m.o('='), m.n('1'))
        : m.math(m.i('P'), m.paren(m.i('X'), m.o('≥'), Kn()), m.o('='), m.n('1'), m.o('−'), m.sum(m.row(m.i('i'), m.o('='), m.n('0')), m.n(String(K - 1))),
          bc(m.n(String(J), 'J'), m.i('i')), m.sup(a(), m.i('i')), m.sup(m.paren(m.n('1'), m.o('−'), a()), m.row(m.n(String(J), 'J'), m.o('−'), m.i('i'))), m.o('='), m.n(fmtP(pt))) },
  ];
  if (rule != null) steps.push({ note: `The project's written pass rule for these gates is at most ${rule} of ${J}: this one ${K <= rule ? 'passed' : 'did not pass'}.`,
    math: m.math(m.i('K', 'K'), m.o('='), Kn(), m.o(K <= rule ? '≤' : '>'), m.n(String(rule))) });
  return steps;
}
function refresh(name, J, K, rule = null) { if (FM) FM.set({ expanded: liveSteps(name, J, K, rule) }); }

function gatesLamps(panel, real) {
  const sel = el('select', { class: 'c04-select', 'aria-label': 'Which gate' }, real.gates.map((g, i) => el('option', { value: i }, g.name)));
  const sv = box(720, 300, 'Lamp board'), note = el('p', { class: 'c04-small' }), detail = el('p', { class: 'c04-live' });
  panel.append(el('div', { class: 'kit-row' }, el('label', {}, 'Which gate'), sel), sv, detail, note,
    cap('Real results. Each lamp is one complete run of the pipeline on data with no signal; lit lamps (with a cross) are false alarms. The counts are near 1 in 20, and the deliberately broken set-up lights every lamp.'));
  sel.addEventListener('change', draw);
  function draw() {
    clear(sv);
    const G = real.gates[+sel.value], narrow = (panel.clientWidth || 720) < 520, pc = real.pcawg_gate.cohorts;
    let y = 24;
    sv.append(T(10, 16, G.perRun ? `${real.pcawg_gate.n_cohorts} signal-free runs on tumour-genome controls` : G.name, 't-s'));
    SY.tag(sv, 610, 16, [{ k: 'K' }, ' of ', { k: 'J' }]);
    G.rows.forEach((row, ri) => {
      const per = row.n <= 20 ? (narrow && row.n > 10 ? 10 : row.n) : (narrow ? 10 : 20), sp = 440 / per, r = Math.min(12, sp * 0.38);
      const lit = new Set();
      if (G.perRun) pc.forEach((c, i) => { if ((ri === 0 ? c.sig_o1 : c.sig_o2) > 0) lit.add(i); });
      else for (let i = 0; i < row.k; i++) lit.add(Math.floor((i + 0.5) * row.n / row.k));
      y += 16;
      sv.append(T(10, y + r, row.order, 't-s t-mut'));
      for (let i = 0; i < row.n; i++) {
        const cx = 150 + (i % per) * sp + sp / 2, cy = y + r + Math.floor(i / per) * (2 * r + 8), on = lit.has(i);
        const circ = S('circle', { cx, cy, r, class: on ? 'f-bad' : 'f-none s-good', 'stroke-width': 1.8 });
        if (on) SY.mark(circ, 'K');
        const lg = S('g', {}, circ, T(cx, cy + 4, on ? '×' : '✓', on ? 't-tile' : 't-s t-good', { 'text-anchor': 'middle', 'font-size': Math.max(8, r) }));
        if (G.perRun) { const c = pc[i]; lg.append(S('title', {}, `${c.cohort}: ${KIT.fmt.int(c.n_fg)} event windows; single positions ${c.sig_o1} hits; pairs ${c.sig_o2} hits; smallest pair adjusted p ${fmtP(c.min_p_o2)}`)); lg.setAttribute('class', 'c04-click'); lg.addEventListener('click', () => { detail.textContent = lg.textContent.replace(/^[×✓]/, ''); }); }
        sv.append(lg);
      }
      const lines = Math.ceil(row.n / per);
      const cnt = T(610, y + r + 4, '', 't-l ' + (row.k > row.n / 4 ? 't-bad' : ''));
      cnt.append(SY.mark(S('tspan', {}, String(row.k)), 'K'), S('tspan', {}, ' of '), SY.mark(S('tspan', {}, String(row.n)), 'J'));
      sv.append(cnt);
      y += lines * (2 * r + 8);
    });
    if (G.perRun) {
      const per = narrow ? 10 : 19, sp = 440 / per;
      pc.forEach((c, i) => { if (i < per) { const x = 150 + i * sp + sp / 2; sv.append(T(x, y + 6, c.cohort, 't-s t-mut', { transform: `rotate(50 ${x} ${y + 6})`, 'font-size': 8 })); } });
      y += 58;
      sv.append(T(10, y + 4, 'smallest pair p per run', 't-s t-mut'));
      const sx = axis(sv, 150, 700, y + 12, 0, 1, 0.1);
      pc.forEach((c) => sv.append(S('circle', { cx: sx(c.min_p_o2), cy: y + 4, r: 4, class: c.min_p_o2 <= 0.05 ? 'f-bad' : 'f-mut' })));
      sv.append(SY.mark(Ln(sx(0.05), y - 8, sx(0.05), y + 14, 'c04-barline'), 'alpha'), T(sx(0.05) + 4, y - 10, '0.05', 't-s t-acc2'));
      SY.tag(sv, sx(0.05) + 34, y - 10, 'alpha', { fs: 13 });
      y += 34;
    }
    sv.setAttribute('viewBox', `0 0 720 ${y + 10}`);
    if (G.builtToFail) sv.prepend(S('rect', { x: 0, y: 0, width: 720, height: y + 10, class: 'f-bad', 'fill-opacity': 0.08 }));
    const exp = G.rows.map((r) => { const e = r.n / 20; return `${e >= 0.95 ? Math.round(e) : e.toFixed(1)} of ${r.n}`; }).join(', ');
    note.textContent = G.builtToFail
      ? 'This gate was built to fail: the background was not matched for GC content, and every run raised an alarm. A gate that cannot fail would tell us nothing.'
      : `Expected if the bar works: about ${exp}. All of these are within what 1 in 20 would give.` + (G.perRun ? ' Tap a lamp for that run\'s numbers.' : ' Only totals are recorded for this gate, so the positions of the lit lamps are not meaningful.');
    if (!G.perRun) detail.textContent = '';
    note.append(el('span', { class: 'c04-src' }, ' Source: ' + G.source + (G.rows.some((r) => r.order === 'triples') ? '. Triples row: order 3.' : '')));
    const r0 = G.rows[0];
    refresh(`${G.name}, ${r0.order}`, r0.n, r0.k);
  }
  draw();
}

function gatesBinom(panel, real) {
  const opts = [];
  real.gates.forEach((g) => g.rows.forEach((r) => opts.push({ name: `${g.name}: ${r.order}`, n: r.n, k: r.k, rule: null })));
  real.model_gates.rows.forEach((g) => [['single positions', g.o1], ['pairs', g.o2]].forEach(([o, k]) => opts.push({ name: `${g.gate}: ${o}`, n: g.n, k, rule: real.model_gates.passMax })));
  opts.push({ name: 'Try your own', own: true, n: 20, k: 2, rule: null });
  const sel = el('select', { class: 'c04-select', 'aria-label': 'Gate' }, opts.map((o, i) => el('option', { value: i }, o.name)));
  const sv = box(720, 362, 'How many false alarms is too many'), live = el('p', { class: 'c04-live' }), own = el('div');
  let cur = { n: 20, k: 2 };
  const sn = KIT.slider({ label: 'runs J', min: 5, max: 100, step: 1, value: 20, format: (v) => String(v), onInput: (v) => { cur.n = v; if (cur.k > v) { cur.k = v; sk.set(v); } draw(); } });
  const sk = KIT.slider({ label: 'false alarms K', min: 0, max: 20, step: 1, value: 2, format: (v) => String(v), onInput: (v) => { cur.k = Math.min(v, cur.n); draw(); } });
  const lj = sn.el.querySelector('label'), lk = sk.el.querySelector('label');
  if (lj) SY.mark(lj, 'J'); if (lk) SY.mark(lk, 'K');
  own.append(sn.el, sk.el);
  panel.append(el('div', { class: 'kit-row' }, el('label', {}, 'Gate'), sel), own, sv, live,
    cap('Bars: how often each number of false alarms would turn up if the method really keeps to 1 in 20. Two in 19 runs is ordinary; five in 20 is not, and ten in ten is not plausible by luck. With only 20 runs a gate can catch a badly broken method but cannot tell 5% from 8%. Bars are coloured only where the project wrote down a pass rule (at most 3 of 20).'));
  sel.addEventListener('change', () => { const o = opts[+sel.value]; if (!o.own) cur = { n: o.n, k: o.k }; own.style.display = o.own ? '' : 'none'; draw(); });
  function draw() {
    clear(sv);
    const o = opts[+sel.value], n = cur.n, k = cur.k, kmax = Math.max(8, k), bw = 600 / (kmax + 1);
    const per = Math.min(n, 25), r = Math.min(8, 300 / per / 2.6);
    for (let i = 0; i < n; i++) { const on = i < k, cx = 60 + (i % per) * (r * 2.6) + r, cy = 16 + Math.floor(i / per) * (r * 2.4) + r; const c = S('circle', { cx, cy, r, class: on ? 'f-bad' : 'f-none s-good', 'stroke-width': 1.4 }); if (on) SY.mark(c, 'K'); sv.append(c); }
    const y0 = 300, ph = 170, probs = []; for (let i = 0; i <= kmax; i++) probs.push(binom(n, i, ALPHA));
    const pm = Math.max(...probs), xc = (i) => 60 + i * bw + bw / 2;
    // expected number αJ: a dashed line from the axis up to the top of the bar it falls in (it stops there so it does not
    // cut through the bar's number or the "observed" arrow); its tag sits at the foot of the line
    const ex = ALPHA * n, xe = 60 + Math.min(ex, kmax) * bw + bw / 2, hNear = probs[Math.min(kmax, Math.max(0, Math.floor((xe - 60) / bw)))] / pm * ph;
    sv.append(SY.mark(Ln(xe, y0, xe, y0 - hNear, 's-acc2', { 'stroke-dasharray': '4 3', 'stroke-width': 2 }), 'alpha'));
    probs.forEach((p, i) => {
      const h = p / pm * ph, cls = o.rule == null ? 'f-mut' : (i <= o.rule ? 'f-good' : 'f-warn');
      sv.append(S('rect', { x: 60 + i * bw + 3, y: y0 - h, width: bw - 6, height: h, class: cls, 'fill-opacity': i >= k ? 0.75 : 0.4 }), T(xc(i), y0 + 14, String(i), 't-s t-mut', { 'text-anchor': 'middle' }), halo(T(xc(i), y0 - h - 4, p < 0.001 ? '<0.001' : p.toFixed(3), 't-s', { 'text-anchor': 'middle', 'font-size': 9 })));
    });
    sv.append(Ln(56, y0, 664, y0, 'c04-axis'), T(360, y0 + 56, 'number of runs with a false alarm', 't-s t-mut', { 'text-anchor': 'middle' }));
    // tag above that bar's number, on the side away from the "observed" arrow when the two are close
    const axK = 60 + Math.min(k, kmax) * bw + bw / 2, nearK = axK > xe - 20 && axK - xe < 160;
    SY.tag(sv, nearK ? xe - 5 : xe + 5, y0 - hNear - 20, ['expected ', { k: 'alpha' }, { k: 'J' }, ` = ${ex.toFixed(2).replace(/\.?0+$/, '')}`], { anchor: nearK ? 'end' : 'start' });
    // the tail K, K+1, …: a bracket under the axis numbers
    const xa = 60 + Math.min(k, kmax) * bw + 4, xb = 60 + (kmax + 1) * bw - 4;
    sv.append(S('path', { d: `M${xa} ${y0 + 20}v6H${xb}v-6`, class: 'f-none s-ink', 'stroke-width': 1.2 }));
    SY.tag(sv, Math.min(xa, 450), y0 + 40, ['P(X ≥ ', { k: 'K' }, `) = ${fmtP(binomTail(n, k, ALPHA))}`]);
    const ax = 60 + Math.min(k, kmax) * bw + bw / 2;
    sv.append(SY.mark(S('path', { d: `M${ax} ${y0 - ph - 22}l-6 -10h12z`, class: 'f-ink' }), 'K'), halo(T(ax, y0 - ph - 36, `observed: ${k}`, 't-s', { 'text-anchor': 'middle' })));
    live.textContent = `Chance of ${k} or more false alarms in ${n} runs if the true rate is 5%: ${fmtP(binomTail(n, k, ALPHA))}.` + (o.rule != null ? ` Pass rule: at most ${o.rule} of 20; ${k <= o.rule ? 'passed' : 'did not pass'}.` : '');
    refresh(o.own ? 'Your own numbers' : o.name, n, k, o.rule);
  }
  own.style.display = 'none';
  const first = opts[0]; cur = { n: first.n, k: first.k };
  draw();
}

function modelGatesTable(host, real) {
  const mg = real.model_gates;
  host.append(el('div', { class: 'c04-tablewrap', style: { maxHeight: 'none' } }, el('table', { class: 'c04-t c04-wide' },
    el('thead', {}, el('tr', {}, el('th', {}, 'Gate'), el('th', {}, 'single positions'), el('th', {}, 'pairs'), el('th', {}, `pass rule: at most ${mg.passMax} of 20`))),
    el('tbody', {}, mg.rows.map((r) => { const ok = r.o1 <= mg.passMax && r.o2 <= mg.passMax; return el('tr', { class: ok ? null : 'is-bad' }, el('td', {}, r.gate), el('td', {}, `${r.o1}/${r.n}`), el('td', {}, `${r.o2}/${r.n}`), el('td', {}, ok ? 'passed' : 'did not pass')); })))),
  el('p', { class: 'c04-src' }, 'Sources: ' + [...new Set(mg.rows.map((r) => r.source))].join('; ') + '. ' + mg.source_note));
}

function exGates(node, real) {
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: lamp board', render: (p) => gatesLamps(p, real) },
    { label: 'Demonstration 2: how many false alarms is too many?', render: (p) => gatesBinom(p, real) },
  ]);
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  const J = () => m.i('J', 'J'), K = () => m.i('K', 'K'), a = () => m.i('α', 'alpha');
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('A gate makes ', m.inline(J()), ' complete runs on data with nothing to find and counts the ', m.inline(K()),
      ' runs that report any hit. If each run has chance ', m.inline(a()), ' of a false alarm, the number ', m.inline(m.i('X')),
      ' of false alarms follows a binomial distribution: about ', m.inline(a(), J()), ' are expected, and the last line gives the chance of seeing ', m.inline(K()), ' or more by luck.'),
    math: [
      m.math(m.i('X'), m.o('∼'), m.text('Binomial'), m.paren(J(), m.o(','), a()), m.space(1.5), m.text('expected'), m.space(0.3), a(), J()),
      m.math(m.i('P'), m.paren(m.i('X'), m.o('≥'), K()), m.o('='), m.sum(m.row(m.i('i'), m.o('='), K()), J()),
        bc(J(), m.i('i')), m.sup(a(), m.i('i')), m.sup(m.paren(m.n('1'), m.o('−'), a()), m.row(J(), m.o('−'), m.i('i')))),
    ],
    source: 'not in the Methods. The paper reports these checks as an empirical family-wise error rate, K/J, with Wilson 95% intervals (Results and Fig. 1g); J, K and the binomial check are this section\'s',
    legend: [
      { key: 'J', where: 'the lamps in one row (Demonstration 1); the "runs J" slider (Demonstration 2, "Try your own").' },
      { key: 'K', where: 'the lit lamps; the black arrow and the "false alarms K" slider (Demonstration 2).' },
      { key: 'alpha', where: 'the 0.05 line under the tumour-genome runs (Demonstration 1); the dashed "expected αJ" line (Demonstration 2).' },
    ],
  });
  const realHost = body.querySelector('[data-real="modelgates"]');
  if (realHost) withReal(realHost, modelGatesTable);
  return withReal(tabbed(body.querySelector('.c04-mount')), exGates);
}

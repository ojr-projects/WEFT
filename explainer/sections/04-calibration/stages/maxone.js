// Section 04-calibration, stage "maxone". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; the symbol layer (tags, marks, "In symbols" block) follows stages/bar.js.
import { KIT, Ln, POS6, POS8, S, T, anim, argMax, axis, badgeRow, box, btn, cap, clear, el, f1, getM, getS, guard, makeScorer, maxOf, quantile, shuffleLabels, tabbed } from '../core.js';

// SY = ctx.sym and FM = the formula block ({el, set}); both set in mount() before anything is drawn.
// SYNC[i] re-sends demonstration i's live numbers to the block (called when the reader switches back to that tab).
let SY = null, FM = null;
const SYNC = [];

/**
 * The live "Step by step" items: the current scores (largest first), the kept maximum, and the list kept so far.
 * names = shape names; scores = current scores; r = 1-based shuffle number, or 0 for the real labels; kept = maxima so far.
 */
function liveSteps(names, scores, r, kept, kind) {
  const m = SY.m, n = scores.length;
  const rr = (v) => [{ t: String(v), k: 'r' }];
  const nm = (k) => (kind === 'pair' ? `(${names[k]})` : names[k]);
  const G = (k) => m.sym('G2', { sub: [{ t: nm(k), k: 't' }], psup: r ? rr(r) : undefined });
  const order = Array.from(scores, (_, k) => k).sort((a, b) => scores[b] - scores[a]);
  const top = order.slice(0, 3), kTop = order[0];
  const list = [];
  top.forEach((k, j) => { if (j) list.push(m.o(','), m.space(0.6)); list.push(G(k), m.o('='), m.n(f1(scores[k]), 'G2')); });
  if (n > 3) list.push(m.o(','), m.space(0.6), m.o('…'));
  const steps = [{
    note: r ? `Shuffle r = ${r}: all ${n} ${kind}s rescored with the same shuffled labels. The three largest:` : `Real labels: the ${n} real scores. The three largest:`,
    math: m.math(...list),
  }];
  if (r) {
    steps.push({ note: `Keep only the largest, whichever ${kind} it belongs to:`,
      math: m.math(m.sym('M', { psup: rr(r) }), m.o('='), m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), m.sym('G2', { sub: 't', psup: rr(r) }), m.o('='), m.n(f1(scores[kTop]), 'M'),
        m.space(0.6), m.text(`at ${nm(kTop)}`)) });
  } else {
    steps.push({ note: `The largest real score (${f1(scores[kTop])} at ${nm(kTop)}) is not kept as an M; it is what gets compared with them in step 4.`, math: null });
  }
  const K = kept.length;
  if (K) {
    const show = K <= 4 ? kept.map((v, j) => [j + 1, v]) : [[1, kept[0]], [2, kept[1]], null, [K, kept[K - 1]]];
    const row = [];
    show.forEach((e, j) => {
      if (j) row.push(m.o(','), m.space(0.6));
      if (!e) { row.push(m.o('…')); return; }
      row.push(m.sym('M', { psup: rr(e[0]) }), m.o('='), m.n(f1(e[1]), 'M'));
    });
    steps.push({ note: `Largest scores kept so far: ${K}${K > 1 ? `, middle value ${f1(quantile(kept, 0.5))}` : ''}. Everything else from each shuffle is thrown away.`, math: m.math(...row) });
  } else steps.push({ note: 'No largest scores kept yet.', math: null });
  return steps.map((s) => (s.math ? s : { note: s.note }));
}

function triangleLayout(host) {
  const M = getM(), sv = box(720, 440, 'Triangle of the 28 pairs of positions');
  host.append(sv);
  const cell = (k) => { const [i, j] = M.sc.shapes[k]; return [60 + i * 44, 24 + (j - 1) * 44]; };
  for (let j = 1; j < 8; j++) sv.append(T(54, 24 + (j - 1) * 44 + 25, POS8[j], 't-s', { 'text-anchor': 'end' }));
  for (let i = 0; i < 7; i++) sv.append(T(60 + i * 44 + 20, 344, POS8[i], 't-s', { 'text-anchor': 'middle' }));
  sv.append(T(20, 372, 'pairs of positions: first position along the bottom, second up the side', 't-s t-mut'));
  const gCells = S('g'), gLab = S('g'), gDots = S('g'), gFly = S('g'); sv.append(gCells, gLab, gDots, gFly);
  sv.append(T(440, 22, 'labels (one mark = 10 windows; 3 fenced strata)', 't-s t-mut'));
  SY.tag(sv, 714, 22, 'g', { anchor: 'end' });
  const sx = axis(sv, 440, 710, 410, 0, 40, 10, 'largest score in each shuffle');
  SY.tag(sv, 710, 82, [{ k: 'M', psup: 'r' }, ': one dot per shuffle'], { anchor: 'end' });
  const stackPos = (vals) => { const cnt = {}; return vals.map((v) => { const b = Math.floor(v); cnt[b] = (cnt[b] || 0) + 1; return [sx(b + 0.5), cnt[b]]; }); };
  let tok = 0;
  return {
    draw(scores, real, crown, wins, lab) {
      clear(gCells); clear(gLab);
      scores.forEach((v, k) => {
        const [x, y] = cell(k), h = Math.min(v, 35) / 35 * 34;
        gCells.append(SY.mark(S('rect', { x, y, width: 40, height: 40, rx: 3, class: 'c04-quiet' }), 't'), SY.mark(S('rect', { x: x + 13, y: y + 38 - h, width: 14, height: h, class: real ? 'f-acc' : 'f-mut' }), 'G2'));
        if (v > 35) gCells.append(T(x + 20, y + 10, `↑ ${Math.round(v)}`, 't-s', { 'text-anchor': 'middle' }));
        if (wins[k]) gCells.append(T(x + 3, y + 37, String(wins[k]), 't-s t-mut', { 'font-size': 8 }));
      });
      // the crown is drawn after every cell, so the cell to its right no longer covers the winning score; the score gets a halo
      if (crown >= 0) {
        const [x, y] = cell(crown), v = scores[crown];
        gCells.append(S('rect', { x: x - 1, y: y - 1, width: 42, height: 42, rx: 4, class: 'f-none s-ink', 'stroke-width': 2.5 }), S('path', { d: `M${x + 12} ${y - 2}l3 -8l5 5l5 -5l3 8z`, class: 'f-ink' }),
          T(x + 44, y + 14, f1(v), 't-s', { style: { paintOrder: 'stroke', stroke: 'var(--bg)', strokeWidth: '3px', fontWeight: '700' } }));
        SY.tag(gCells, x + 44, y + 28, [{ k: 'M', psup: 'r' }], { fs: 11 });
      }
      // symbols: every cell's bar is G²_t (real labels) or G²_t^(r) (one shuffle), one per pair t in 𝓕
      SY.tag(gCells, 112, 40, [real ? { k: 'G2', sub: 't' } : { k: 'G2', sub: 't', psup: 'r' }, '\u2002for each pair ', { k: 't' }, '\u2002in ', { k: 'F' }]);
      for (let s = 0; s < 3; s++) for (let mk = 0; mk < 30; mk++) {
        let e = 0; for (let w = s * 300 + mk * 10; w < s * 300 + mk * 10 + 10; w++) e += lab[w];
        gLab.append(SY.mark(S('rect', { x: 440 + s * 92 + (mk % 10) * 9, y: 30 + Math.floor(mk / 10) * 9, width: 8, height: 8, class: 'f-acc', 'fill-opacity': 0.1 + 0.9 * e / 10 }), 'g'));
      }
    },
    drops(vals, animateLast, crown) {
      clear(gDots); clear(gFly);
      const my = ++tok;
      const ps = stackPos(vals), top = Math.max(1, ...ps.map((p) => p[1])), dy = Math.min(7, 330 / top);
      ps.forEach(([x, c], i) => { if (!(animateLast && i === vals.length - 1)) gDots.append(SY.mark(S('circle', { cx: x, cy: 402 - (c - 0.5) * dy, r: Math.min(3.4, dy / 2), class: 'f-mut' }), 'M')); });
      if (animateLast && vals.length) {
        const [x, c] = ps[ps.length - 1], [cx, cy] = cell(crown), d = S('circle', { r: 4, class: 'f-ink' }); gFly.append(d);
        const tx = x, ty = 402 - (c - 0.5) * dy;
        anim(450, (t) => { d.setAttribute('cx', cx + 20 + (tx - cx - 20) * t); d.setAttribute('cy', cy + 20 + (ty - cy - 20) * t); }, () => { if (my !== tok) return; clear(gFly); gDots.append(SY.mark(S('circle', { cx: tx, cy: ty, r: Math.min(3.4, dy / 2), class: 'f-mut' }), 'M')); });
      }
    },
  };
}

function skylineLayout(host) {
  const M = getM(), sv = box(720, 380, 'Skyline of the 28 pair scores');
  host.append(sv);
  const bx = (k) => 30 + k * 21, yv = (v) => 300 - Math.min(v, 40) / 35 * 250;
  M.sc.names.forEach((n, k) => sv.append(T(bx(k) + 8, 312, n, 't-s', { transform: `rotate(60 ${bx(k) + 8} 312)` })));
  sv.append(Ln(24, 300, 620, 300, 'c04-axis'), Ln(650, yv(0), 650, yv(40), 'c04-axis'), T(716, 372, 'largest per shuffle', 't-s t-mut', { 'text-anchor': 'end' }));
  for (let v = 0; v <= 40; v += 10) sv.append(Ln(646, yv(v), 650, yv(v), 'c04-axis'), T(642, yv(v) + 4, String(v), 't-s t-mut', { 'text-anchor': 'end' }));
  const gB = S('g'), gW = S('g'), gD = S('g'); sv.append(gB, gW, gD);
  return {
    draw(scores, real, crown) {
      clear(gB);
      scores.forEach((v, k) => {
        gB.append(SY.mark(S('rect', { x: bx(k), y: yv(v), width: 16, height: 300 - yv(v), class: real ? 'f-acc' : 'f-mut', 'fill-opacity': k === crown ? 1 : 0.75 }), 'G2'));
        if (v > 40) gB.append(T(bx(k) + 8, 46, `↑ ${Math.round(v)}`, 't-s', { 'text-anchor': 'middle' }));
        if (k === crown) gB.append(S('rect', { x: bx(k) - 1.5, y: yv(v) - 1.5, width: 19, height: 303 - yv(v), class: 'f-none s-ink', 'stroke-width': 2 }));
      });
      // symbols: one bar per pair t in 𝓕
      SY.tag(gB, 24, 20, [real ? { k: 'G2', sub: 't' } : { k: 'G2', sub: 't', psup: 'r' }, ': one bar per pair ', { k: 't' }, '\u2002in ', { k: 'F' }]);
    },
    drops(vals, animateLast) {
      clear(gD); clear(gW);
      const all = {}; vals.forEach((v) => { const b = Math.floor(v); all[b] = (all[b] || 0) + 1; });
      const cnt = {}, dx = Math.min(5, 62 / Math.max(1, ...Object.values(all)));
      vals.forEach((v, i) => {
        const b = Math.floor(v); cnt[b] = (cnt[b] || 0) + 1;
        gD.append(SY.mark(S('circle', { cx: 652 + cnt[b] * dx, cy: yv(b + 0.5), r: Math.min(2, dx / 2 + 0.4), class: 'f-mut' }), 'M'));
        if (i === vals.length - 1) {
          const ln = SY.mark(Ln(24, 300, 650, 300, 's-acc2', { 'stroke-width': 2 }), 'M'); gW.append(ln);
          // the M^(r) tag rides on the left end of the rising line, above every bar
          const tg = SY.tag(gW, 26, 296, [{ k: 'M', psup: 'r' }], { fs: 13 });
          const set = (t) => { const y = 300 + (yv(v) - 300) * t; ln.setAttribute('y1', y); ln.setAttribute('y2', y); tg.setAttribute('y', y - 5); };
          if (animateLast) anim(450, set); else set(1);
        }
      });
    },
  };
}

function maxoneView(panel, layoutFn, capText, idx) {
  const M = getM(), run = M.run;
  run.ensure(1);
  const st = { shown: -1, crown: false, dropped: 0 };
  const live = el('p', { class: 'c04-live' }), stepBox = el('div'), figBox = el('div');
  const r0 = run.rows[0], c0 = argMax(r0);
  panel.append(badgeRow(), stepBox, figBox,
    el('div', { class: 'kit-row' }, btn('Shuffle once', () => { const i = st.dropped; if (i >= 999) return; run.ensure(i + 1); st.shown = i; st.crown = true; st.dropped = i + 1; render(true); }),
      btn('Show real labels', () => { st.shown = -1; st.crown = false; render(false); }), btn('Reset', () => sp.go(0))),
    live, cap(capText));
  const L = layoutFn(figBox);
  function render(animateDrop) {
    const scores = st.shown < 0 ? run.obs : run.rows[st.shown];
    const crown = st.crown ? argMax(scores) : -1, wins = new Array(run.obs.length).fill(0);
    for (let r = 0; r < st.dropped; r++) wins[argMax(run.rows[r])]++;
    L.draw(scores, st.shown < 0, crown, wins, st.shown < 0 ? run.W.label : run.labs[st.shown]);
    L.drops(run.maxima.slice(0, st.dropped), animateDrop, crown);
    const mx = maxOf(scores);
    live.textContent = (st.shown < 0 ? 'Real labels.' : `Shuffle ${st.shown + 1}.`) + ` Tallest score: ${f1(mx)} at pair (${M.sc.names[argMax(scores)]}). Largest scores kept so far: ${st.dropped}.`;
    SYNC[idx] = () => { if (FM) FM.set({ expanded: liveSteps(M.sc.names, scores, st.shown < 0 ? 0 : st.shown + 1, Array.from(run.maxima.slice(0, st.dropped)), 'pair') }); };
    SYNC[idx]();
  }
  const sp = KIT.stepper(stepBox, [
    { title: 'The real labels.', text: 'With the real labels, one pair stands far above the others. A few more look fairly tall.', enter() { st.shown = -1; st.crown = false; st.dropped = 0; render(false); } },
    { title: 'Shuffle the labels.', text: 'One shuffle changes the labels for every shape at once. All 28 scores are recomputed from the same shuffled labels.', enter() { st.shown = 0; st.crown = false; st.dropped = 0; render(false); } },
    { title: 'Find the tallest.', text: `The tallest score in this shuffle is ${f1(r0[c0])}, at pair (${M.sc.names[c0]}). It does not matter which pair it is.`, enter() { st.shown = 0; st.crown = true; st.dropped = 0; render(false); } },
    { title: 'Keep only that number.', text: 'Only this one number is kept from the shuffle. Then the labels are shuffled again. Use "Shuffle once" to carry on.', enter() { st.shown = 0; st.crown = true; st.dropped = 1; render(true); } },
  ]);
}

function shuffleTable(panel, idx) {
  const W = getS(), sc = makeScorer(W, 1);
  let r = KIT.rng(405);
  const rows = [];
  const tbody = el('tbody');
  const thLab = SY.mark(el('th', {}, 'labels'), 'r'), thMax = SY.mark(el('th', {}, 'largest'), 'M');
  const table = el('table', { class: 'c04-t' }, el('thead', {}, el('tr', {}, thLab, POS6.map((p) => SY.mark(el('th', {}, p), 't')), thMax)), tbody);
  const live = el('p', { class: 'c04-live' });
  function rowEl(name, s, real) {
    const k = argMax(s);
    return el('tr', { class: real ? 'is-real' : null }, el('td', {}, name),
      Array.from(s, (v, j) => el('td', { class: j === k ? 'is-max' : null, style: { background: `linear-gradient(to right, var(--line) ${Math.min(100, v / 25 * 100)}%, transparent ${Math.min(100, v / 25 * 100)}%)` } }, f1(v))),
      el('td', { class: 'is-col' }, `${f1(s[k])} (${POS6[k]})`));
  }
  function draw() {
    clear(tbody);
    const real = sc.score(W.label);
    tbody.append(rowEl('real', real, true));
    rows.forEach((s, i) => tbody.append(rowEl(`shuffle ${i + 1}`, s, false)));
    const mx = rows.map(maxOf);
    live.textContent = rows.length ? `${rows.length} shuffles. The last column holds ${rows.length} largest scores; their middle value is ${f1(quantile(mx, 0.5))}.` : 'Only the real labels so far.';
    SYNC[idx] = () => { if (FM) FM.set({ expanded: liveSteps(POS6, rows.length ? rows[rows.length - 1] : real, rows.length, mx, 'position') }); };
    SYNC[idx]();
  }
  const add = (n) => { for (let i = 0; i < n && rows.length < 200; i++) rows.push(sc.score(shuffleLabels(r, W, W.strata))); draw(); };
  panel.append(badgeRow(), el('div', { class: 'kit-row' }, btn('Add a shuffle', () => add(1)), btn('Add 10', () => add(10)), btn('Reset', () => { rows.length = 0; r = KIT.rng(405); draw(); })),
    el('div', { class: 'c04-tablewrap' }, table), live,
    cap('Toy data (the 24 windows of step 1, six single positions). Each row is one shuffle, each column one shape; the last column copies the row\'s largest score. Step 4 uses only the last column; step 6 uses the whole table.'));
  draw();
}

function exMaxone(node) {
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: triangle of pairs with a winner', render: (p) => maxoneView(p, triangleLayout, 'Toy data: 900 windows, 28 pairs of positions, one real pairing planted at (−3,+2). Each press reshuffles the labels, rescores all 28 pairs and drops the tallest score onto the line. The winner is a different pair almost every time, and its score is well above a typical bar. Small grey numbers count each pair\'s wins.', 0) },
    { label: 'Demonstration 2: skyline', render: (p) => maxoneView(p, skylineLayout, 'Toy data. Each bar is one pair of positions. After a shuffle the line rises until it touches the tallest bar and leaves a mark on the ruler. The marks are the only thing kept.', 1) },
    { label: 'Demonstration 3: the shuffle table', render: (p) => shuffleTable(p, 2) },
  ]);
  node.querySelectorAll('.kit-tabs > button').forEach((b, i) => b.addEventListener('click', () => { if (SYNC[i]) SYNC[i](); }));
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('In shuffle ', m.inline(m.i('r', 'r')), ' every shape ', m.inline(m.i('t', 't')), ' in the family ', m.inline(m.sym('F')),
      ' gets a new score ', m.inline(m.sym('G2', { sub: 't', psup: 'r' })), '. Only the largest of them, ', m.inline(m.sym('M', { psup: 'r' })), ', is kept.'),
    math: m.math(m.sym('M', { psup: 'r' }), m.o('='), m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), m.sym('G2', { sub: 't', psup: 'r' }), m.o(','), m.space(1),
      m.i('r', 'r'), m.o('='), m.n('1'), m.o(','), m.o('…'), m.o(','), m.i('R', 'R')),
    source: 'Methods, "Stratified Westfall–Young max-T calibration and GPD tail": M^(r) = max over t in 𝓕 of T_t^(r); in these scans T is G²',
    legend: [
      { key: 'G2', sub: ['t'], psup: 'r', where: 'the small bar in each cell (Demonstration 1), each bar of the skyline (Demonstration 2), or one cell of a row of the table (Demonstration 3).' },
      { key: 't', where: 'one cell of the triangle, one bar, or one column of the table.' },
      { key: 'F', where: 'all 28 pairs of positions (Demonstrations 1 and 2), or the six positions (Demonstration 3).' },
      { key: 'M', psup: 'r', where: 'the crowned score and the dots under the axis (Demonstration 1), the rising line and the marks on the ruler (Demonstration 2), or the "largest" column (Demonstration 3).' },
      { key: 'r', where: 'one press of Shuffle once, or one row of the table.' },
      { key: 'g', where: 'the small squares at top right of Demonstration 1: darker means more event labels among those 10 windows.' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exMaxone);
}

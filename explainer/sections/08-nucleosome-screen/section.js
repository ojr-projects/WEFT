// Section 08-nucleosome-screen: Alternative stream — Assay-free rotational nucleosome screening.
// Real data from data/nucleosome_screen.json (benchmarks/rotational_nucleosome_screen.py).

const ID = '08-nucleosome-screen';
let K = null;
let DATA = null;

const E = (...a) => K.el(...a);
const S = (...a) => K.svg(...a);
const clear = (n) => { while (n && n.firstChild) n.removeChild(n.firstChild); };
const lin = (d0, d1, r0, r1) => (v) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
const mn = (s) => String(s).replace(/-/g, '−');
const fmtN = (x) => K.fmt.int(x);

const GROUP_COLOR = {
  ground_truth: 'var(--ink)',
  minor_in: 'var(--accent)',
  minor_out: 'var(--accent-2)',
  control: 'var(--muted)',
  landmark: 'var(--warn)',
};

const GROUP_LABEL = {
  ground_truth: 'MNase-seq dyads (map)',
  minor_in: 'Minor-in (~0°)',
  minor_out: 'Minor-out (~180°)',
  control: 'Flat control',
  landmark: 'Translational landmark',
};

function T(x, y, s, a = {}) {
  const { fill, ...rest } = a;
  const n = S('text', { x, y, ...rest }, s);
  if (fill) n.style.fill = fill;
  return n;
}

function tagRow(panel, { toy = false, text = '' }) {
  panel.append(E('div', { class: 'n8-tagrow' },
    toy ? K.toyBadge() : E('span', { class: 'n8-real' }, 'real data'),
    E('span', { class: 'n8-tagnote' }, text)));
}

function fitSinusoid(offs, vals, P = 10.30, lo = 16, hi = 75) {
  const w = (2 * Math.PI) / P;
  const xs = [], ys = [];
  for (let i = 0; i < offs.length; i++) {
    const a = Math.abs(offs[i]);
    if (a >= lo && a <= hi && vals[i] != null) { xs.push(offs[i]); ys.push(vals[i]); }
  }
  const n = xs.length;
  if (!n) return { c0: 0, cc: 0, cs: 0, amp: 0, r2: 0 };
  // 3x3 normal equations for [1, cos(wx), sin(wx)]
  let s00 = n, s01 = 0, s02 = 0, s11 = 0, s12 = 0, s22 = 0, b0 = 0, b1 = 0, b2 = 0;
  for (let i = 0; i < n; i++) {
    const c = Math.cos(w * xs[i]), s = Math.sin(w * xs[i]), y = ys[i];
    s01 += c; s02 += s; s11 += c * c; s12 += c * s; s22 += s * s;
    b0 += y; b1 += c * y; b2 += s * y;
  }
  const M = [[s00, s01, s02, b0], [s01, s11, s12, b1], [s02, s12, s22, b2]];
  for (let k = 0; k < 3; k++) {
    let p = k;
    for (let r = k + 1; r < 3; r++) if (Math.abs(M[r][k]) > Math.abs(M[p][k])) p = r;
    [M[k], M[p]] = [M[p], M[k]];
    const div = M[k][k] || 1e-12;
    for (let j = k; j < 4; j++) M[k][j] /= div;
    for (let r = 0; r < 3; r++) if (r !== k) {
      const f = M[r][k];
      for (let j = k; j < 4; j++) M[r][j] -= f * M[k][j];
    }
  }
  const [c0, cc, cs] = [M[0][3], M[1][3], M[2][3]];
  const mean = b0 / n;
  let ssTot = 0, ssRes = 0;
  for (let i = 0; i < n; i++) {
    const pred = c0 + cc * Math.cos(w * xs[i]) + cs * Math.sin(w * xs[i]);
    ssTot += (ys[i] - mean) ** 2;
    ssRes += (ys[i] - pred) ** 2;
  }
  return { c0, cc, cs, amp: Math.hypot(cc, cs), r2: ssTot > 1e-12 ? 1 - ssRes / ssTot : 0 };
}

let CLIP_SEQ = 0;

function drawWaveSvg(offs, series, opts = {}) {
  const W = opts.w || 580, H = opts.h || 205;
  const ml = 46, mr = 14, mt = 18, mb = 28;
  const xOf = lin(-75, 75, ml, W - mr);
  const lo = opts.fitLo ?? 16, hi = opts.fitHi ?? 75;
  const zoomDistal = opts.zoomDistal !== false;

  // Compute y-scale from distal window by default so huge +-2..5 bp motif spikes (e.g. 15x in SBS7a)
  // don't crush the 10.3 bp distal wave into a flat line.
  const pickRange = (arr) => {
    const out = [];
    for (let i = 0; i < offs.length; i++) {
      const v = arr[i];
      if (v == null || !Number.isFinite(v)) continue;
      if (!zoomDistal || (Math.abs(offs[i]) >= lo && Math.abs(offs[i]) <= hi)) out.push(Math.abs(v));
    }
    return out;
  };
  const sVals = pickRange(series);
  const rVals = opts.ref ? pickRange(opts.ref) : [];
  let maxAbs = opts.yMax;
  if (!maxAbs) {
    if (opts.norm && zoomDistal) {
      maxAbs = Math.max(2.4, Math.min(3.4, Math.max(0, ...sVals, ...rVals) * 1.12));
    } else {
      maxAbs = Math.max(0.015, ...sVals, ...rVals) * 1.18;
    }
  }
  if (!Number.isFinite(maxAbs) || maxAbs <= 0) maxAbs = 0.05;
  const yOf = lin(-maxAbs, maxAbs, H - mb, mt);
  const svg = S('svg', { viewBox: `0 0 ${W} ${H}`, class: 'n8-svg' });

  const clipId = `n8clip-${++CLIP_SEQ}`;
  const defs = S('defs', {}, S('clipPath', { id: clipId }, S('rect', { x: ml, y: mt, width: W - ml - mr, height: H - mt - mb })));
  svg.append(defs);

  // Distal window shading
  svg.append(S('rect', { x: xOf(-hi), y: mt, width: xOf(-lo) - xOf(-hi), height: H - mt - mb, fill: 'var(--surface-2)', opacity: 0.7 }));
  svg.append(S('rect', { x: xOf(lo), y: mt, width: xOf(hi) - xOf(lo), height: H - mt - mb, fill: 'var(--surface-2)', opacity: 0.7 }));
  // Zero line & anchor line
  svg.append(S('line', { x1: ml, x2: W - mr, y1: yOf(0), y2: yOf(0), stroke: 'var(--line)', 'stroke-width': 1.2 }));
  svg.append(S('line', { x1: xOf(0), x2: xOf(0), y1: mt, y2: H - mb, stroke: 'var(--muted)', 'stroke-dasharray': '3,3', 'stroke-width': 1 }));

  // Y ticks
  for (const v of [-maxAbs * 0.75, 0, maxAbs * 0.75]) {
    const yy = yOf(v);
    svg.append(S('line', { x1: ml - 4, x2: ml, y1: yy, y2: yy, stroke: 'var(--muted)' }));
    const lbl = opts.norm ? (v === 0 ? '0' : (v > 0 ? '+' : '−') + Math.abs(v).toFixed(1) + 'σ')
      : (v === 0 ? '0' : (v > 0 ? '+' : '−') + Math.abs(v).toFixed(maxAbs >= 0.2 ? 2 : 3));
    svg.append(T(ml - 7, yy + 3.5, lbl, { 'text-anchor': 'end', 'font-size': 9.5, class: 'n8-muted' }));
  }
  // X ticks
  for (const p of [-75, -50, -25, 0, 25, 50, 75]) {
    const xx = xOf(p);
    svg.append(S('line', { x1: xx, x2: xx, y1: H - mb, y2: H - mb + 4, stroke: 'var(--muted)' }));
    svg.append(T(xx, H - mb + 15, p === 0 ? '0' : (p > 0 ? '+' + p : '−' + (-p)), { 'text-anchor': 'middle', 'font-size': 9.5, class: 'n8-muted' }));
  }
  svg.append(T((ml + W - mr) / 2, H - 3, 'Offset from anchor (bp)', { 'text-anchor': 'middle', 'font-size': 9.5, class: 'n8-muted' }));

  const pathFor = (arr) => {
    let d = '', open = false;
    for (let i = 0; i < offs.length; i++) {
      const v = arr[i];
      if (v == null || Math.abs(offs[i]) <= (opts.skipCenter ?? 1)) { open = false; continue; }
      const cmd = open ? 'L' : 'M';
      d += `${cmd}${xOf(offs[i]).toFixed(1)},${yOf(v).toFixed(1)}`;
      open = true;
    }
    return d;
  };

  const clipped = series.some((v, i) => v != null && Math.abs(offs[i]) > (opts.skipCenter ?? 1) && Math.abs(v) > maxAbs * 1.02);
  const gPlot = S('g', { 'clip-path': `url(#${clipId})` });

  if (opts.ref) {
    gPlot.append(S('path', {
      d: pathFor(opts.ref), fill: 'none', stroke: 'var(--ink)',
      'stroke-width': 1.6, 'stroke-dasharray': '4,3', opacity: 0.65,
    }));
  }

  gPlot.append(S('path', {
    d: pathFor(series), fill: 'none', stroke: opts.color || 'var(--accent)',
    'stroke-width': 1.85, opacity: 0.92,
  }));

  if (opts.showFit) {
    const f = fitSinusoid(offs, series, opts.fitP || 10.30, lo, hi);
    let d = '';
    for (let x = -75; x <= 75; x += 0.5) {
      const y = f.c0 + f.cc * Math.cos((2 * Math.PI * x) / (opts.fitP || 10.30)) + f.cs * Math.sin((2 * Math.PI * x) / (opts.fitP || 10.30));
      d += (x === -75 ? 'M' : 'L') + `${xOf(x).toFixed(1)},${yOf(y).toFixed(1)}`;
    }
    gPlot.append(S('path', { d, fill: 'none', stroke: 'var(--bad)', 'stroke-width': 1.5, opacity: 0.85 }));
  }
  svg.append(gPlot);

  if (opts.title) {
    svg.append(T(ml + 4, mt - 5, opts.title, { 'font-size': 10.5, 'font-weight': 650 }));
  }
  if (clipped) {
    svg.append(T(W - mr - 2, mt + 10, 'center motif clipped to zoom wave', { 'text-anchor': 'end', 'font-size': 8.5, class: 'n8-muted' }));
  }
  return svg;
}

function drawPeriodogramSvg(spec, opts = {}) {
  const W = opts.w || 340, H = opts.h || 185;
  const ml = 38, mr = 14, mt = 18, mb = 28;
  const xOf = lin(8.0, 14.0, ml, W - mr);
  const maxR = Math.max(0.25, ...spec.map((p) => p[1])) * 1.12;
  const yOf = lin(0, Math.min(1.0, maxR), H - mb, mt);
  const svg = S('svg', { viewBox: `0 0 ${W} ${H}`, class: 'n8-svg' });

  // 10.3 bp reference band
  svg.append(S('rect', { x: xOf(10.0), y: mt, width: xOf(10.6) - xOf(10.0), height: H - mt - mb, fill: 'var(--accent-2)', opacity: 0.14 }));
  svg.append(S('line', { x1: xOf(10.3), x2: xOf(10.3), y1: mt, y2: H - mb, stroke: 'var(--accent-2)', 'stroke-dasharray': '3,3', 'stroke-width': 1.2 }));
  svg.append(T(xOf(10.3) + 3, mt + 10, '10.3 bp', { 'font-size': 9, fill: 'var(--accent-2)', 'font-weight': 700 }));

  svg.append(S('line', { x1: ml, x2: W - mr, y1: H - mb, y2: H - mb, stroke: 'var(--line)' }));
  svg.append(S('line', { x1: ml, x2: ml, y1: mt, y2: H - mb, stroke: 'var(--line)' }));

  for (const p of [8, 9, 10, 11, 12, 13, 14]) {
    const xx = xOf(p);
    svg.append(S('line', { x1: xx, x2: xx, y1: H - mb, y2: H - mb + 4, stroke: 'var(--muted)' }));
    svg.append(T(xx, H - mb + 14, String(p), { 'text-anchor': 'middle', 'font-size': 9.5, class: 'n8-muted' }));
  }
  const yTop = Math.min(1.0, maxR);
  for (const v of [0, yTop / 2, yTop]) {
    const yy = yOf(v);
    svg.append(S('line', { x1: ml - 3, x2: ml, y1: yy, y2: yy, stroke: 'var(--muted)' }));
    svg.append(T(ml - 6, yy + 3, v.toFixed(2), { 'text-anchor': 'end', 'font-size': 9, class: 'n8-muted' }));
  }
  svg.append(T((ml + W - mr) / 2, H - 3, 'Candidate period (bp)', { 'text-anchor': 'middle', 'font-size': 9.5, class: 'n8-muted' }));
  svg.append(T(ml + 4, mt - 5, opts.title || 'Sinusoid periodogram (R²)', { 'font-size': 10.5, 'font-weight': 650 }));

  const d = spec.map((pt, i) => `${i ? 'L' : 'M'}${xOf(pt[0]).toFixed(1)},${yOf(pt[1]).toFixed(1)}`).join('');
  svg.append(S('path', { d, fill: 'none', stroke: opts.color || 'var(--accent)', 'stroke-width': 2 }));
  return svg;
}

function normSeries(arr, offs, lo = 16, hi = 62) {
  const vals = [];
  for (let i = 0; i < arr.length; i++) {
    const a = Math.abs(offs[i]);
    if (a >= lo && a <= hi && arr[i] != null) vals.push(arr[i]);
  }
  const mean = vals.reduce((s, v) => s + v, 0) / Math.max(vals.length, 1);
  const sd = Math.sqrt(vals.reduce((s, v) => s + (v - mean) ** 2, 0) / Math.max(vals.length, 1)) || 1;
  return arr.map((v) => (v == null ? null : (v - mean) / sd));
}

function buildCompass(root) {
  const compassHost = root.querySelector('[data-nplot="compass"]');
  const compassRead = root.querySelector('[data-nread="compass"]');
  const ctrlHost = root.querySelector('[data-nctrl="overlay"]');
  const waveHost = root.querySelector('[data-nplot="overlay"]');
  const waveRead = root.querySelector('[data-nread="overlay"]');

  const byId = Object.fromEntries(DATA.entries.map((e) => [e.id, e]));
  const dyad = byId.MNase_dyads;
  let selectedId = 'SBS7a';
  let normalize = true;
  let zoomDistal = true;

  const quickIds = ['SBS7a', 'SBS4', 'SBS17b', 'SBS28', 'SBS18', 'SBS2', 'TSS_all_plus1nuc', 'CTCF_plus1nuc'];
  const btns = {};
  quickIds.forEach((id) => {
    const e = byId[id];
    const b = K.button(e.short, () => select(id));
    btns[id] = b;
    ctrlHost.append(b);
  });
  const normCb = E('input', { type: 'checkbox', checked: true });
  normCb.addEventListener('change', () => { normalize = normCb.checked; renderOverlay(); });
  const zoomCb = E('input', { type: 'checkbox', checked: true });
  zoomCb.addEventListener('change', () => { zoomDistal = zoomCb.checked; renderOverlay(); });
  ctrlHost.append(
    E('label', { class: 'n8-check' }, normCb, ' Normalise amplitude'),
    E('label', { class: 'n8-check' }, zoomCb, ' Zoom y-axis to distal wave'),
  );

  const dots = {};

  function renderCompass() {
    clear(compassHost);
    const W = 340, H = 310, cx = 170, cy = 158, R = 112;
    const svg = S('svg', { viewBox: `0 0 ${W} ${H}`, class: 'n8-svg' });

    // Concentric R² rings (0.2, 0.4, 0.6, 0.8)
    for (const r2 of [0.2, 0.4, 0.6, 0.8]) {
      const rr = (r2 / 0.85) * R;
      svg.append(S('circle', { cx, cy, r: rr, fill: 'none', stroke: 'var(--line)', 'stroke-dasharray': r2 === 0.2 ? '2,2' : null }));
      svg.append(T(cx + 3, cy - rr + 10, `R²=${r2.toFixed(1)}`, { 'font-size': 8.5, class: 'n8-muted' }));
    }
    // Noise dead-zone shading (R² < 0.10)
    svg.append(S('circle', { cx, cy, r: (0.10 / 0.85) * R, fill: 'var(--surface-2)', opacity: 0.9, stroke: 'var(--line)' }));

    // Horizontal axis: Minor-out (180°, left) <-> Minor-in (0°, right)
    svg.append(S('line', { x1: cx - R - 10, x2: cx + R + 10, y1: cy, y2: cy, stroke: 'var(--line)', 'stroke-width': 1.2 }));
    svg.append(S('line', { x1: cx, x2: cx, y1: cy - R - 6, y2: cy + R + 6, stroke: 'var(--line)', 'stroke-width': 1, 'stroke-dasharray': '3,3' }));

    svg.append(T(cx + R + 8, cy - 8, 'Minor-in', { 'text-anchor': 'end', 'font-size': 10.5, 'font-weight': 700, fill: 'var(--accent)' }));
    svg.append(T(cx + R + 8, cy + 13, '0° (A/T at 0)', { 'text-anchor': 'end', 'font-size': 8.5, class: 'n8-muted' }));
    svg.append(T(cx - R - 8, cy - 8, 'Minor-out', { 'text-anchor': 'start', 'font-size': 10.5, 'font-weight': 700, fill: 'var(--accent-2)' }));
    svg.append(T(cx - R - 8, cy + 13, '180° (dyad)', { 'text-anchor': 'start', 'font-size': 8.5, class: 'n8-muted' }));
    svg.append(T(cx, 15, 'Rotational Phase Compass (10.30 bp)', { 'text-anchor': 'middle', 'font-size': 11.5, 'font-weight': 700 }));

    // Custom label offsets so zero text overlaps
    const lblOff = {
      MNase_dyads: [-4, -12, 'middle'],
      SBS7a: [0, -10, 'middle'],
      SBS4: [-8, 15, 'end'],
      SBS17b: [8, 12, 'start'],
      SBS17a: [-6, 14, 'end'],
      SBS28: [8, 4, 'start'],
      SBS18: [8, 3, 'start'],
    };

    DATA.entries.forEach((e) => {
      const f = e.fit;
      const rad = (f.phase_deg * Math.PI) / 180;
      const rr = (Math.min(f.r2_103, 0.85) / 0.85) * R;
      const x = cx + rr * Math.cos(rad);
      const y = cy - rr * Math.sin(rad);
      const col = GROUP_COLOR[e.group];

      const g = S('g', { class: 'n8-click', tabindex: 0, role: 'button', 'aria-label': `${e.name}: R² at 10.3 bp is ${f.r2_103}, phase ${f.phase_deg} degrees` });
      if (e.id === 'MNase_dyads') {
        // Diamond marker for experimental MNase-seq ground truth
        const s = 7;
        g.append(S('polygon', { points: `${x},${y - s} ${x + s},${y} ${x},${y + s} ${x - s},${y}`, fill: col, stroke: 'var(--bg)', 'stroke-width': 1.5 }));
      } else {
        g.append(S('circle', { cx: x, cy: y, r: f.r2_103 >= 0.12 ? 6.2 : 4.2, fill: col, stroke: 'var(--bg)', 'stroke-width': 1.5, opacity: f.r2_103 >= 0.12 ? 0.95 : 0.7 }));
      }
      const ring = S('circle', { cx: x, cy: y, r: 10, fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2, opacity: 0 });
      g.append(ring);
      dots[e.id] = ring;

      if (lblOff[e.id]) {
        const [dx, dy, anch] = lblOff[e.id];
        g.append(T(x + dx, y + dy, e.short, { 'text-anchor': anch, 'font-size': 9.5, 'font-weight': 700, class: 'n8-halo' }));
      }
      g.append(S('title', {}, `${e.name}\nR²@10.3 = ${f.r2_103.toFixed(3)} · Phase = ${f.phase_deg}° (peak ${mn(f.peak_103_bp)} bp)`));
      g.addEventListener('click', () => select(e.id));
      g.addEventListener('mouseenter', () => {
        compassRead.textContent = `${e.short}: R²@10.3 = ${f.r2_103.toFixed(3)} · P* = ${f.period_bp} bp · phase = ${f.phase_deg}° (A/T peak ${mn(f.peak_103_bp)} bp) · ${e.pich_phase}`;
      });
      svg.append(g);
    });

    // Legend row at bottom
    const leg = [['MNase dyads', 'var(--ink)'], ['Minor-in', 'var(--accent)'], ['Minor-out', 'var(--accent-2)'], ['TSS/CTCF', 'var(--warn)'], ['Controls', 'var(--muted)']];
    let lx = 10;
    leg.forEach(([txt, col]) => {
      svg.append(S('circle', { cx: lx + 4, cy: H - 10, r: 3.5, fill: col }));
      svg.append(T(lx + 11, H - 7, txt, { 'font-size': 8.5, class: 'n8-muted' }));
      lx += txt.length * 5.2 + 20;
    });
    compassHost.append(svg);
  }

  function renderOverlay() {
    clear(waveHost);
    const e = byId[selectedId];
    const refArr = normalize ? normSeries(dyad.at_lor, DATA.offsets, 15, 62) : dyad.at_lor;
    const selArr = normalize ? normSeries(e.at_lor, DATA.offsets, 16, 75) : e.at_lor;
    const isDyad = e.id === 'MNase_dyads';
    const svg = drawWaveSvg(DATA.offsets, selArr, {
      w: 540, h: 215,
      ref: isDyad ? null : refArr,
      color: GROUP_COLOR[e.group],
      norm: normalize,
      zoomDistal,
      showFit: e.fit.r2_103 >= 0.12,
      fitP: 10.30,
      fitLo: isDyad ? 15 : 16,
      fitHi: isDyad ? 62 : 75,
      title: isDyad
        ? 'Human 147-bp MNase-seq dyads (detrended core interior ±15..±62 bp)'
        : `${e.name} (solid) vs. Human MNase-seq dyads (dashed)`,
    });
    waveHost.append(svg);
    const f = e.fit;
    const dPhase = Math.min(Math.abs(f.phase_deg - dyad.fit.phase_deg), 360 - Math.abs(f.phase_deg - dyad.fit.phase_deg));
    waveRead.textContent = `${e.short} (n = ${fmtN(e.n)}) · P* = ${f.period_bp} bp · R²@10.3 = ${f.r2_103.toFixed(3)} · phase = ${f.phase_deg}° (${dPhase.toFixed(0)}° from MNase dyads). ${e.note}`;
  }

  function select(id) {
    selectedId = id;
    Object.entries(btns).forEach(([k, b]) => b.setAttribute('aria-pressed', k === id ? 'true' : 'false'));
    Object.entries(dots).forEach(([k, ring]) => ring.setAttribute('opacity', k === id ? '1' : '0'));
    renderOverlay();
  }

  renderCompass();
  select('SBS7a');
}

function buildBenchmarkBars(root) {
  const host = root.querySelector('[data-nplot="bars"]');
  const sigs = DATA.entries.filter((e) => e.group !== 'ground_truth' && e.group !== 'landmark');
  const W = 440, rowH = 23, mt = 18, mb = 22, ml = 62, mr = 110;
  const H = mt + mb + sigs.length * rowH;
  const xOf = lin(0, 0.85, ml, W - mr);
  const svg = S('svg', { viewBox: `0 0 ${W} ${H}`, class: 'n8-svg' });

  svg.append(T(ml, 12, 'Distal R² at 10.30 bp (blind flanking DNA)', { 'font-size': 10, 'font-weight': 650 }));
  svg.append(S('line', { x1: xOf(0.12), x2: xOf(0.12), y1: mt, y2: H - mb, stroke: 'var(--line)', 'stroke-dasharray': '3,3' }));

  sigs.forEach((e, i) => {
    const y = mt + i * rowH + 4;
    const col = GROUP_COLOR[e.group];
    svg.append(T(ml - 6, y + 11, e.short, { 'text-anchor': 'end', 'font-size': 10, 'font-weight': 650 }));
    svg.append(S('rect', { x: ml, y, width: Math.max(2, xOf(e.fit.r2_103) - ml), height: 14, rx: 3, fill: col, opacity: 0.88 }));
    const tag = e.id === 'SBS28' ? 'NEW minor-in' : e.group === 'minor_in' ? 'minor-in ✓' : e.group === 'minor_out' ? 'minor-out ✓' : 'flat ✓';
    svg.append(T(xOf(e.fit.r2_103) + 5, y + 11, `${e.fit.r2_103.toFixed(2)} · ${tag}`, { 'font-size': 9.5, fill: e.id === 'SBS28' ? 'var(--accent)' : 'var(--muted)', 'font-weight': e.id === 'SBS28' ? 700 : 400 }));
  });
  host.append(svg);
}

function buildBoundaryCard(root) {
  const host = root.querySelector('[data-nplot="boundary"]');
  const byId = Object.fromEntries(DATA.entries.map((e) => [e.id, e]));
  const rows = [
    { e: byId.SBS17b, tag: '1-bp lock · R²=0.77', col: 'var(--accent)' },
    { e: byId.TSS_all_plus1nuc, tag: '±10 bp jitter · R²=0.08', col: 'var(--warn)' },
    { e: byId.CTCF_plus1nuc, tag: '±10 bp jitter · R²=0.003', col: 'var(--warn)' },
  ];
  const W = 440, H = 174, ml = 12, mr = 12, xOf = lin(-75, 75, ml, W - mr);
  const svg = S('svg', { viewBox: `0 0 ${W} ${H}`, class: 'n8-svg' });

  rows.forEach((r, idx) => {
    const yMid = 34 + idx * 54;
    const norm = normSeries(r.e.at_lor, DATA.offsets, 16, 75);
    svg.append(T(ml, yMid - 18, `${r.e.short}  (${r.tag})`, { 'font-size': 9.8, 'font-weight': 650, fill: r.col }));
    svg.append(S('line', { x1: ml, x2: W - mr, y1: yMid, y2: yMid, stroke: 'var(--line)', 'stroke-width': 1 }));
    let d = '';
    for (let i = 0; i < DATA.offsets.length; i++) {
      if (Math.abs(DATA.offsets[i]) <= 1) continue;
      const y = yMid - Math.max(-2.6, Math.min(2.6, norm[i])) * 6.8;
      d += (d ? 'L' : 'M') + `${xOf(DATA.offsets[i]).toFixed(1)},${y.toFixed(1)}`;
    }
    svg.append(S('path', { d, fill: 'none', stroke: r.col, 'stroke-width': 1.65 }));
  });
  host.append(svg);
}

// ---------- Step 1: Interactive Jitter Simulator ----------
function buildStepJitter(root) {
  const host = root.querySelector('[data-nmount="jitter"]');
  tagRow(host, { toy: true, text: '200 synthetic nucleosome-wrapped helices stacked with Gaussian anchor jitter σ (bp)' });

  const R = K.rng(801);
  const N = 200;
  const offs = [];
  for (let x = -75; x <= 75; x++) if (x !== 0) offs.push(x);
  // Pre-generate standard-normal shifts and tiny per-site noise so dragging is smooth & deterministic
  const zShifts = Array.from({ length: N }, () => R.normal());
  const siteNoise = offs.map(() => R.normal() * 0.012);

  const svgHost = E('div', {});
  const readout = E('p', { class: 'n8-readout', 'aria-live': 'polite' });

  function draw(sigma) {
    clear(svgHost);
    const w = (2 * Math.PI) / 10.30;
    const avg = offs.map((x, idx) => {
      let s = 0;
      for (let i = 0; i < N; i++) s += Math.cos(w * (x + sigma * zShifts[i]));
      return 0.12 * (s / N) + siteNoise[idx];
    });
    const f = fitSinusoid(offs, avg, 10.30, 4, 75);
    const survival = Math.exp((-2 * Math.PI * Math.PI * sigma * sigma) / (10.30 * 10.30));
    svgHost.append(drawWaveSvg(offs, avg, {
      w: 620, h: 195, yMax: 0.16, color: 'var(--accent-2)', showFit: true, fitP: 10.30, fitLo: 4, fitHi: 75,
      title: `Stacked average of 200 helices at anchor jitter σ = ${sigma.toFixed(1)} bp`,
    }));
    readout.textContent = `Anchor jitter σ = ${sigma.toFixed(1)} bp → theoretical wave survival = ${(survival * 100).toFixed(1)}% · empirical 10.3 bp R² = ${f.r2.toFixed(3)} · amplitude = ${f.amp.toFixed(3)}`;
  }

  const sl = K.slider({ label: 'Anchor jitter σ (bp)', min: 0, max: 6, step: 0.2, value: 0, format: (v) => v.toFixed(1) + ' bp', onInput: draw });
  const presets = E('div', { class: 'kit-row' },
    K.button('1-bp lock (mutations / cuts)', () => { sl.set(0.6); draw(0.6); }),
    K.button('2-bp wobble', () => { sl.set(2.0); draw(2.0); }),
    K.button('5-bp jitter (TSS / CTCF)', () => { sl.set(5.0); draw(5.0); }),
  );
  host.append(sl.el, presets, svgHost, readout);
  draw(0);
}

// ---------- Step 2: Gaffney MNase-seq Dyads Ground Truth ----------
function buildStepDyads(root) {
  const host = root.querySelector('[data-nmount="dyads"]');
  const dyad = DATA.entries.find((e) => e.id === 'MNase_dyads');
  tagRow(host, { text: `Gaffney et al. (2012) pooled 147-bp human MNase-seq dyads on chr10 (n = ${fmtN(dyad.n)})` });

  let showRaw = false;
  const grid = E('div', { class: 'n8-grid2' });
  const readout = E('p', { class: 'n8-readout' });

  function draw() {
    clear(grid);
    const arr = showRaw ? dyad.at_lor_raw : dyad.at_lor;
    grid.append(
      drawWaveSvg(DATA.offsets, arr, {
        w: 520, h: 210, color: 'var(--ink)', zoomDistal: !showRaw, showFit: !showRaw, fitP: 10.20, fitLo: 15, fitHi: 62,
        title: showRaw ? 'Raw ±75 bp A/T log-odds (note ±73 bp MNase cleavage spikes = +2.39)' : 'Core-detrended interior ±15..±62 bp (10.20 bp wave, peak −5.15 bp)',
      }),
      drawPeriodogramSvg(dyad.fit.spec, { w: 340, h: 210, color: 'var(--ink)', title: 'MNase dyads periodogram (±15..±62 bp)' }),
    );
    readout.textContent = showRaw
      ? 'Raw MNase-seq fragments carry a massive enzymatic A/T cleavage preference at ±73 bp (+2.39 log-OR, ~11×) plus a broad nucleosome-core GC dome.'
      : `Core interior (±15..±62 bp): P* = ${dyad.fit.period_bp} bp, R² = ${dyad.fit.r2.toFixed(3)} (R²@10.3 = ${dyad.fit.r2_103.toFixed(3)}), A/T peak at ${mn(dyad.fit.peak_103_bp)} bp (180.0° = minor-out at dyad 0).`;
  }

  const cb = E('input', { type: 'checkbox', checked: false });
  cb.addEventListener('change', () => { showRaw = cb.checked; draw(); });
  host.append(E('label', { class: 'n8-check' }, cb, ' Show raw ±75 bp profile (including ±73 bp MNase cut spikes)'), grid, readout);
  draw();
}

// ---------- Step 3: 9-Signature Blind Benchmark Explorer ----------
function buildStepSigs(root) {
  const host = root.querySelector('[data-nmount="sigs"]');
  const sigs = DATA.entries.filter((e) => e.group !== 'ground_truth' && e.group !== 'landmark');
  tagRow(host, { text: '1,529 external whole-genome tumours (non-PCAWG, hg19) — zero chromatin map used' });

  const rowBtns = E('div', { class: 'n8-controls' });
  const grid = E('div', { class: 'n8-grid2' });
  const readout = E('p', { class: 'n8-readout' });
  const btns = {};
  let curId = 'SBS28';
  let zoomDist = true;

  function show(id) {
    curId = id;
    const e = sigs.find((s) => s.id === id) || sigs[0];
    Object.entries(btns).forEach(([k, b]) => b.setAttribute('aria-pressed', k === e.id ? 'true' : 'false'));
    clear(grid);
    grid.append(
      drawWaveSvg(DATA.offsets, e.at_lor, {
        w: 520, h: 210, color: GROUP_COLOR[e.group], zoomDistal: zoomDist, showFit: e.fit.r2_103 >= 0.12, fitP: 10.30, fitLo: 16, fitHi: 75,
        title: `${e.name} — ±75 bp A/T log-odds (n = ${fmtN(e.n)})`,
      }),
      drawPeriodogramSvg(e.fit.spec, { w: 340, h: 210, color: GROUP_COLOR[e.group], title: `${e.short} periodogram (±16..±75 bp)` }),
    );
    const f = e.fit;
    readout.textContent = `${e.short}: P* = ${f.period_bp} bp · R² = ${f.r2.toFixed(3)} · R²@10.3 = ${f.r2_103.toFixed(3)} · phase = ${f.phase_deg}° (A/T peak ${mn(f.peak_103_bp)} bp) | Literature: ${e.pich_phase}. ${e.note}`;
  }

  sigs.forEach((e) => {
    const b = K.button(e.short, () => show(e.id));
    btns[e.id] = b;
    rowBtns.append(b);
  });
  const zcb = E('input', { type: 'checkbox', checked: true });
  zcb.addEventListener('change', () => { zoomDist = zcb.checked; show(curId); });
  rowBtns.append(E('label', { class: 'n8-check' }, zcb, ' Zoom y-axis to distal wave'));
  host.append(rowBtns, grid, readout);
  show('SBS28');
}

// ---------- Step 4: Classic Chromatin Landmarks (TSS & CTCF) ----------
function buildStepLandmarks(root) {
  const host = root.querySelector('[data-nmount="landmarks"]');
  const marks = DATA.entries.filter((e) => e.group === 'landmark');
  tagRow(host, { text: 'Real human RefSeq TSSs (hg19) and ENCODE GM12878 CTCF peaks — zero chromatin map used' });

  const rowBtns = E('div', { class: 'n8-controls' });
  const grid = E('div', { class: 'n8-grid2' });
  const readout = E('p', { class: 'n8-readout' });
  const btns = {};

  function show(id) {
    const e = marks.find((m) => m.id === id) || marks[0];
    Object.entries(btns).forEach(([k, b]) => b.setAttribute('aria-pressed', k === e.id ? 'true' : 'false'));
    clear(grid);
    grid.append(
      drawWaveSvg(DATA.offsets, e.at_lor, {
        w: 520, h: 200, color: 'var(--warn)', showFit: false, fitLo: 4, fitHi: 75,
        title: `${e.name} — detrended ±75 bp A/T log-odds (n = ${fmtN(e.n)})`,
      }),
      drawPeriodogramSvg(e.fit.spec, { w: 340, h: 200, color: 'var(--warn)', title: `${e.short} periodogram (flat at 10.3 bp)` }),
    );
    readout.textContent = `${e.name}: R²@10.3 = ${e.fit.r2_103.toFixed(3)} (best peak ${e.fit.period_bp} bp, R² = ${e.fit.r2.toFixed(3)}). ${e.note}`;
  }

  marks.forEach((e) => {
    const b = K.button(e.short, () => show(e.id));
    btns[e.id] = b;
    rowBtns.append(b);
  });
  host.append(rowBtns, grid, readout);
  show('TSS_all_plus1nuc');
}

export async function init(root, kit) {
  K = kit;
  DATA = await K.loadJson(ID, 'data/nucleosome_screen.json');

  buildCompass(root);
  buildBenchmarkBars(root);
  buildBoundaryCard(root);

  const built = new Set();
  const builders = {
    physics: () => buildStepJitter(root),
    dyads: () => buildStepDyads(root),
    signatures: () => buildStepSigs(root),
    landmarks: () => buildStepLandmarks(root),
    recipe: () => {},
  };

  root.querySelectorAll('details.step[data-nstep]').forEach((d) => {
    const key = d.dataset.nstep;
    const ensure = () => {
      if (d.open && !built.has(key) && builders[key]) {
        built.add(key);
        builders[key]();
      }
    };
    d.addEventListener('toggle', ensure);
    if (d.open) ensure();
  });

  const openBtn = root.querySelector('[data-nsteps="open"]');
  const closeBtn = root.querySelector('[data-nsteps="close"]');
  if (openBtn) openBtn.onclick = () => root.querySelectorAll('details.step').forEach((d) => { d.open = true; });
  if (closeBtn) closeBtn.onclick = () => root.querySelectorAll('details.step').forEach((d) => { d.open = false; });

  root.querySelectorAll('[data-ngoto]').forEach((a) => {
    a.addEventListener('click', (ev) => {
      ev.preventDefault();
      const target = root.querySelector(`details.step[data-nstep="${a.dataset.ngoto}"]`);
      if (target) { target.open = true; target.scrollIntoView({ behavior: 'smooth', block: 'start' }); }
    });
  });

  // Deep link support: #08-nucleosome-screen/<step>
  const openDeep = () => {
    const parts = location.hash.slice(1).split('/');
    if (parts[0] === ID && parts[1]) {
      const target = root.querySelector(`details.step[data-nstep="${parts[1]}"]`);
      if (target) { target.open = true; target.scrollIntoView({ block: 'start' }); }
    }
  };
  addEventListener('hashchange', openDeep);
  openDeep();
}

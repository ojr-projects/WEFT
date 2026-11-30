// Section 04-calibration, stage "tail". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; symbol layer added (tags on both demonstrations and the ladder,
// "In symbols" block with live steps for the planted pair at the current number of shuffles).
import { KIT, Ln, S, T, anim, axis, badgeRow, box, btn, cap, clear, cntGE, diamond, el, f1, fitTail, fmtP, getM, guard, hatch, pReported, pairName, progressInto, sup, tabbed, tog, withReal } from '../core.js';

// SY = ctx.sym and FM = the formula block ({el, set}); both set in mount() before anything is drawn.
let SY = null, FM = null;

/** The live "Step by step" items for the planted pair (−3,+2) at R shuffles. */
function liveSteps(R) {
  const m = SY.m, M = getM(), run = M.run, v = run.obs[M.planted], c = cntGE(run.maxima, R, v), fit = fitTail(run.maxima, R);
  const Rn = (s) => m.n(String(s), 'R'), G = () => m.sym('G2', { sub: 't' });
  const steps = [
    { note: `The floor at R = ${R} shuffles: no counted p-value can go below`,
      math: m.math(m.frac(m.n('1'), m.row(Rn(R), m.o('+'), m.n('1'))), m.o('='), m.n(fmtP(1 / (R + 1)))) },
    { note: `The planted pair (−3,+2) scores ${f1(v)}. ${c} of the ${R} shuffles had a largest score at least that big, so counting gives`,
      math: m.math(m.sym('padj'), m.paren(m.i('t', 't')), m.o('='), m.frac(m.row(m.n('1'), m.o('+'), m.n(String(c))), m.row(Rn(R), m.o('+'), m.n('1'))), m.o('='), m.n(fmtP((c + 1) / (R + 1)), 'padj')) },
  ];
  if (!fit) steps.push({ note: 'With fewer than 200 shuffles the program fits no curve, so the counted value stands.' });
  else {
    steps.push({ note: `The top ${fit.k} of the ${R} largest scores start at u = ${f1(fit.thr)}. With no bend (ξ = 0) the best-fitting σ is simply their average distance above u.`,
      math: m.math(m.sym('Nu'), m.o('='), m.n(String(fit.k), 'Nu'), m.space(1.2), m.i('u', 'u'), m.o('='), m.n(f1(fit.thr), 'u'), m.space(1.2), m.i('σ', 'sigma'), m.o('='), m.n(fit.sigma.toFixed(2), 'sigma')) });
    steps.push({ note: c < 10 ? 'Fewer than 10 shuffles reached the pair, so the program reports the value from the curve:' : '10 or more shuffles reached the pair, so the program keeps the counted value. The curve would give:',
      math: m.math(m.sub(m.i('p'), m.up('tail')), m.o('='), m.frac(m.n(String(fit.k), 'Nu'), Rn(R)), m.o('×'), m.exp(),
        m.paren(m.o('−'), m.frac(m.row(m.n(f1(v), 'G2'), m.o('−'), m.n(f1(fit.thr), 'u')), m.n(fit.sigma.toFixed(2), 'sigma'))), m.o('='), m.n(fmtP(fit.p(v)))) });
  }
  return steps;
}
function refresh(R) { if (FM) FM.set({ expanded: liveSteps(R) }); }

// the curve as a tag: p ≈ N_u/R · exp(−(G² − u)/σ)
const curveTag = () => ['p ≈ ', { k: 'Nu' }, '/', { k: 'R' }, ' · exp(−(', { k: 'G2' }, '− ', { k: 'u' }, ')/', { k: 'sigma' }, ')'];

function tailStair(panel) {
  const M = getM(), run = M.run, obs = run.obs, names = M.sc.names;
  const st = { R: 999, fit: 0, x: Math.round(obs[M.planted] * 10) / 10, a: null };
  const sv = box(720, 420, 'Counted p-values and the fitted tail'), live = el('p', { class: 'c04-live' }), stepBox = el('div');
  const rT = tog(['199', '499', '999'], (i) => { st.R = [199, 499, 999][i]; draw(); refresh(st.R); }, 2, 'Number of shuffles');
  const rLab = rT.el.querySelector('label'); if (rLab) SY.mark(rLab, 'R');
  const sl = KIT.slider({ label: 'Score marker', min: 0, max: 70, step: 0.1, value: st.x, format: (v) => (+v).toFixed(1), onInput: (v) => { st.x = v; draw(); } });
  panel.append(badgeRow(), stepBox, rT.el, el('div', { class: 'kit-row' }, btn('Fit the tail', () => fitAnim()), btn('Reset', () => sp.go(0))), sl.el, sv, live,
    cap('Toy data. Grey steps: p-values by counting. Teal line: a curve fitted to the top of the pile and extended, dashed where there are no shuffles. Points on the dashed part are in the right order, but their exact values depend on the fit.'));
  const x0 = 120, x1 = 700, sx = (v) => x0 + Math.min(v, 70) / 70 * (x1 - x0), y = (p) => 24 + Math.min(8, -Math.log10(p)) / 8 * 346;
  const words = ['1 in 1', '1 in 10', '1 in 100', '1 in 1,000', '1 in 10,000', '1 in 100,000', '1 in 1 million', '1 in 10 million', '1 in 100 million'];
  words.forEach((w, e) => sv.append(Ln(x0, y(Math.pow(10, -e)), x1, y(Math.pow(10, -e)), 'c04-grid'), T(x0 - 6, y(Math.pow(10, -e)) + 4, w, 't-s t-mut', { 'text-anchor': 'end' })));
  axis(sv, x0, x1, 374, 0, 70, 10, 'score (G²)');
  sv.append(T(x0, 14, 'share of shuffles with a largest score at least this big (log scale)', 't-s t-mut'));
  const fillH = hatch(sv), g = S('g'); sv.append(g);
  function draw(fitT = 1) {
    clear(g);
    const R = st.R, s = Array.from(run.maxima).slice(0, R).sort((a, b) => a - b), fit = fitTail(run.maxima, R);
    const fl = 1 / (R + 1);
    g.append(S('rect', { x: x0, y: y(fl), width: x1 - x0, height: Math.max(0, 370 - y(fl)), fill: fillH, opacity: 0.7 }), T(x1 - 4, y(fl) + 16, `counting stops here: 1/${R + 1}`, 't-s', { 'text-anchor': 'end' }));
    SY.tag(g, x0 + 6, y(fl) + 16, ['floor 1/(', { k: 'R' }, ' + 1)'], { parent: g });
    let d = `M${sx(0)} ${y(1)}`;
    for (let i = 0; i < R; i++) { if (s[i] > 70) break; d += `H${sx(s[i]).toFixed(1)}V${y((R - i) / (R + 1)).toFixed(1)}`; }
    d += `H${sx(70)}`;
    g.append(SY.mark(S('path', { d, class: 'f-none s-mut', 'stroke-width': 2 }), 'M'));
    if (fit && st.fit >= 1) {
      // label in the empty space left of the dotted line, below the staircase (it used to sit on the diamonds at the top)
      g.append(SY.mark(Ln(sx(fit.thr), y(fit.k / R) - 12, sx(fit.thr), 370, 's-acc2', { 'stroke-dasharray': '2 2' }), 'u'), T(sx(fit.thr) - 6, y(0.01) + 4, `top ${fit.k} of ${R} start at ${f1(fit.thr)}`, 't-s t-acc2', { 'text-anchor': 'end' }));
      SY.tag(g, sx(fit.thr) + 4, 366, 'u', { parent: g, fs: 14 });
      SY.tag(g, sx(fit.thr) - 6, y(0.01) + 22, [{ k: 'Nu' }, ` = ${fit.k} shuffles above `, { k: 'u' }], { parent: g, anchor: 'end' });
    }
    if (fit && st.fit >= 2) {
      const xEnd = fit.thr + (70 - fit.thr) * fitT, xTop = Math.min(fit.top, xEnd);
      g.append(S('rect', { x: sx(fit.top), y: 24, width: x1 - sx(fit.top), height: 346, class: 'f-warn', 'fill-opacity': 0.1 }), T(sx(fit.top) + 6, 40, 'extrapolated: no shuffles out here', 't-s t-warn'));
      g.append(Ln(sx(fit.thr), y(fit.p(fit.thr)), sx(xTop), y(fit.p(xTop)), 's-acc2', { 'stroke-width': 3 }));
      if (xEnd > fit.top) g.append(Ln(sx(fit.top), y(fit.p(fit.top)), sx(xEnd), y(Math.max(1e-8, fit.p(xEnd))), 's-acc2', { 'stroke-width': 2.5, 'stroke-dasharray': '7 5' }));
    }
    obs.forEach((v, k) => {
      const r = pReported(run.maxima, R, st.fit >= 2 ? fit : null, v), dd = SY.mark(diamond(sx(v), y(Math.max(1e-8, r.p)), k === M.planted ? 7 : 4.5, 'f-acc s-ink', { 'stroke-width': 0.8 }), 'G2');
      dd.append(S('title', {}, `pair (${names[k]}): score ${f1(v)}, p ${fmtP(r.p)} (${r.rule})`)); g.append(dd);
    });
    g.append(Ln(sx(st.x), 24, sx(st.x), 370, 's-ink', { 'stroke-width': 1, 'stroke-dasharray': '1 3' }));
    if (fit && st.fit >= 2) SY.tag(g, Math.min(sx(fit.top) + 6, x1 - 232), 62, curveTag(), { parent: g }); // after the marker line, so its halo hides the line
    const c = cntGE(run.maxima, R, st.x);
    let t = `Marker at ${st.x.toFixed(1)}: counted p = (${c} + 1) / (${R} + 1) = ${fmtP((c + 1) / (R + 1))}`;
    if (!fit) t += '. With fewer than 200 shuffles the program does not fit a tail; only counting is used.';
    else if (st.fit < 2) t += '. Press "Fit the tail" to read it from the curve.';
    else t += st.x > fit.thr ? `; from the curve: ${fmtP(fit.p(st.x))} = (${fit.k}/${R}) × exp(−(${st.x.toFixed(1)} − ${f1(fit.thr)}) / ${fit.sigma.toFixed(2)}).` : `; the curve only covers scores above ${f1(fit.thr)}.`;
    if (fit && st.fit >= 2) t += ` Planted pair (−3,+2) at ${f1(obs[M.planted])}: ${fmtP(pReported(run.maxima, R, fit, obs[M.planted]).p)} on the curve.`;
    live.textContent = t;
  }
  function fitAnim() { if (st.a) st.a.cancel(); st.fit = 2; st.a = anim(800, (t) => draw(t)); }
  const sp = KIT.stepper(stepBox, [
    { title: 'Counting.', text: 'Counted p-values form a staircase. It cannot go below the hatched band.', enter() { st.fit = 0; draw(); } },
    { title: 'The top of the pile.', text: 'Take the top quarter or so of the largest scores (the dotted teal line marks where they start). On this scale they fall along a nearly straight line.', enter() { st.fit = 1; draw(); } },
    { title: 'Fit and extend.', text: 'Fit a line to them and extend it. The planted pair reads a tiny p-value on the line (see the readout), where the staircase could only say "less than 1 over the number of shuffles plus one".', enter() { fitAnim(); } },
    { title: 'Change the number of shuffles.', text: 'Try 499 and 999. The floor moves a great deal; the line moves a little. At 199 the program does not fit a curve.', enter() { st.fit = 2; draw(); } },
  ]);
  refresh(st.R);
}

function tailZoom(panel) {
  const M = getM(), run = M.run;
  const st = { R: 999, x: 30, zoom: 1 };
  const top = box(720, 190, 'Pile of largest scores with the top part tinted'), zm = box(720, 250, 'Zoom into the top of the pile'), live = el('p', { class: 'c04-live' });
  const rT = tog(['199', '499', '999'], (i) => { st.R = [199, 499, 999][i]; draw(); refresh(st.R); }, 2, 'Number of shuffles');
  const rLab = rT.el.querySelector('label'); if (rLab) SY.mark(rLab, 'R');
  const zT = tog(['×1', '×1000'], (i) => { st.zoom = i ? 1000 : 1; draw(); }, 0, 'Zoom of lower panel height');
  const sl = KIT.slider({ label: 'Score marker', min: 10, max: 70, step: 0.1, value: st.x, format: (v) => (+v).toFixed(1), onInput: (v) => { st.x = v; draw(); } });
  panel.append(badgeRow(), rT.el, zT.el, sl.el, top, zm, live, cap('Toy data. The curve is fitted to the bars in the top part of the pile; past the last bar there is only the curve. The p-value is the area to the right of the score, times the share of shuffles in the top part.'));
  const sx = (v) => 40 + Math.min(v, 70) / 70 * 660;
  function draw() {
    clear(top); clear(zm);
    const R = st.R, fit = fitTail(run.maxima, R), cnt = new Array(140).fill(0);
    for (let r = 0; r < R; r++) cnt[Math.min(139, Math.floor(run.maxima[r] / 0.5))]++;
    const mx = Math.max(1, ...cnt);
    axis(top, 40, 700, 160, 0, 70, 10, 'largest score in each shuffle');
    cnt.forEach((c, b) => { if (c) { const inTop = fit && b * 0.5 >= fit.thr; top.append(SY.mark(S('rect', { x: sx(b * 0.5), y: 158 - c / mx * 130, width: sx(0.5) - sx(0) - 0.4, height: c / mx * 130, class: inTop ? 'f-acc2' : 'f-mut', 'fill-opacity': inTop ? 0.8 : 0.6 }), inTop ? 'Nu' : 'M')); } });
    if (!fit) { zm.append(T(40, 40, 'With fewer than 200 shuffles the program does not fit a tail.', 't-mut')); live.textContent = ''; return; }
    top.append(T(sx(fit.thr), 22, `top ${fit.k} of ${R}`, 't-s t-acc2'));
    SY.tag(top, sx(fit.thr), 40, [{ k: 'Nu' }, ` = ${fit.k} above `, { k: 'u' }, ` = ${f1(fit.thr)}`]);
    const zx = (v) => 40 + (Math.min(v, 70) - fit.thr) / (70 - fit.thr) * 660, ymax = 1.1 / fit.sigma / st.zoom, zy = (d) => 210 - Math.min(1, d / ymax) * 190;
    zm.append(Ln(40, 212, 700, 212, 'c04-axis'), T(370, 240, `score, from the start of the top part (${f1(fit.thr)}) upward`, 't-s t-mut', { 'text-anchor': 'middle' }));
    for (let v = Math.ceil(fit.thr / 5) * 5; v <= 70; v += 5) zm.append(Ln(zx(v), 212, zx(v), 216, 'c04-axis'), T(zx(v), 228, String(v), 't-s t-mut', { 'text-anchor': 'middle' }));
    SY.tag(zm, 34, 228, 'u', { anchor: 'end', fs: 14 });
    for (let b = Math.ceil(fit.thr / 0.5); b < 140; b++) {
      const c = cnt[b]; if (!c) continue;
      const dens = c / (fit.k * 0.5);
      zm.append(SY.mark(S('rect', { x: zx(Math.max(fit.thr, b * 0.5)), y: zy(dens), width: Math.max(0.5, zx(b * 0.5 + 0.5) - zx(Math.max(fit.thr, b * 0.5)) - 0.4), height: 210 - zy(dens), class: 'f-mut', 'fill-opacity': 0.6 }), 'Nu'));
    }
    const f = (x) => Math.exp(-(x - fit.thr) / fit.sigma) / fit.sigma;
    let dC = '', dA = '';
    for (let x = fit.thr; x <= 70.001; x += 0.1) dC += (dC ? 'L' : 'M') + `${zx(x).toFixed(1)} ${zy(f(x)).toFixed(1)}`;
    const xm = Math.max(fit.thr, st.x);
    dA = `M${zx(xm)} 210`; for (let x = xm; x <= 70.001; x += 0.1) dA += `L${zx(x).toFixed(1)} ${zy(f(x)).toFixed(1)}`; dA += `L${zx(70)} 210Z`;
    zm.append(S('rect', { x: zx(fit.top), y: 16, width: 700 - zx(fit.top), height: 194, class: 'f-warn', 'fill-opacity': 0.08 }), T(zx(fit.top) + 4, 30, 'no shuffles past here', 't-s t-warn'),
      S('path', { d: dA, class: 'f-acc2', 'fill-opacity': 0.45 }), S('path', { d: dC, class: 'f-none s-acc2', 'stroke-width': 2.5 }), Ln(zx(xm), 16, zx(xm), 210, 's-ink', { 'stroke-dasharray': '2 3' }));
    if (st.x >= fit.thr) { const right = zx(xm) < 430; SY.tag(zm, zx(xm) + (right ? 6 : -6), 56, ['area = exp(−(', { k: 'G2' }, ' − ', { k: 'u' }, ')/', { k: 'sigma' }, ')'], { anchor: right ? 'start' : 'end' }); }
    const area = Math.exp(-(xm - fit.thr) / fit.sigma);
    live.textContent = st.x < fit.thr ? `The curve only covers scores above ${f1(fit.thr)}. Move the marker right.` : `Area to the right of ${st.x.toFixed(1)} = ${fmtP(area)} of the top part, × ${fit.k}/${R} = p = ${fmtP(area * fit.k / R)}.` + (st.zoom === 1 ? '' : ' Lower panel heights are magnified 1000 times; tall bars are cut off.');
  }
  draw();
  refresh(st.R);
}

function tailLadder(host, real) {
  const s = real.sbs2, g2 = s.gpd.o2, R = s.n_perm, floor = 1 / (R + 1), hits = s.hits_o2;
  const sv = box(720, 560, 'Real p-values on a log ladder'), detail = el('p', { class: 'c04-live' });
  const yOf = (p) => { const L = -Math.log10(p); return L <= 4 ? 30 + L / 4 * 170 : 200 + (L - 4) / 146 * 330; };
  const lx = 200;
  for (let e = 0; e <= 4; e++) sv.append(Ln(lx - 30, yOf(Math.pow(10, -e)), lx + 30, yOf(Math.pow(10, -e)), 'c04-axis'), T(lx - 36, yOf(Math.pow(10, -e)) + 4, e === 0 ? '1' : '10' + sup(-e), 't-s t-mut', { 'text-anchor': 'end' }));
  for (let e = 10; e <= 150; e += 10) sv.append(Ln(lx - 30, yOf(Math.pow(10, -e)), lx + 30, yOf(Math.pow(10, -e)), 'c04-axis'), e === 10 ? null : T(lx - 36, yOf(Math.pow(10, -e)) + 4, '10' + sup(-e), 't-s t-mut', { 'text-anchor': 'end' }));
  sv.append(Ln(lx - 30, 30, lx - 30, 530, 'c04-axis'), Ln(lx + 30, 30, lx + 30, 530, 'c04-axis'), T(10, 552, 'Dashed orange line: the scale changes there (finer above, coarser below).', 't-s t-warn'), Ln(lx - 30, 200, lx + 30, 200, 's-warn', { 'stroke-dasharray': '3 2', 'stroke-width': 2 }));
  const hf = hatch(sv);
  sv.append(S('rect', { x: lx - 30, y: yOf(floor), width: 60, height: 530 - yOf(floor), fill: hf, opacity: 0.6 }), T(lx - 80, yOf(floor) + 14, `floor 1/${R + 1}`, 't-s', { 'text-anchor': 'end' }), Ln(lx - 78, yOf(floor) + 10, lx - 30, yOf(floor), 's-line'));
  SY.tag(sv, lx - 80, yOf(floor) + 30, ['1/(', { k: 'R' }, ' + 1)'], { anchor: 'end' });
  const pts = hits.map((h) => { const c = Math.round(h.p_emp * (R + 1)) - 1; return { h, y: yOf(h.p_adj), tail: c < 10 }; });
  let last = -Infinity;
  pts.slice().sort((a, b) => a.y - b.y).forEach((p) => { p.ly = Math.max(p.y, last + 15); last = p.ly; });
  pts.forEach((p) => {
    const g = S('g', { class: 'c04-click' }, S('circle', { cx: lx, cy: p.y, r: 4.5, class: p.tail ? 'f-acc2' : 'f-mut' }), Ln(lx + 6, p.y, lx + 52, p.ly - 4, 's-line'),
      T(lx + 56, p.ly, `${pairName(p.h)} score ${f1(p.h.g2)}: ${fmtP(p.h.p_adj)} (${p.tail ? 'from the curve' : 'counted'})`, p.tail ? 't-s t-acc2' : 't-s'));
    g.addEventListener('click', () => { detail.textContent = `${pairName(p.h)}: score ${f1(p.h.g2)}; counted p ${fmtP(p.h.p_emp)}; reported p ${fmtP(p.h.p_adj)} (${p.tail ? 'from the curve, because fewer than 10 of the ' + R + ' largest scores reached it' : 'counted'}).`; });
    sv.append(g);
  });
  const ck = hits.find((h) => h.off1 === -6 && h.off2 === 4);
  const check = btn('Check one', () => {
    if (!ck) return;
    const dlt = ck.g2 - g2.threshold, q = dlt / g2.sigma, ex = Math.exp(-q), frac = g2.n_exc / R;
    detail.textContent = `(−6,+4): ${f1(ck.g2)} − ${f1(g2.threshold)} = ${f1(dlt)}; ${f1(dlt)} / ${g2.sigma.toFixed(2)} = ${q.toFixed(2)}; exp(−${q.toFixed(2)}) = ${ex.toFixed(3)}; × ${frac} = ${fmtP(frac * ex)}. Counting gave ${Math.round(ck.p_emp * (R + 1))}/${R + 1} = ${fmtP(ck.p_emp)}.`;
  });
  host.append(el('div', { class: 'kit-row' }, check), sv, detail,
    cap(`Real numbers from one scan (SBS2, ${KIT.fmt.int(R)} shuffles): the ${hits.length} pairs with adjusted p at most 0.05. Every pair below the hatched band beat all ${KIT.fmt.int(R)} shuffles, so counting gives them the same value; the curve separates them. Where both apply they agree, as for (−6,+4). The curve here: p = ${g2.n_exc}/${KIT.fmt.int(R)} × exp(−(score − ${f1(g2.threshold)}) / ${g2.sigma.toFixed(2)}).`),
    el('p', { class: 'c04-src' }, 'Source: ' + s.source));
}

function exTail(node) {
  const M = getM();
  progressInto(node, M.run, 999, () => KIT.optionTabs(node, [
    { label: 'Demonstration 1: the staircase that runs out', render: tailStair },
    { label: 'Demonstration 2: zoom into the tail of the pile', render: tailZoom },
  ]));
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  const G = () => m.sym('G2', { sub: 't' }), ptail = () => m.sub(m.i('p'), m.up('tail'));
  const tailRatio = () => m.frac(m.sym('Nu'), m.i('R', 'R'));
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('Counting can never go below ', m.inline(m.frac(m.n('1'), m.row(m.i('R', 'R'), m.o('+'), m.n('1')))), '. Above ', m.inline(m.i('u', 'u')),
      ', the start of the top ', m.inline(m.sym('Nu')), ' shuffle maxima, the program fits a generalised Pareto curve and reads ', m.inline(ptail()),
      ' (our name) from it: the share of shuffles in the top part, times the curve\'s chance of reaching the score.'),
    math: [
      m.math(m.sym('padj'), m.paren(m.i('t', 't')), m.o('='), m.frac(m.row(m.n('1'), m.o('+'), m.sum(m.row(m.i('r', 'r'), m.o('='), m.n('1')), m.i('R', 'R')), m.ind(m.sym('M', { psup: 'r' }), m.o('≥'), G())),
        m.row(m.i('R', 'R'), m.o('+'), m.n('1'))), m.space(0.6), m.o('≥'), m.space(0.6), m.frac(m.n('1'), m.row(m.i('R', 'R'), m.o('+'), m.n('1')))),
      m.math(ptail(), m.paren(m.i('t', 't')), m.o('='), tailRatio(), m.sup(m.paren(m.n('1'), m.o('+'), m.i('ξ', 'xi'), m.frac(m.row(G(), m.o('−'), m.i('u', 'u')), m.i('σ', 'sigma'))),
        m.row(m.o('−'), m.n('1'), m.o('/'), m.i('ξ', 'xi'))), m.space(0.8), m.text('for'), m.space(0.4), G(), m.o('>'), m.i('u', 'u')),
      m.math(m.i('ξ', 'xi'), m.o('='), m.n('0'), m.o(':'), m.space(0.6), ptail(), m.paren(m.i('t', 't')), m.o('='), tailRatio(), m.exp(),
        m.paren(m.o('−'), m.frac(m.row(G(), m.o('−'), m.i('u', 'u')), m.i('σ', 'sigma')))),
    ],
    source: 'expanded from Methods, "Stratified Westfall–Young max-T calibration and GPD tail". The Methods give p_emp(t) and say a generalised Pareto curve with ξ ≥ 0 is fitted to the top 250 maxima above u; the two tail lines are what the program computes (rust/src/gpd.rs), and the name p_tail is ours',
    legend: [
      { key: 'G2', sub: ['t'], where: 'the diamonds in Demonstration 1; the dotted marker line stands for any score you choose.' },
      { key: 'M', psup: 'r', where: 'the grey staircase (Demonstration 1) and the grey bars (Demonstration 2).' },
      { key: 'R', where: 'the "Number of shuffles" buttons; the hatched floor sits at 1/(R + 1).' },
      { key: 'u', where: 'the dotted teal line (Demonstration 1); the left edge of the lower panel (Demonstration 2).' },
      { key: 'Nu', where: 'the teal bars right of u (Demonstration 2).' },
      { key: 'sigma', where: 'how steeply the teal line falls: a larger σ gives a flatter line.' },
      { key: 'xi', where: 'not drawn: the toy uses ξ = 0, which is why its curve is a straight line on the log scale.' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exTail);
  const ladder = body.querySelector('[data-fig="ladder"]');
  if (ladder) withReal(ladder, tailLadder);
}

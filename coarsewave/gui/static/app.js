/* coarsewave window: seven pages, each with its story (what it is for, what
 * the data say, what to do), walked through with Previous / Next. */
'use strict';
const $ = (id) => document.getElementById(id);
const api = {
  async get(path) { const r = await fetch(path); const j = await r.json(); if (!r.ok) throw new Error(j.error || r.statusText); return j; },
  async post(path, body) {
    const r = await fetch(path, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body || {}) });
    const j = await r.json(); if (!r.ok) throw new Error(j.error || r.statusText); return j;
  },
};
const IONS = ['UI', 'UII', 'Ne', 'Ar'];
const STATUS_COL = { solved: '#1a8f5a', filled: '#e08a00', failed: '#c62828', excluded: '#9aa3b2', pending: '#5b6475' };
const PAGES = [
  { id: 'data', name: 'Data' }, { id: 'instrument', name: 'Instrument' }, { id: 'solve', name: 'Solve' },
  { id: 'cavity', name: 'Cavity' }, { id: 'orders', name: 'Orders' }, { id: 'accuracy', name: 'Accuracy' },
  { id: 'save', name: 'Save' },
];
const RESULT_PAGES = ['cavity', 'orders', 'accuracy', 'save', 'all'];
const STAGES_BLIND = [['features', 'FP peaks and lamp lines'], ['sign', 'sign'], ['overlaps', 'order overlaps'],
  ['cavity search', 'cavity search'], ['narrow search', 'pin each order'], ['integers', 'integers'],
  ['cavity fit', 'cavity curve'], ['continuity', 'continuity'], ['wavelengths', 'wavelengths']];
const STAGES_REF = [['features', 'FP peaks and lamp lines'], ['overlaps', 'order overlaps'], ['integers', 'integers'],
  ['cavity fit', 'cavity curve'], ['continuity', 'continuity'], ['wavelengths', 'wavelengths']];
const ICON = { ok: '&#10003;', warn: '!', bad: '&#10007;', info: '&#8250;' };
const UI = {
  state: null, fiber: '', order: null, result: null, detail: null, version: -1, logNext: 0, pickedD: null,
  busy: false, page: 'data', poll: {}, visited: new Set(), independent: false, storyKey: '',
};
const P = {};

function fmt(v, d = 0) { return (v === null || v === undefined || !Number.isFinite(v)) ? '' : v.toFixed(d); }
function esc(s) { return String(s ?? '').replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c])); }
const olink = (o) => `<a href="#" data-order="${o}" title="look at order ${o}">${o}</a>`;
const olist = (arr, n = 8) => arr.slice(0, n).map(olink).join(', ') + (arr.length > n ? ` and ${arr.length - n} more` : '');
const plural = (n, w) => `${n} ${w}${n === 1 ? '' : 's'}`;

/* ---------------------------------------------------------------- plots -- */
function makePlots() {
  P.cavity = new Plot($('p_cavity'), { height: 260, logx: true, xlabel: 'cavity D = 2nd (mm)', ylabel: 'summed significance',
    onclick: (e) => { UI.pickedD = e.x; $('cav_pick').textContent = `clicked D = ${e.x.toFixed(5)} mm`; $('cav_use').disabled = !UI.fiber || UI.busy; drawCavity(); renderStory(true); } });
  P.dlam = new Plot($('p_dlam'), { height: 140, xlabel: '', ylabel: 'D (mm)', margin: { l: 64, r: 8, t: 6, b: 16 } });
  P.dres = new Plot($('p_dres'), { height: 120, xlabel: 'wavelength (nm)', ylabel: 'residual (m/s)', margin: { l: 64, r: 8, t: 4, b: 26 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.spec = new Plot($('p_spec'), { height: 260, logy: true, xlabel: 'wavelength (nm)', ylabel: 'HC flux' });
  P.ores = new Plot($('p_ores'), { height: 130, xlabel: 'pixel', ylabel: 'HC residual (m/s)' });
  P.spike = new Plot($('p_spike'), { height: 130, xlabel: 'M (FP order of the first peak)', ylabel: 'lines matched', margin: { l: 40, r: 8, t: 6, b: 26 } });
  P.mc = new Plot($('p_mc'), { height: 120, xlabel: '', ylabel: 'm at centre', margin: { l: 56, r: 8, t: 6, b: 16 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.dm = new Plot($('p_dm'), { height: 120, xlabel: 'order', ylabel: 'FP orders / order', margin: { l: 56, r: 8, t: 4, b: 26 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.res = new Plot($('p_res'), { height: 170, xlabel: 'wavelength (nm)', ylabel: 'HC residual (m/s)',
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.rms = new Plot($('p_rms'), { height: 100, xlabel: 'order', ylabel: 'rms (m/s)', margin: { l: 52, r: 8, t: 4, b: 26 },
    onclick: (e) => { if (e.hit) selectOrder(Math.round(e.hit.x)); } });
  P.nb = new Plot($('p_nb'), { height: 270, xlabel: 'order', ylabel: 'offset from the neighbours (m/s)', margin: { l: 56, r: 8, t: 6, b: 26 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
}

/* ------------------------------------------------------- setup (pages 1-2) -- */
function fillProfile(p) {
  $('wave_first').value = p.wave_first ?? '';
  $('wave_last').value = p.wave_last ?? '';
  $('wave_tol').value = p.wave_tol ?? 0.05;
  $('resolution').value = p.resolution ?? '';
  $('cav_min').value = p.cavity_mm ? p.cavity_mm[0] : '';
  $('cav_max').value = p.cavity_mm ? p.cavity_mm[1] : '';
  const ions = p.ions || ['UI', 'UII'];
  $('ions').innerHTML = IONS.map((i) => `<label class="chk"><input type="checkbox" value="${i}" ${ions.includes(i) ? 'checked' : ''}>${i}</label>`).join('');
  $('sign').value = String(p.sign || 0);
}

function readProfile() {
  const num = (id) => { const v = parseFloat($(id).value); return Number.isFinite(v) ? v : null; };
  const cmin = num('cav_min'), cmax = num('cav_max');
  return {
    wave_first: num('wave_first'), wave_last: num('wave_last'), wave_tol: num('wave_tol') ?? 0.05,
    resolution: num('resolution'), cavity_mm: (cmin !== null && cmax !== null) ? [cmin, cmax] : null,
    ions: [...$('ions').querySelectorAll('input:checked')].map((e) => e.value),
    sign: parseInt($('sign').value, 10) || 0,
  };
}

function renderSetup() {
  const s = UI.state;
  if (!s) return;
  if (document.activeElement !== $('folder')) $('folder').value = s.folder || (s.memory && s.memory.folder) || '';
  if ($('out').dataset.folder !== s.folder) {
    const by = (s.memory && s.memory.out_by_folder) || {};
    $('out').value = by[s.folder] || '';
    $('out').dataset.folder = s.folder;
  }
  $('instr').textContent = s.instrument ? `INSTRUME = ${s.instrument}  ·  ${plural((s.files || []).length, 'calibration file')}` : '';
  const sel = $('profile');
  const names = Object.keys(s.profiles || {});
  if (sel.options.length !== names.length) sel.innerHTML = names.map((n) => `<option>${esc(n)}</option>`).join('');
  if (sel.dataset.folder !== s.folder) {
    sel.value = s.profile_name; fillProfile(s.profile || s.profiles[s.profile_name]); sel.dataset.folder = s.folder;
  }
  // fibers: one row each, HC and FP choosers
  const files = s.files || [];
  const fibers = [...new Set(files.map((f) => f.fiber))].sort();
  if ($('fibers').dataset.folder === s.folder && $('fibers').rows.length) return;
  $('fibers').dataset.folder = s.folder;
  if (!fibers.length) { $('fibers').innerHTML = '<tr><td class="muted">no FP or HC file found yet</td></tr>'; return; }
  let html = '<tr><th>use</th><th>ref</th><th>fiber</th><th>HC</th><th>FP</th><th class="num">&Delta;t (h)</th></tr>';
  for (const fib of fibers) {
    const pr = (s.pairs || {})[fib] || {};
    const opt = (kind, chosen) => files.filter((f) => f.fiber === fib && f.kind === kind)
      .map((f) => `<option value="${esc(f.path)}" ${f.path === chosen ? 'selected' : ''}>${esc(f.name)} (MJD ${fmt(f.mjd, 3)})</option>`).join('');
    const ok = pr.hc && pr.fp;
    html += `<tr data-fiber="${esc(fib)}"><td><input type="checkbox" class="use" ${ok ? 'checked' : 'disabled'}></td>
      <td><input type="radio" name="ref" value="${esc(fib)}" ${fib === (s.ref || fibers[0]) ? 'checked' : ''}></td>
      <td>${esc(fib)}</td><td><select class="hc">${opt('HC', pr.hc)}</select></td><td><select class="fp">${opt('FP', pr.fp)}</select></td>
      <td class="num">${pr.dt_hours === null || pr.dt_hours === undefined ? '' : pr.dt_hours.toFixed(2)}</td></tr>`;
  }
  $('fibers').innerHTML = html;
  for (const el of $('fibers').querySelectorAll('input, select')) el.onchange = () => renderStory(true);
}

function readFibers() {
  const rows = [...$('fibers').querySelectorAll('tr[data-fiber]')];
  const fibers = [], pairs = {};
  let ref = '';
  for (const r of rows) {
    const fib = r.dataset.fiber;
    const hc = r.querySelector('select.hc').value, fp = r.querySelector('select.fp').value;
    if (r.querySelector('input.use').checked && hc && fp) { fibers.push(fib); pairs[fib] = { hc, fp }; }
    if (r.querySelector('input[name=ref]').checked) ref = fib;
  }
  if (!fibers.includes(ref)) ref = fibers[0] || '';
  return { fibers, pairs, ref };
}

/* ------------------------------------------------------------- results -- */
function renderTabs() {
  const s = UI.state;
  const fibers = s ? s.fibers : [];
  if (!fibers.includes(UI.fiber)) UI.fiber = fibers.includes(s.ref) ? s.ref : (fibers[0] || '');
  $('tabs').innerHTML = fibers.map((f) => {
    const sm = s.summary[f] || {};
    return `<button class="tab ${f === UI.fiber ? 'on' : ''}" data-f="${esc(f)}">${esc(f)}${f === s.ref ? '<span class="ref">ref</span>' : ''}
      <span class="mono small muted">${sm.n_orders ?? 0}/${sm.n_total ?? 0}</span></button>`;
  }).join('');
  for (const b of $('tabs').querySelectorAll('.tab')) b.onclick = async () => { UI.fiber = b.dataset.f; renderTabs(); await loadResult(); renderStory(true); };
  const sm = (s && s.summary[UI.fiber]) || {};
  $('fsummary').textContent = UI.fiber ? [
    `fiber ${UI.fiber}`, `D = ${fmt(sm.D_mm, 6)} mm at ${fmt(sm.lam_ref, 0)} nm`,
    sm.ref ? `(cavity from ${sm.ref})` : `(search ${fmt(sm.D0_mm, 4)} mm)`,
    `degree ${sm.degree ?? ''}`, `${sm.n_lines ?? 0} HC lines`, `rms ${fmt(sm.rms, 0)} m/s`,
    `median ${fmt(sm.median, 0)} m/s`, sm.n_filled ? `${sm.n_filled} filled` : '', `${sm.n_links ?? 0} overlaps linked`,
    sm.p_first ? `echelle orders ${sm.p_first}-${sm.p_last}` : '', `sign ${sm.sign > 0 ? '+1' : '-1'}`,
  ].filter(Boolean).join('  ·  ') : '';
}

async function loadResult() {
  if (!UI.fiber) { UI.result = null; return; }
  UI.result = await api.get(`/api/result?fiber=${encodeURIComponent(UI.fiber)}`);
  // a new folder or another fiber: plots show everything again
  const key = `${UI.state.folder}|${UI.fiber}|${UI.state.fibers.join('')}`;
  UI.keep = key === UI.viewKey;
  UI.viewKey = key;
  drawCavity(); drawDlam(); drawOrders(); drawIntegers(); drawResiduals(); drawNb();
  if (UI.order === null || UI.order >= UI.result.orders.length) {
    const seed = UI.result.orders.find((o) => (o.source || '').startsWith('seed')) || UI.result.orders[Math.floor(UI.result.orders.length / 2)];
    UI.order = seed ? seed.o : 0;
  }
  await loadOrder();
  UI.keep = true;
}

function drawCavity() {
  const r = UI.result;
  if (!r || !r.cavity_search) {
    P.cavity.setOpt({ title: r && r.summary && r.summary.ref ? `no search: the cavity comes from fiber ${r.summary.ref}` : '' });
    P.cavity.set([]); return;
  }
  const c = r.cavity_search, s = [];
  const probes = Object.keys(c.per);
  probes.forEach((o, i) => s.push({ type: 'line', x: c.D, y: c.per[o], color: ramp(i / Math.max(1, probes.length - 1)), alpha: 0.45, nohover: true }));
  s.push({ type: 'line', x: c.D, y: c.total, color: '#1d2330', width: 1.2, label: (i) => `D ${c.D[i].toFixed(5)} mm  sum ${c.total[i].toFixed(1)}` });
  s.push({ type: 'vlines', x: [c.peak], color: '#c62828', noextent: true, nohover: true });
  if (r.summary.D_mm) s.push({ type: 'vlines', x: [r.summary.D_mm], color: '#1a8f5a', y0: 0, y1: 0.2, noextent: true, nohover: true });
  if (UI.pickedD) s.push({ type: 'vlines', x: [UI.pickedD], color: '#e08a00', noextent: true, nohover: true });
  P.cavity.setOpt({ title: `probe orders ${c.probes.join(', ')}   peak ${c.peak.toFixed(5)} mm` + (r.cavity_override ? '  (your cavity)' : '') });
  P.cavity.set(s, { keepView: UI.keep });
}

function drawDlam() {
  const r = UI.result;
  if (!r || !r.cavity_points) { P.dlam.set([]); P.dres.set([]); return; }
  const p = r.cavity_points;
  const no = r.orders.length;
  const keep = p.keep.map((k, i) => k ? i : -1).filter((i) => i >= 0);
  const xs = keep.map((i) => p.lam[i]), cols = keep.map((i) => ramp(p.order[i] / Math.max(1, no - 1)));
  const sel = keep.filter((i) => p.order[i] === UI.order);
  const lab = (arr) => (j) => `order ${p.order[arr[j]]}  ${p.lam[arr[j]].toFixed(4)} nm  ${p.res[arr[j]].toFixed(0)} m/s`;
  P.dlam.set([
    { type: 'scatter', x: xs, y: keep.map((i) => p.D[i]), colors: cols, size: 1.5, label: lab(keep) },
    { type: 'line', x: r.cavity_curve.lam, y: r.cavity_curve.D, color: '#c62828', width: 1.2, nohover: true },
  ], { keepView: UI.keep });
  P.dres.set([
    { type: 'hline', value: 0, color: 'rgba(0,0,0,0.3)' },
    { type: 'scatter', x: xs, y: keep.map((i) => p.res[i]), colors: cols, size: 1.5, label: lab(keep), orders: keep.map((i) => p.order[i]) },
    { type: 'scatter', x: sel.map((i) => p.lam[i]), y: sel.map((i) => p.res[i]), color: '#000', size: 2.4, nohover: true, noextent: true },
  ], { keepView: UI.keep });
  $('dlam_info').textContent = `degree ${r.summary.degree}, ${keep.length} lines`;
}

function drawOrders() {
  const r = UI.result;
  if (!r) { $('orders').innerHTML = ''; return; }
  let html = '<tr><th></th><th class="num">ord</th><th class="num" title="echelle order number">p</th><th class="num">M</th><th>source</th><th class="num">&lambda; min</th><th class="num">&lambda; max</th><th class="num">FP</th><th class="num">HC</th><th class="num">match</th><th class="num">rms</th><th class="num" title="offset from what the neighbouring orders predict (m/s)">nb</th><th class="num">z</th><th>note</th></tr>';
  for (const o of r.orders) {
    html += `<tr data-o="${o.o}" class="${o.o === UI.order ? 'sel' : ''}">
      <td><span class="stat st-${o.status}" title="${o.status}"></span></td><td class="num">${o.o}</td><td class="num">${o.p ?? ''}</td>
      <td class="num ${o.forced ? 'forced' : ''}">${o.M ?? ''}</td><td>${esc(o.source)}</td>
      <td class="num">${fmt(o.lam_min, 2)}</td><td class="num">${fmt(o.lam_max, 2)}</td>
      <td class="num">${o.nfp}</td><td class="num">${o.nhc}</td><td class="num">${o.nmatch}</td>
      <td class="num">${fmt(o.rms, 0)}</td><td class="num ${Number.isFinite(o.nb) && Math.abs(o.nb) > 300 ? 'far' : ''}">${fmt(o.nb, 0)}</td><td class="num">${fmt(o.z, 1)}</td><td class="note" title="${esc(o.note)}">${esc(o.note)}</td></tr>`;
  }
  $('orders').innerHTML = html;
  for (const tr of $('orders').querySelectorAll('tr[data-o]')) tr.onclick = () => selectOrder(parseInt(tr.dataset.o, 10));
}

function intSteps(r) {
  const os = r.orders.filter((o) => o.m_centre !== null);
  const steps = [];
  for (let i = 1; i < os.length; i++) if (os[i].o === os[i - 1].o + 1) steps.push({ o: os[i].o, d: os[i - 1].m_centre - os[i].m_centre });
  return { os, steps };
}

function drawIntegers() {
  const r = UI.result;
  if (!r) return;
  const { os } = intSteps(r);
  const cols = os.map((o) => STATUS_COL[o.status] || '#aaa');
  const lab = (arr) => (i) => `order ${arr[i].o}  M ${arr[i].M}  m(centre) ${arr[i].m_centre.toFixed(2)}  ${arr[i].status} (${arr[i].source})`;
  P.mc.set([{ type: 'scatter', x: os.map((o) => o.o), y: os.map((o) => o.m_centre), colors: cols, size: 2.5, label: lab(os), orders: os.map((o) => o.o) }], { keepView: UI.keep });
  const dx = [], dy = [], dc = [], dord = [];
  for (let i = 1; i < os.length; i++) {
    if (os[i].o !== os[i - 1].o + 1) continue;
    dx.push(os[i].o - 0.5); dy.push(os[i - 1].m_centre - os[i].m_centre);
    dc.push(os[i].status === 'solved' && os[i - 1].status === 'solved' ? '#1f6fd1' : '#e08a00'); dord.push(os[i].o);
  }
  P.dm.set([{ type: 'scatter', x: dx, y: dy, colors: dc, size: 2.5, orders: dord,
    label: (i) => `orders ${dord[i] - 1}-${dord[i]}: ${dy[i].toFixed(3)} FP orders` }], { keepView: UI.keep });
}

function drawResiduals() {
  const r = UI.result;
  if (!r) return;
  const h = r.hc, no = r.orders.length;
  P.res.set([
    { type: 'hline', value: 0, color: 'rgba(0,0,0,0.3)' },
    { type: 'scatter', x: h.lam, y: h.res, colors: h.order.map((o) => ramp(o / Math.max(1, no - 1))), size: 1.5, orders: h.order,
      label: (i) => `order ${h.order[i]}  ${h.lam[i].toFixed(4)} nm  ${h.res[i].toFixed(0)} m/s` },
  ], { keepView: UI.keep });
  const os = r.orders;
  P.rms.set([{ type: 'bars', x: os.map((o) => o.o), y: os.map((o) => o.rms), colors: os.map((o) => o.o === UI.order ? '#000000' : (STATUS_COL[o.status] || '#aaa')),
    label: (i) => `order ${os[i].o}: ${fmt(os[i].rms, 0)} m/s, ${os[i].nmatch} lines` }], { keepView: UI.keep });
  $('res_info').textContent = `${r.summary.n_lines ?? 0} lines  rms ${fmt(r.summary.rms, 0)} m/s`;
}

function drawNb() {
  const r = UI.result;
  if (!r) return;
  const os = r.orders.filter((o) => Number.isFinite(o.nb));
  P.nb.set([
    { type: 'hline', value: 0, color: 'rgba(0,0,0,0.3)' },
    { type: 'hline', value: 300, color: 'rgba(184,95,0,0.55)' },
    { type: 'hline', value: -300, color: 'rgba(184,95,0,0.55)' },
    { type: 'scatter', x: os.map((o) => o.o), y: os.map((o) => o.nb), colors: os.map((o) => o.o === UI.order ? '#000' : (STATUS_COL[o.status] || '#aaa')),
      size: 2.6, orders: os.map((o) => o.o), label: (i) => `order ${os[i].o} (echelle ${os[i].p ?? '?'}): ${os[i].nb.toFixed(0)} m/s, ${os[i].status}` },
  ], { keepView: UI.keep });
  $('nb_info').textContent = Number.isFinite(r.summary.grating_offset) ? `median ${fmt(r.summary.grating_offset, 0)} m/s` : '';
}

/* ----------------------------------------------------------- one order -- */
async function selectOrder(o) {
  if (!UI.result || o === null || o === undefined || o < 0 || o >= UI.result.orders.length) return;
  UI.order = o;
  for (const tr of $('orders').querySelectorAll('tr[data-o]')) tr.classList.toggle('sel', parseInt(tr.dataset.o, 10) === o);
  const row = $('orders').querySelector(`tr[data-o="${o}"]`);
  if (row && !$('c_orders').hidden) row.scrollIntoView({ block: 'nearest' });
  drawDlam(); drawResiduals(); drawNb();
  await loadOrder();
}

async function loadOrder() {
  if (!UI.fiber || UI.order === null) return;
  UI.detail = await api.get(`/api/order?fiber=${encodeURIComponent(UI.fiber)}&o=${UI.order}&fp=${$('show_fp').checked ? 1 : 0}`);
  drawOrder();
}

function drawOrder() {
  const d = UI.detail;
  if (!d) return;
  const row = UI.result.orders[d.o];
  const byPix = $('by_pixel').checked || !d.wave;
  const X = byPix ? d.x : d.wave;
  $('order_title').textContent = `Order ${d.o}` + (row.p ? ` (echelle ${row.p})` : '');
  $('order_note').textContent = [`${d.status}`, d.M !== null ? `M = ${d.M} (${d.source})` : '', row.nmatch ? `${row.nmatch} lines, rms ${fmt(d.rms, 0)} m/s` : '',
    Number.isFinite(row.nb) ? `${fmt(row.nb, 0)} m/s from the neighbours` : '',
    row.lam_min ? `${fmt(row.lam_min, 3)}-${fmt(row.lam_max, 3)} nm` : `prior ${fmt(row.lam_prior, 1)} nm`, d.note].filter(Boolean).join('  ·  ');
  $('exclude').textContent = d.status === 'excluded' ? 'include' : 'exclude';
  $('mminus').disabled = $('mplus').disabled = d.M === null || UI.busy;
  $('mfree').disabled = !row.forced || UI.busy;
  // spectrum, catalog ticks above, detected lines below
  const pos = d.hc.filter((v) => v !== null && v > 0);
  const top = pos.length ? Math.max(...pos) : 1;
  const s = [{ type: 'line', x: X, y: d.hc, color: '#1f6fd1', width: 1, nohover: true }];
  if (d.fp) {
    const fpPos = d.fp.filter((v) => v !== null && v > 0);
    const k = fpPos.length ? top / Math.max(...fpPos) * 0.3 : 1;
    s.push({ type: 'line', x: X, y: d.fp.map((v) => v * k), color: 'rgba(60,60,60,0.35)', width: 1, nohover: true });
  }
  if (d.catalog && !byPix) {
    const c = d.catalog;
    s.push({ type: 'vlines', x: c.wave, colors: c.matched.map((m) => m ? '#1a8f5a' : 'rgba(90,100,120,0.30)'), y0: 0.88, y1: 1.0, noextent: true,
      label: (i) => `catalog ${c.wave[i].toFixed(4)} nm  flux ${fmt(c.flux[i], 0)}${c.matched[i] ? '  matched' : ''}` });
  }
  const L = d.lines;
  const lx = byPix ? L.x : L.x.map((x) => interp(x, d.x, d.wave));
  s.push({ type: 'vlines', x: lx, colors: L.matched.map((m) => m ? '#1a8f5a' : '#d23c3c'), y0: 0.0, y1: 0.06, noextent: true,
    label: (i) => `HC line ${byPix ? L.x[i].toFixed(2) + ' px' : lx[i].toFixed(4) + ' nm'}  amp ${L.amp[i].toPrecision(3)}${L.matched[i] ? '  matched' : '  not matched'}` });
  P.spec.setOpt({ xlabel: byPix ? 'pixel' : 'wavelength (nm)', title: 'ticks: catalog (top, green matched), HC lines found (bottom)' });
  P.spec.set(s);
  P.ores.set([{ type: 'hline', value: 0, color: 'rgba(0,0,0,0.3)' },
    { type: 'scatter', x: d.res.x, y: d.res.res, color: '#1a8f5a', size: 2, label: (i) => `${d.res.x[i].toFixed(1)} px  ${d.res.cat[i].toFixed(4)} nm  ${d.res.res[i].toFixed(0)} m/s` }]);
  if (d.pin) {
    const best = d.M;
    const ys = d.pin.score;
    P.spike.setOpt({ title: best !== null ? `chosen ${best}` : 'no integer' });
    P.spike.set([
      { type: 'line', x: d.pin.M, y: ys, color: '#4a5366', width: 1, nostep: true, label: (i) => `M ${d.pin.M[i]}: ${ys[i]} lines` },
      { type: 'vlines', x: best !== null ? [best] : [], color: '#1a8f5a', noextent: true, nohover: true },
    ]);
  } else { P.spike.setOpt({ title: d.source && d.source.startsWith('seed') ? 'seed order (no spike search)' : '' }); P.spike.set([]); }
}

function interp(x, xs, ys) {
  const i = Math.max(0, Math.min(xs.length - 2, Math.floor(x)));
  const a = ys[i], b = ys[i + 1];
  if (a === null || b === null) return null;
  return a + (b - a) * (x - i);
}

/* ----------------------------------------------------------------- pages -- */
function hasPairs() { const s = UI.state || {}; return Object.values(s.pairs || {}).some((p) => p.hc && p.fp); }
function solved() { const s = UI.state || {}; return (s.fibers || []).length > 0; }
function reachable(id) {
  if (id === 'data') return true;
  if (id === 'instrument' || id === 'solve') return hasPairs();
  return solved();
}
function whyNot(id) {
  if (id === 'instrument' || id === 'solve') return 'first choose a folder with HC and FP files (page 1)';
  return 'first solve (page 3)';
}
function bestPage() {
  const saved = localStorage.getItem('coarsewave_page');
  if (saved && reachable(saved)) return saved;
  return solved() ? 'cavity' : hasPairs() ? 'instrument' : 'data';
}

function goPage(id, fromHash = false) {
  if (!(PAGES.some((p) => p.id === id) || id === 'all')) id = bestPage();
  if (!reachable(id)) id = reachable('solve') ? (solved() ? 'cavity' : 'instrument') : 'data';
  const changed = id !== UI.page;
  UI.page = id;
  UI.visited.add(id);
  $('main').dataset.page = id;
  for (const card of document.querySelectorAll('main .card[data-pages]')) card.hidden = !card.dataset.pages.split(' ').includes(id);
  localStorage.setItem('coarsewave_page', id);
  if (!fromHash && location.hash !== '#' + id) history.pushState(null, '', '#' + id);
  renderStepper();
  if (id === 'solve') { renderRunSummary(); renderProgress(); }
  if (id === 'save') renderSave();
  renderStory(true);
  if (changed) window.scrollTo(0, 0);
}

function renderStepper() {
  const s = UI.state || {};
  const wl = readProfile();
  const done = {
    data: hasPairs(), instrument: hasPairs() && !!(wl.wave_first && wl.wave_last) && (solved() || UI.visited.has('instrument')),
    solve: solved(), cavity: solved() && UI.visited.has('cavity'), orders: solved() && UI.visited.has('orders'),
    accuracy: solved() && UI.visited.has('accuracy'), save: !!(s.last_save && s.last_save.length),
  };
  for (const b of document.querySelectorAll('.step')) {
    const id = b.dataset.page;
    const ok = reachable(id);
    b.disabled = !ok;
    b.title = ok ? '' : whyNot(id);
    b.classList.toggle('now', id === UI.page);
    b.classList.toggle('done', !!done[id] && id !== UI.page);
  }
  const ids = PAGES.map((p) => p.id);
  const i = UI.page === 'all' ? ids.length : ids.indexOf(UI.page);
  const prev = i > 0 ? ids[i - 1] : null;
  const next = i < ids.length - 1 ? ids[i + 1] : null;
  $('prev_page').disabled = !prev;
  $('prev_page').innerHTML = prev ? `&larr; ${PAGES.find((p) => p.id === prev).name}` : '&larr; Previous';
  $('next_page').disabled = !next || !reachable(next);
  $('next_page').innerHTML = next ? `Next: ${PAGES.find((p) => p.id === next).name} &rarr;` : 'Next &rarr;';
  $('next_page').title = next && !reachable(next) ? whyNot(next) : '';
  $('prev_page').dataset.go = prev || '';
  $('next_page').dataset.go = next || '';
}

/* ----------------------------------------------------------------- story -- */
// each page: a title, what it is for (text), and what the data say with what
// to do (checks: {lv, html, acts: [{label, act}]})
function storyData() {
  const s = UI.state || {};
  const files = s.files || [];
  const text = '<p>Everything starts from <b>one FP exposure and one HC (U/Ne lamp) exposure per fiber</b>, already extracted (e2ds or e2dsff files). Give the folder that holds them, check which pair each fiber uses, and where the products should go. These are set once: the next pages do not change them.</p>';
  const ck = [];
  if (!s.folder) ck.push({ lv: 'info', html: 'No folder yet: press <b>Browse&hellip;</b> (or type a path and press <b>Scan</b>).', acts: [{ label: 'Browse&hellip;', act: 'browse' }] });
  else if (!files.length) ck.push({ lv: 'bad', html: `No HC or FP file in <code>${esc(s.folder)}</code>. Is it the folder of the <b>extracted</b> files (two-dimensional: orders &times; pixels) and is <code>DPRTYPE</code> set in their headers?`, acts: [{ label: 'Browse&hellip;', act: 'browse' }] });
  else {
    const nhc = files.filter((f) => f.kind === 'HC').length, nfp = files.filter((f) => f.kind === 'FP').length;
    const shp = files[0].shape || [];
    ck.push({ lv: 'ok', html: `${plural(nhc, 'HC file')} and ${plural(nfp, 'FP file')} of <b>${esc(s.instrument || 'an unknown instrument')}</b>${shp.length === 2 ? `, ${shp[0]} orders &times; ${shp[1]} pixels` : ''}.` });
    const fibers = [...new Set(files.map((f) => f.fiber))].sort();
    const pairs = s.pairs || {};
    const okf = fibers.filter((f) => pairs[f] && pairs[f].hc && pairs[f].fp);
    const bad = fibers.filter((f) => !okf.includes(f));
    if (okf.length) ck.push({ lv: 'ok', html: `Fiber${okf.length > 1 ? 's' : ''} ${okf.join(', ')}: each has an HC and an FP. The reference is <b>${esc(readFibers().ref || okf[0])}</b>.` });
    for (const f of bad) ck.push({ lv: 'warn', html: `Fiber ${esc(f)} has no ${pairs[f] && pairs[f].hc ? 'FP' : 'HC'} file: it cannot be solved.` });
    for (const f of okf) {
      const dt = pairs[f].dt_hours;
      if (Number.isFinite(dt) && dt > 24) ck.push({ lv: 'warn', html: `Fiber ${esc(f)}: HC and FP taken ${dt.toFixed(0)} h apart; a drift between them would shift the solution's zero point. Pick a closer pair in the menus if there is one.` });
    }
    if (okf.length) ck.push({ lv: 'info', html: 'Next: <b>Instrument</b>, what the program needs to know about the spectrograph.', acts: [{ label: 'Next &rarr;', act: 'page:instrument' }] });
  }
  return { title: '1. Where are the calibration files?', text, checks: ck };
}

function storyInstrument() {
  const s = UI.state || {};
  const p = readProfile();
  const text = '<p>The program only needs to know <b>roughly which wavelengths the orders cover</b>: the centres of the first and last orders. Everything else may stay empty: the FP cavity is found from the data, and the resolving power only narrows the search. Each setting is explained in its row; most never change for a given instrument.</p>';
  const ck = [];
  const prof = $('profile').value;
  if (s.instrument && prof !== 'custom') ck.push({ lv: 'ok', html: `Profile <b>${esc(prof)}</b>, chosen from <code>INSTRUME = ${esc(s.instrument)}</code>.` });
  else ck.push({ lv: 'warn', html: `No profile knows <code>INSTRUME = ${esc(s.instrument || '?')}</code>: type its two wavelengths below (and a rough R if you know it).` });
  if (!p.wave_first || !p.wave_last) ck.push({ lv: 'bad', html: 'Type &lambda; first and &lambda; last: without them there is nothing to search.' });
  else {
    const shp = ((s.files || [])[0] || {}).shape || [];
    ck.push({ lv: 'ok', html: `Orders centred from about ${p.wave_first} to ${p.wave_last} nm${shp.length === 2 ? ` over ${shp[0]} orders` : ''}, each within ${(100 * p.wave_tol).toFixed(0)} %.` });
  }
  ck.push({ lv: 'info', html: p.resolution ? `R = ${p.resolution}: the cavity search is narrowed around it (0.5 R to 1.5 R).` : 'R empty: resolving powers from 30 000 to 250 000 are tried (a few seconds more).' });
  if (p.cavity_mm) ck.push({ lv: 'info', html: `Cavity searched between ${p.cavity_mm[0]} and ${p.cavity_mm[1]} mm only.` });
  if (p.wave_first && p.wave_last) ck.push({ lv: 'info', html: 'Next: <b>Solve</b>.', acts: [{ label: 'Next &rarr;', act: 'page:solve' }] });
  return { title: '2. What does the program need to know about the spectrograph?', text, checks: ck };
}

function storySolve() {
  const s = UI.state || {}, pl = UI.poll || {};
  const f = readFibers();
  const others = f.fibers.filter((x) => x !== f.ref);
  const ck = [];
  let text;
  if (pl.busy) {
    const st = [...STAGES_BLIND, ...STAGES_REF].find((x) => x[0] === pl.stage);
    text = `<p>Working on fiber <b>${esc(pl.running || '?')}</b>: ${esc(st ? st[1] : (pl.stage || pl.task || 'starting'))}. The stages light up below as they go; the log shows the details.</p>`;
  } else if (solved() && !pl.error) {
    text = '<p><b>Solved.</b> The verdict for each fiber is below; <b>look</b> opens one, <b>Next</b> walks through its solution. To solve again (after changing a setting on page 1 or 2), press <b>Solve</b>.</p>';
  } else {
    text = `<p>Press <b>Solve</b>. Fiber <b>${esc(f.ref || '?')}</b> (the reference) is solved from scratch: the program counts the FP peaks of every order, searches the cavity on a few probe orders, pins every order on its lamp lines, chooses their integers, fits the cavity curve, then checks every order against its neighbours.${others.length ? ` Then fiber${others.length > 1 ? 's' : ''} ${others.join(', ')} start${others.length > 1 ? '' : 's'} from its cavity.` : ''} This takes ten seconds to a minute.</p>`;
  }
  if (pl.error && !pl.busy) {
    ck.push({ lv: 'bad', html: `The run stopped: ${esc(pl.error)}` });
    ck.push({ lv: 'info', html: 'Usually the wavelengths: check &lambda; first and &lambda; last, then try a wider tolerance or no R.', acts: [
      { label: 'check the instrument', act: 'page:instrument' }, { label: 'tol 0.10 and solve again', act: 'tol10', run: true },
      { label: 'no R and solve again', act: 'noR', run: true }] });
  } else if (solved() && !pl.busy) {
    let few = false;
    for (const fib of s.fibers) {
      const sm = s.summary[fib] || {};
      const frac = (sm.n_orders || 0) / Math.max(1, sm.n_total || 1);
      few = few || frac < 0.7;
      const lv = frac >= 0.9 && sm.rms <= 150 ? 'ok' : frac >= 0.7 ? 'warn' : 'bad';
      ck.push({ lv, html: `Fiber <b>${esc(fib)}</b>${fib === s.ref ? ' (ref)' : ''}: ${sm.n_orders}/${sm.n_total} orders confirmed by their lamp lines${sm.n_filled ? `, ${sm.n_filled} filled from their neighbours` : ''}; ${sm.n_lines} lamp lines, rms ${fmt(sm.rms, 0)} m/s${Number.isFinite(sm.grating_offset) ? `; orders ${fmt(sm.grating_offset, 0)} m/s from their neighbours (median)` : ''}.`,
        acts: [{ label: 'look', act: `fiber:${fib}` }] });
    }
    if (few) ck.push({ lv: 'warn', html: 'Few orders solved in a fiber: the wavelengths may be off, or the search too narrow.', acts: [
      { label: 'check the instrument', act: 'page:instrument' }, { label: 'tol 0.10 and solve again', act: 'tol10', run: true },
      { label: 'no R and solve again', act: 'noR', run: true }] });
    ck.push({ lv: 'info', html: 'Next: <b>Cavity</b>: did the program find the etalon? The next three pages look at the solution of one fiber at a time.', acts: [{ label: 'Next &rarr;', act: 'page:cavity' }] });
  }
  return { title: '3. Solve', text, checks: ck };
}

function storyCavity() {
  const r = UI.result, s = UI.state || {};
  const ck = [];
  let text = '<p>Along an order, the FP peaks fix the <b>shape</b> of its wavelength scale. Two numbers are left: the etalon\'s <b>cavity D</b>, shared by every order, and one integer per order. To find D without knowing it, a few <b>probe orders</b> try every possible integer; their lamp lines then vote for the cavity at which they fall on catalog lines. <b>Left</b>: the votes of each probe (thin lines) and their sum (dark): the etalon is where they all agree, one sharp peak (red line). <b>Right</b>: once solved, every matched lamp line gives a value of D; the red curve is D(&lambda;) and its residuals are below.</p>';
  if (!r) return { title: '4. Did the program find the etalon?', text, checks: ck };
  const sm = r.summary || {};
  if (sm.ref) {
    text += `<p>Fiber <b>${esc(UI.fiber)}</b> started from fiber ${esc(sm.ref)}'s cavity (one etalon feeds every fiber), so it has no search of its own: its lamp lines only adjust that curve, on the right.</p>`;
  } else if (r.cavity_search) {
    const c = r.cavity_search;
    const peak = Math.max(...c.total.filter(Number.isFinite));
    const ratio = c.second > 0 ? peak / c.second : 99;
    if (ratio >= 2) ck.push({ lv: 'ok', html: `The ${c.probes.length} probe orders (${c.probes.join(', ')}) agree on one cavity, D = ${c.peak.toFixed(4)} mm: a peak ${ratio.toFixed(1)} times the next one. Clear.` });
    else ck.push({ lv: ratio >= 1.3 ? 'warn' : 'bad', html: `The cavity peak (D = ${c.peak.toFixed(4)} mm) is only ${ratio.toFixed(1)} times the next one. Compare the two: <b>click the other peak</b> in the left plot, then <b>Use clicked cavity</b>; keep the one that solves more orders with a smaller rms (<b>Automatic</b> goes back).` });
    if (UI.pickedD) ck.push({ lv: 'info', html: `You clicked D = ${UI.pickedD.toFixed(5)} mm.`, acts: [{ label: 'solve again from it', act: 'usecav', run: true }] });
    if (r.cavity_override) ck.push({ lv: 'info', html: `Solved from your cavity, D = ${(r.cavity_override / 1e6).toFixed(5)} mm.`, acts: [{ label: 'back to automatic', act: 'autocav', run: true }] });
  }
  if (r.cavity_points) {
    const p = r.cavity_points;
    const byOrder = {};
    p.keep.forEach((k, i) => { if (k) (byOrder[p.order[i]] = byOrder[p.order[i]] || []).push(p.res[i]); });
    const med = (a) => { const b = [...a].sort((x, y) => x - y); return b[Math.floor(b.length / 2)]; };
    const off = Object.entries(byOrder).filter(([, v]) => v.length >= 3 && Math.abs(med(v)) > 3000).map(([o]) => +o);
    const nk = p.keep.filter(Boolean).length;
    ck.push({ lv: 'ok', html: `${nk} lamp lines give the cavity curve: a polynomial of degree ${sm.degree}, D = ${fmt(sm.D_mm, 6)} mm at ${fmt(sm.lam_ref, 0)} nm.` });
    if (off.length) ck.push({ lv: 'bad', html: `The lines of order${off.length > 1 ? 's' : ''} ${olist(off)} sit kilometres per second off the curve: a wrong integer? See the Orders page.` });
    else ck.push({ lv: 'ok', html: 'No order sits apart from the curve (a wrong integer would put an order 12 to 30 km/s away).' });
  }
  ck.push({ lv: 'info', html: 'Next: <b>Orders</b>: does every order have the right integer?', acts: [{ label: 'Next &rarr;', act: 'page:orders' }] });
  return { title: '4. Did the program find the etalon?', text, checks: ck };
}

function storyOrders() {
  const r = UI.result;
  const text = '<p>Each order needs one integer: the interference order M of its first FP peak. A wrong one would shift the whole order by one FP period (12 to 30 km/s). It is checked three ways: the order\'s <b>own lamp lines</b> (bottom right of the order view: lines matched for each possible M, the right one a spike), the <b>trend across orders</b> (Integers, at the bottom: the FP order at the centre steps smoothly from one order to the next) and what the <b>neighbouring orders predict</b> (<b>nb</b> in the table). Click an order in the table, or a point in a plot, to look at it; &larr; &rarr; step through them.</p>';
  const ck = [];
  if (!r) return { title: '5. Does every order have the right integer?', text, checks: ck };
  const sm = r.summary || {};
  const os = r.orders;
  const filled = os.filter((o) => o.status === 'filled').map((o) => o.o);
  const failed = os.filter((o) => o.status === 'failed').map((o) => o.o);
  const n = sm.n_orders || 0, tot = sm.n_total || os.length;
  ck.push({ lv: n / tot >= 0.9 ? 'ok' : n / tot >= 0.7 ? 'warn' : 'bad', html: `${n} of ${tot} orders confirmed by their own lamp lines (green).` });
  if (filled.length) ck.push({ lv: 'info', html: `Order${filled.length > 1 ? 's' : ''} ${olist(filled)} (orange) ha${filled.length > 1 ? 've' : 's'} too few lamp lines (on NIRPS, 1.38 &micro;m is absorbed by water in the fibers): the integer comes from the neighbours' FP orders, which is usually as good.` });
  if (failed.length) ck.push({ lv: 'warn', html: `Order${failed.length > 1 ? 's' : ''} ${olist(failed)} (red) ha${failed.length > 1 ? 've' : 's'} no solution: no FP comb (nothing came through) or a comb that does not follow the neighbours.` });
  if (Number.isFinite(sm.cont_noise)) ck.push({ lv: 'ok', html: `The FP order of each order follows its neighbours to ${sm.cont_noise.toFixed(4)} FP order (median): a wrong integer would be off by 1, and would be corrected.` });
  const { steps } = intSteps(r);
  if (steps.length > 4) {
    const bad = steps.filter((st, i) => {
      const nb = steps.slice(Math.max(0, i - 3), i + 4).filter((_, k) => k !== Math.min(3, i)).map((q) => q.d).sort((a, b) => a - b);
      return Math.abs(st.d - nb[Math.floor(nb.length / 2)]) > 0.5;
    }).map((st) => st.o);
    ck.push(bad.length ? { lv: 'bad', html: `The integer steps jump near order ${olist(bad, 4)}: look at it, then try <b>M&minus;1</b> or <b>M+1</b>.` }
      : { lv: 'ok', html: 'The integer steps (bottom) are smooth.' });
  }
  const rmss = os.filter((o) => o.status === 'solved' && Number.isFinite(o.rms)).map((o) => o.rms).sort((a, b) => a - b);
  const med = rmss.length ? rmss[Math.floor(rmss.length / 2)] : 0;
  const why = {};
  for (const o of os) {
    const w = [];
    if (o.status === 'solved' && Number.isFinite(o.rms) && o.rms > 3 * med && o.rms > 200) w.push(`rms ${o.rms.toFixed(0)} m/s on ${o.nmatch} lines`);
    if (Number.isFinite(o.nb) && Math.abs(o.nb) > 300) w.push(`${o.nb.toFixed(0)} m/s from its neighbours`);
    if ((o.note || '').startsWith('candidates')) w.push('its candidates disagreed');
    if ((o.note || '').startsWith('moved')) w.push('integer corrected by continuity');
    if (w.length) why[o.o] = w;
  }
  const look = Object.keys(why).map(Number);
  if (look.length) ck.push({ lv: 'warn', html: 'Worth a look: ' + look.slice(0, 6).map((o) => `order ${olink(o)} (${why[o].join(', ')})`).join('; ') + (look.length > 6 ? '; ...' : '') + '.' });
  ck.push({ lv: 'info', html: 'If an order looks wrong: <b>M&minus;1</b> or <b>M+1</b> forces its integer and solves again (better if its rms drops and its lines turn green); <b>free M</b> undoes it; <b>exclude</b> leaves the order out.' });
  ck.push({ lv: 'info', html: 'Next: <b>Accuracy</b>: how good is the solution?', acts: [{ label: 'Next &rarr;', act: 'page:accuracy' }] });
  return { title: '5. Does every order have the right integer?', text, checks: ck };
}

function storyAccuracy() {
  const r = UI.result;
  const text = '<p>Two independent measures. <b>Left</b>: every matched lamp line against the solution, coloured by order, and the scatter of each order below. <b>Right</b>: how far each order\'s wavelengths sit from what its neighbouring orders predict (at a given pixel, wavelength &times; echelle order number changes smoothly from one order to the next); this one does not use the order\'s own lamp lines.</p>';
  const ck = [];
  if (!r) return { title: '6. How accurate is it?', text, checks: ck };
  const sm = r.summary || {};
  if (Number.isFinite(sm.rms)) ck.push({ lv: sm.rms <= 150 ? 'ok' : sm.rms <= 400 ? 'warn' : 'bad', html: `${sm.n_lines} lamp lines: robust rms ${fmt(sm.rms, 0)} m/s per line, median ${fmt(sm.median, 0)} m/s against the Redman et al. (2011) line list.` });
  if (Number.isFinite(sm.grating_offset)) {
    const far = r.orders.filter((o) => Number.isFinite(o.nb) && Math.abs(o.nb) > 300).map((o) => o.o);
    const last = r.orders.length - 1;
    const inner = far.filter((o) => o > 0 && o < last);
    ck.push({ lv: inner.length ? 'warn' : 'ok', html: `Each order sits ${fmt(sm.grating_offset, 0)} m/s (median) from its neighbours' prediction; ${far.length ? `beyond 300 m/s: order${far.length > 1 ? 's' : ''} ${olist(far)}${far.length && !inner.length ? ' (an end of the range, predicted from one side only: a few hundred m/s can be normal)' : ''}` : 'none beyond 300 m/s'}.` });
  }
  if (sm.p_first) ck.push({ lv: 'info', html: `Echelle orders ${sm.p_first} (first row) to ${sm.p_last} (last row), found as the numbers that make the wavelengths smoothest from order to order.` });
  ck.push({ lv: 'info', html: 'Next: <b>Save</b> the products.', acts: [{ label: 'Next &rarr;', act: 'page:save' }] });
  return { title: '6. How accurate is it?', text, checks: ck };
}

function storySave() {
  const s = UI.state || {};
  const out = $('out').value || ((s.folder || 'FOLDER') + '/coarsewave_output');
  const text = `<p>The products go to <code>${esc(out)}</code>: for each fiber, the wavelength of every pixel with APERO's header keywords, and tables of its orders, FP peaks and lamp lines; once, the cavity file APERO reads, a summary of the run and the figures (listed below).</p>`;
  const ck = [];
  if (s.last_save && s.last_save.length) ck.push({ lv: 'ok', html: `Saved ${plural(s.last_save.length, 'file')} (links below). Done; to change anything, go back to any page, and <b>Solve</b> again re-runs everything.` });
  else ck.push({ lv: 'info', html: 'Press <b>Save products</b>.', acts: [{ label: 'Save products', act: 'save', run: true }] });
  return { title: '7. Save the products', text, checks: ck };
}

function storyAll() {
  return { title: 'All panels', text: `<p>Every plot of fiber <b>${esc(UI.fiber)}</b> on one page. The numbered pages explain them one group at a time.</p>`, checks: [] };
}

const STORY = { data: storyData, instrument: storyInstrument, solve: storySolve, cavity: storyCavity, orders: storyOrders, accuracy: storyAccuracy, save: storySave, all: storyAll };

function renderStory(force = false) {
  const b = STORY[UI.page]();
  const key = JSON.stringify(b) + UI.busy;
  if (!force && key === UI.storyKey) return;
  UI.storyKey = key;
  $('story_title').innerHTML = b.title;
  $('story_text').innerHTML = b.text;
  $('story_checks').innerHTML = (b.checks || []).map((c) => `<li class="${c.lv}"><span class="ic">${ICON[c.lv]}</span><span>${c.html}${(c.acts || [])
    .map((a) => `<button class="act small ${a.act.startsWith('page:') ? 'primary' : ''}" data-act="${esc(a.act)}" ${a.run && UI.busy ? 'disabled' : ''}>${a.label}</button>`).join('')}</span></li>`).join('');
  $('fiberbar').hidden = !RESULT_PAGES.includes(UI.page) || !solved();
  $('fsummary').hidden = !RESULT_PAGES.includes(UI.page);
  for (const btn of $('story').querySelectorAll('button[data-act]')) btn.onclick = () => storyAct(btn.dataset.act);
  for (const a of $('story').querySelectorAll('a[data-order]')) a.onclick = (e) => { e.preventDefault(); showOrder(parseInt(a.dataset.order, 10)); };
}

async function showOrder(o) {
  if (UI.page !== 'orders' && UI.page !== 'all') goPage('orders');
  await selectOrder(o);
  const row = $('orders').querySelector(`tr[data-o="${o}"]`);
  if (row) row.scrollIntoView({ block: 'center' });
}

async function storyAct(act) {
  if (act.startsWith('page:')) return goPage(act.slice(5));
  if (act.startsWith('fiber:')) { UI.fiber = act.slice(6); renderTabs(); await loadResult(); return goPage('cavity'); }
  if (act === 'browse') return browse();
  if (act === 'save') return doSave();
  if (act === 'usecav') { if (UI.pickedD) act0('cavity', { D: UI.pickedD * 1e6 }); return; }
  if (act === 'autocav') { UI.pickedD = null; $('cav_pick').textContent = ''; act0('cavity_auto'); return; }
  if (act === 'tol10') { $('wave_tol').value = 0.10; return doSolve(); }
  if (act === 'noR') { $('resolution').value = ''; return doSolve(); }
}

/* ------------------------------------------------------ solve and save pages -- */
function renderRunSummary() {
  const f = readFibers(), p = readProfile();
  const others = f.fibers.filter((x) => x !== f.ref);
  const blind = $('independent').checked;
  $('run_summary').innerHTML = f.fibers.length ? `Will solve ${blind ? `every fiber from scratch: ${f.fibers.join(', ')}` : `fiber <b>${esc(f.ref)}</b> from scratch${others.length ? `, then ${others.join(', ')} from its cavity` : ''}`}; profile <b>${esc($('profile').value)}</b>: &lambda; ${p.wave_first ?? '?'} to ${p.wave_last ?? '?'} nm, tol ${p.wave_tol}, R ${p.resolution ?? 'unknown'}${p.cavity_mm ? `, cavity ${p.cavity_mm[0]}-${p.cavity_mm[1]} mm` : ''}, sign ${p.sign === 0 ? 'auto' : p.sign}. <a href="#instrument">change</a>`
    : '<span class="muted">No fiber selected (page 1).</span>';
}

function renderProgress() {
  const pl = UI.poll || {}, s = UI.state || {};
  let plan = pl.busy && pl.plan && pl.plan.length ? pl.plan : (s.fibers || []);
  if (!pl.busy && s.ref && plan.includes(s.ref)) plan = [s.ref, ...plan.filter((f) => f !== s.ref)];
  if (!plan.length) { $('progress').innerHTML = ''; return; }
  const first = (pl.busy && pl.plan && pl.plan.length) ? pl.plan[0] : s.ref;
  $('progress').innerHTML = plan.map((fib) => {
    const blind = fib === first || UI.independent || !s.ref;
    const stages = blind ? STAGES_BLIND : STAGES_REF;
    const running = pl.busy && pl.running === fib;
    const done = (pl.done || []).includes(fib) || (!pl.busy && (s.fibers || []).includes(fib));
    const idx = running ? stages.findIndex((st) => st[0] === pl.stage) : -1;
    const chips = stages.map((st, i) => `<span class="stage ${done ? 'done' : running ? (i < idx ? 'done' : i === idx ? 'now' : '') : ''}">${st[1]}</span>`).join('');
    const sm = s.summary && s.summary[fib];
    const res = done && sm && !running ? `<span class="res">${sm.n_orders}/${sm.n_total} orders, rms ${fmt(sm.rms, 0)} m/s</span>` : '';
    return `<div class="prow"><span class="fib">fiber ${esc(fib)}${fib === first && !UI.independent ? ' (ref)' : ''}</span>${chips}${res}</div>`;
  }).join('');
}

function renderSave() {
  const s = UI.state || {};
  $('out_show').textContent = $('out').value || ((s.folder || 'FOLDER') + '/coarsewave_output');
  const tag = s.profile_name || s.instrument || 'instrument';
  const rows = [
    ...(s.fibers || []).map((f) => [`${tag}_${f}_wavesol.fits`, `fiber ${f}: the wavelength (nm, vacuum) of every pixel, orders &times; pixels, with APERO's <code>WAVEnnnn</code> Chebyshev coefficients in the header; tables <code>ORDERS</code> (status, integer, echelle order, scatter, offset from the neighbours), <code>FP_LINES</code> (every FP peak: its interference order and wavelength) and <code>HC_LINES</code> (every matched lamp line and its residual).`]),
    ['cavity_length_ll_fit.dat', 'the cavity, in APERO\'s format: polynomial of d = D/2 (nm) against wavelength (nm), highest power first, one coefficient per line.'],
    ['summary.json', 'every number of the run, and the files used.'],
    [`${tag}_wavesol_figures.pdf`, 'the main plots of each fiber.'],
  ];
  $('products').innerHTML = '<tr><th>file</th><th>what it holds</th></tr>' + rows.map((r) => `<tr><td>${esc(r[0])}</td><td>${r[1]}</td></tr>`).join('');
}

async function doSolve() {
  const f = readFibers(), prof = readProfile();
  if (!prof.wave_first || !prof.wave_last) { goPage('instrument'); alert('Type the central wavelengths of the first and last orders.'); return; }
  if (!f.fibers.length) { goPage('data'); alert('No fiber selected.'); return; }
  UI.independent = $('independent').checked;
  try {
    await api.post('/api/run', { fibers: f.fibers, ref: f.ref, pairs: f.pairs, profile: prof, independent: UI.independent });
    UI.order = null; UI.visited = new Set(['data', 'instrument', 'solve']); UI.pickedD = null; $('cav_pick').textContent = '';
    if (UI.page !== 'solve') goPage('solve');
  } catch (e) { alert(e.message); }
}

async function doSave() {
  const b = $('save');
  b.disabled = true; b.textContent = 'saving...';
  $('saved').textContent = 'writing the products (the figures take a few seconds)...';
  try {
    const r = await api.post('/api/save', { out: $('out').value });
    $('saved').innerHTML = 'wrote: ' + r.written.map((p) => `<a href="/api/file?path=${encodeURIComponent(p)}" target="_blank">${esc(p.split('/').pop())}</a>`).join('') +
      `<span class="muted">in ${esc(r.written[0].split('/').slice(0, -1).join('/'))}</span>`;
    UI.state = await api.get('/api/state');
    renderStepper(); renderStory(true);
  } catch (e) { $('saved').textContent = ''; alert(e.message); }
  finally { b.disabled = UI.busy; b.textContent = 'Save products'; }
}

/* ------------------------------------------------------------------ help -- */
function flashCard(id) {
  const el = $(id);
  if (!el) return;
  // a card shows on some pages only: go to the first that has it
  if (el.dataset.pages && !el.dataset.pages.split(' ').includes(UI.page)) {
    const pg = el.dataset.pages.split(' ').find((p) => reachable(p));
    if (!pg) { alert(`That panel appears once ${whyNot(el.dataset.pages.split(' ')[0])}.`); return; }
    goPage(pg);
  }
  setTimeout(() => {
    el.scrollIntoView({ behavior: 'smooth', block: 'center' });
    el.classList.remove('flash'); void el.offsetWidth; el.classList.add('flash');
  }, 60);
}

async function openHelp(anchor) {
  const box = $('help_content');
  if (!box.dataset.loaded) {
    box.innerHTML = await (await fetch('/static/help.html')).text();
    box.dataset.loaded = '1';
    for (const a of box.querySelectorAll('a.show')) a.onclick = (e) => { e.preventDefault(); closeHelp(); flashCard(a.dataset.show); };
    for (const a of box.querySelectorAll('.help-toc a')) a.onclick = (e) => {
      e.preventDefault(); box.querySelector(a.getAttribute('href')).scrollIntoView({ block: 'start' });
    };
  }
  $('help').hidden = false;
  const target = anchor || `#h-${UI.page}`;
  const t = box.querySelector(target);
  if (t) t.scrollIntoView({ block: 'start' });
}
function closeHelp() { $('help').hidden = true; }

/* ------------------------------------------------------- choosing a folder -- */
// Browse: the system's folder dialog (macOS, Linux with a display); where there
// is none (e.g. through an ssh tunnel), the page's own folder list
async function browse() {
  const b = $('browse');
  b.disabled = true; b.textContent = 'choosing...';
  try {
    const r = await api.post('/api/pick_folder', { start: $('folder').value });
    if (r.path) { useFolder(r.path); return; }
    if (r.cancelled || r.busy) return;
    openFolders($('folder').value || '');
  } catch (e) { openFolders($('folder').value || ''); }
  finally { b.disabled = false; b.innerHTML = 'Browse&hellip;'; }
}

function useFolder(path) {
  closeFolders();
  if (UI.page !== 'data') goPage('data');
  $('folder').value = path;
  doScan();
}

async function doScan() {
  try {
    UI.state = await api.post('/api/scan', { folder: $('folder').value });
    $('fibers').dataset.folder = ''; $('profile').dataset.folder = '';
    renderSetup(); renderTabs(); renderStepper(); renderStory(true);
  } catch (e) { alert(e.message); }
}

async function openFolders(path) {
  $('fb').hidden = false;
  let r;
  try { r = await api.get('/api/ls?path=' + encodeURIComponent(path)); }
  catch (e) { $('fb_list').innerHTML = `<div class="fb-empty">${esc(e.message)}</div>`; return; }
  UI.fb = r;
  $('fb_path').value = r.path;
  $('fb_up').disabled = !r.parent;
  const nf = (n, more) => (n === null || n === undefined) ? 'no access' : `${n}${more ? '+' : ''} FITS`;
  const rows = r.dirs.map((d) => `<div class="fb-row ${d.nfits ? 'has' : ''}" data-name="${esc(d.name)}"><span class="nm">${esc(d.name)}/</span><span class="nf">${nf(d.nfits, d.more)}</span></div>`);
  $('fb_list').innerHTML = rows.join('') || `<div class="fb-empty">${r.error ? esc(r.error) : 'no subfolder'}</div>`;
  if (r.truncated) $('fb_list').innerHTML += '<div class="fb-empty">first 1000 subfolders shown</div>';
  for (const row of $('fb_list').querySelectorAll('.fb-row')) {
    row.onclick = () => openFolders(r.path.replace(/\/$/, '') + '/' + row.dataset.name);
  }
  $('fb_list').scrollTop = 0;
  $('fb_here').innerHTML = r.nfits ? `<span class="g">${nf(r.nfits, r.more)}</span> in this folder` : '<span class="muted">no FITS file in this folder: open a subfolder (bold ones hold some)</span>';
  const mem = (UI.state && UI.state.memory) || {};
  $('fb_recent').innerHTML = (mem.recent || []).map((f) => `<span class="chipb" data-path="${esc(f)}" title="${esc(f)}">${esc(f.split('/').slice(-2).join('/'))}</span>`).join('');
  for (const c of $('fb_recent').querySelectorAll('.chipb')) c.onclick = () => openFolders(c.dataset.path);
}
function closeFolders() { $('fb').hidden = true; }

/* -------------------------------------------------------------- actions -- */
async function act0(kind, extra = {}) {
  if (!UI.fiber) return;
  try { await api.post('/api/action', Object.assign({ fiber: UI.fiber, kind, o: UI.order }, extra)); }
  catch (e) { alert(e.message); }
}

function bind() {
  $('scan').onclick = doScan;
  $('folder').onkeydown = (e) => { if (e.key === 'Enter') doScan(); };
  $('browse').onclick = browse;
  $('fb_close').onclick = closeFolders;
  $('fb').onclick = (e) => { if (e.target === $('fb')) closeFolders(); };
  $('fb_up').onclick = () => { if (UI.fb && UI.fb.parent) openFolders(UI.fb.parent); };
  $('fb_home').onclick = () => openFolders((UI.fb && UI.fb.home) || '~');
  $('fb_path').onkeydown = (e) => { if (e.key === 'Enter') openFolders($('fb_path').value); };
  $('fb_use').onclick = () => { if (UI.fb) useFolder(UI.fb.path); };
  $('profile').onchange = () => { fillProfile(UI.state.profiles[$('profile').value]); renderStory(true); };
  for (const id of ['wave_first', 'wave_last', 'wave_tol', 'resolution', 'cav_min', 'cav_max', 'sign', 'out', 'independent']) {
    $(id).addEventListener('input', () => { renderStory(true); renderStepper(); if (UI.page === 'solve') renderRunSummary(); });
  }
  $('ions').addEventListener('change', () => renderStory(true));
  $('solve').onclick = doSolve;
  $('save').onclick = doSave;
  $('cav_use').onclick = () => { if (UI.pickedD) act0('cavity', { D: UI.pickedD * 1e6 }); };
  $('cav_auto').onclick = () => { UI.pickedD = null; $('cav_pick').textContent = ''; act0('cavity_auto'); };
  $('prev').onclick = () => selectOrder(UI.order - 1);
  $('next').onclick = () => selectOrder(UI.order + 1);
  $('show_fp').onchange = loadOrder;
  $('by_pixel').onchange = drawOrder;
  $('mminus').onclick = () => { const d = UI.detail; if (d && d.M !== null) act0('force', { M: d.M - 1 }); };
  $('mplus').onclick = () => { const d = UI.detail; if (d && d.M !== null) act0('force', { M: d.M + 1 }); };
  $('mfree').onclick = () => act0('free');
  $('exclude').onclick = () => act0(UI.detail && UI.detail.status === 'excluded' ? 'include' : 'exclude');
  $('help_open').onclick = () => openHelp();
  $('help_close').onclick = closeHelp;
  $('help').onclick = (e) => { if (e.target === $('help')) closeHelp(); };
  for (const b of document.querySelectorAll('.step')) b.onclick = () => goPage(b.dataset.page);
  $('prev_page').onclick = () => { if ($('prev_page').dataset.go) goPage($('prev_page').dataset.go); };
  $('next_page').onclick = () => { if ($('next_page').dataset.go) goPage($('next_page').dataset.go); };
  window.addEventListener('hashchange', () => goPage(location.hash.slice(1), true));
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && !$('fb').hidden) { closeFolders(); return; }
    if (e.key === 'Escape' && !$('help').hidden) { closeHelp(); return; }
    if (['INPUT', 'SELECT', 'TEXTAREA'].includes(document.activeElement.tagName)) return;
    if (e.key === '?') { openHelp(); e.preventDefault(); return; }
    if (!$('help').hidden || !$('fb').hidden) return;
    if (UI.page === 'orders' || UI.page === 'all') {
      if (e.key === 'ArrowLeft') { selectOrder(UI.order - 1); e.preventDefault(); }
      if (e.key === 'ArrowRight') { selectOrder(UI.order + 1); e.preventDefault(); }
    }
  });
  // log: at the top it stops following, at the bottom it follows again
  $('log_top').onclick = () => { $('log').scrollTop = 0; };
  $('log_bottom').onclick = () => { const b = $('log'); b.scrollTop = b.scrollHeight; };
  $('log').onscroll = logEdges;
}

function logEdges() {
  const b = $('log');
  $('log_top').disabled = b.scrollTop < 4;
  $('log_bottom').disabled = b.scrollHeight - b.scrollTop - b.clientHeight < 4;
}

/* ----------------------------------------------------------------- poll -- */
async function poll() {
  try {
    const r = await api.get(`/api/log?since=${UI.logNext}`);
    if (r.lines.length) {
      const box = $('log');
      const atBottom = box.scrollHeight - box.scrollTop - box.clientHeight < 30;
      const frag = document.createDocumentFragment();
      for (const l of r.lines) { const div = document.createElement('div'); div.className = `lv-${l.lv}`; div.textContent = l.t; frag.appendChild(div); }
      box.appendChild(frag);
      while (box.childNodes.length > 5000) box.removeChild(box.firstChild);
      if (atBottom) box.scrollTop = box.scrollHeight;
      logEdges();
      const last = r.lines[r.lines.length - 1];
      $('lastlog').textContent = last.t; $('lastlog').className = `mono small lv-${last.lv}`;
    }
    UI.logNext = r.next;
    const wasBusy = UI.busy;
    UI.busy = r.busy; UI.poll = r;
    const pill = $('status');
    pill.className = 'pill ' + (r.busy ? 'busy' : r.error ? 'err' : (UI.state && UI.state.fibers.length ? 'ok' : 'idle'));
    pill.textContent = r.busy ? (r.running ? `fiber ${r.running}: ${r.stage || 'starting'}` : (r.task || 'working')) : r.error ? 'error' : (UI.state && UI.state.fibers.length ? 'solved' : 'idle');
    $('task').textContent = r.busy ? r.task : (r.error ? r.error : '');
    for (const id of ['solve', 'save', 'scan', 'browse', 'cav_use', 'cav_auto', 'mminus', 'mplus', 'mfree', 'exclude']) {
      const el = $(id);
      if (r.busy) { el.dataset.wasDisabled = el.dataset.wasDisabled ?? String(el.disabled); el.disabled = true; }
      else if (el.dataset.wasDisabled !== undefined) { el.disabled = el.dataset.wasDisabled === 'true'; delete el.dataset.wasDisabled; }
    }
    if (r.version !== UI.version) {
      UI.version = r.version;
      UI.state = await api.get('/api/state');
      renderSetup(); renderTabs();
      if (!r.busy || UI.state.fibers.includes(UI.fiber)) await loadResult();
      if (!reachable(UI.page)) goPage(bestPage());
      renderStepper();
    }
    if (UI.page === 'solve') renderProgress();
    if (wasBusy !== r.busy) renderStepper();
    renderStory();
  } catch (e) {
    $('status').className = 'pill err'; $('status').textContent = 'no server';
  }
  setTimeout(poll, 700);
}

async function init() {
  makePlots();
  bind();
  UI.state = await api.get('/api/state');
  $('version').textContent = `v${UI.state.app_version}`;
  renderSetup(); renderTabs();
  if (UI.state.fibers.length) { await loadResult(); for (const p of ['data', 'instrument', 'solve']) UI.visited.add(p); }
  logEdges();
  goPage(location.hash ? location.hash.slice(1) : bestPage(), true);
  poll();
}
init();

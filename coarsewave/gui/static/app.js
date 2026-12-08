/* coarsewave window */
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
const UI = { state: null, fiber: '', order: null, result: null, detail: null, version: -1, logNext: 0, pickedD: null, busy: false };
const P = {};

function fmt(v, d = 0) { return (v === null || v === undefined || !Number.isFinite(v)) ? '' : v.toFixed(d); }
function esc(s) { return String(s ?? '').replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c])); }

/* ---------------------------------------------------------------- plots -- */
function makePlots() {
  P.cavity = new Plot($('p_cavity'), { height: 230, logx: true, xlabel: 'cavity D = 2nd (mm)', ylabel: 'summed significance',
    onclick: (e) => { UI.pickedD = e.x; $('cav_pick').textContent = `D = ${e.x.toFixed(5)} mm`; $('cav_use').disabled = !UI.fiber; drawCavity(); } });
  P.dlam = new Plot($('p_dlam'), { height: 120, xlabel: '', ylabel: 'D (mm)', margin: { l: 64, r: 8, t: 6, b: 16 } });
  P.dres = new Plot($('p_dres'), { height: 110, xlabel: 'wavelength (nm)', ylabel: 'residual (m/s)', margin: { l: 64, r: 8, t: 4, b: 26 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.spec = new Plot($('p_spec'), { height: 260, logy: true, xlabel: 'wavelength (nm)', ylabel: 'HC flux' });
  P.ores = new Plot($('p_ores'), { height: 130, xlabel: 'pixel', ylabel: 'HC residual (m/s)' });
  P.spike = new Plot($('p_spike'), { height: 130, xlabel: 'M (FP order of the first peak)', ylabel: 'lines matched', margin: { l: 40, r: 8, t: 6, b: 26 } });
  P.mc = new Plot($('p_mc'), { height: 120, xlabel: '', ylabel: 'm at centre', margin: { l: 56, r: 8, t: 6, b: 16 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.dm = new Plot($('p_dm'), { height: 120, xlabel: 'order', ylabel: 'FP orders / order', margin: { l: 56, r: 8, t: 4, b: 26 },
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.res = new Plot($('p_res'), { height: 150, xlabel: 'wavelength (nm)', ylabel: 'HC residual (m/s)',
    onclick: (e) => { if (e.hit && e.hit.series.orders) selectOrder(e.hit.series.orders[e.hit.index]); } });
  P.rms = new Plot($('p_rms'), { height: 90, xlabel: 'order', ylabel: 'rms (m/s)', margin: { l: 52, r: 8, t: 4, b: 26 },
    onclick: (e) => { if (e.hit) selectOrder(Math.round(e.hit.x)); } });
}

/* ----------------------------------------------------------------- setup -- */
function fillProfile(p) {
  $('wave_first').value = p.wave_first ?? '';
  $('wave_last').value = p.wave_last ?? '';
  $('wave_tol').value = p.wave_tol ?? 0.05;
  $('resolution').value = p.resolution ?? '';
  $('cav_min').value = p.cavity_mm ? p.cavity_mm[0] : '';
  $('cav_max').value = p.cavity_mm ? p.cavity_mm[1] : '';
  const ions = p.ions || ['UI', 'UII'];
  $('ions').innerHTML = IONS.map((i) => `<label class="chk"><input type="checkbox" value="${i}" ${ions.includes(i) ? 'checked' : ''}>${i}</label>`).join('');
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
  $('instr').textContent = s.instrument ? `INSTRUME ${s.instrument}` : '';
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
  if (!fibers.length) { $('fibers').innerHTML = files.length ? '' : '<tr><td class="muted">no FP/HC files scanned yet</td></tr>'; return; }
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
  }).join('') || '<span class="muted small">no solution yet: scan a folder, check the profile, solve</span>';
  for (const b of $('tabs').querySelectorAll('.tab')) b.onclick = async () => { UI.fiber = b.dataset.f; renderTabs(); await loadResult(); UI.guideKey = ''; };
  const sm = (s && s.summary[UI.fiber]) || {};
  $('fsummary').textContent = UI.fiber ? [
    `D = ${fmt(sm.D_mm, 6)} mm at ${fmt(sm.lam_ref, 0)} nm`,
    sm.ref ? `(cavity from ${sm.ref})` : `(search ${fmt(sm.D0_mm, 4)} mm)`,
    `degree ${sm.degree ?? ''}`, `${sm.n_lines ?? 0} HC lines`, `rms ${fmt(sm.rms, 0)} m/s`,
    `median ${fmt(sm.median, 0)} m/s`, sm.n_filled ? `${sm.n_filled} filled` : '', `${sm.n_links ?? 0} overlaps linked`,
    `sign ${sm.sign > 0 ? '+1' : '-1'}`,
  ].filter(Boolean).join('  ·  ') : '';
}

async function loadResult() {
  if (!UI.fiber) { UI.result = null; return; }
  UI.result = await api.get(`/api/result?fiber=${encodeURIComponent(UI.fiber)}`);
  // a new folder or another fiber: plots show everything again
  const key = `${UI.state.folder}|${UI.fiber}|${UI.state.fibers.join('')}`;
  UI.keep = key === UI.viewKey;
  UI.viewKey = key;
  drawCavity(); drawDlam(); drawOrders(); drawIntegers(); drawResiduals();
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
    P.cavity.setOpt({ title: r && r.summary && r.summary.ref ? `cavity taken from fiber ${r.summary.ref}` : '' });
    P.cavity.set([]); return;
  }
  const c = r.cavity_search, s = [];
  const probes = Object.keys(c.per);
  probes.forEach((o, i) => s.push({ type: 'line', x: c.D, y: c.per[o], color: ramp(i / Math.max(1, probes.length - 1)), alpha: 0.45, nohover: true }));
  s.push({ type: 'line', x: c.D, y: c.total, color: '#1d2330', width: 1.2, label: (i) => `D ${c.D[i].toFixed(5)} mm  sum ${c.total[i].toFixed(1)}` });
  s.push({ type: 'vlines', x: [c.peak], color: '#c62828', noextent: true, nohover: true });
  if (r.summary.D_mm) s.push({ type: 'vlines', x: [r.summary.D_mm], color: '#1a8f5a', y0: 0, y1: 0.2, noextent: true, nohover: true });
  if (UI.pickedD) s.push({ type: 'vlines', x: [UI.pickedD], color: '#e08a00', noextent: true, nohover: true });
  P.cavity.setOpt({ title: `probe orders ${c.probes.join(', ')}   peak ${c.peak.toFixed(5)} mm` + (r.cavity_override ? '  (user cavity)' : '') });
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
  const sm = r.summary;
  $('dlam_info').textContent = `degree ${sm.degree}, ${keep.length} lines`;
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

function drawIntegers() {
  const r = UI.result;
  if (!r) return;
  const os = r.orders.filter((o) => o.m_centre !== null);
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
    label: (i) => `orders ${dord[i] - 1}-${dord[i]}: ${dy[i].toFixed(2)} FP orders` }], { keepView: UI.keep });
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
  const sm = r.summary;
  $('res_info').textContent = `${sm.n_lines ?? 0} lines  rms ${fmt(sm.rms, 0)} m/s`;
}

/* ----------------------------------------------------------- one order -- */
async function selectOrder(o) {
  if (!UI.result || o === null || o === undefined || o < 0 || o >= UI.result.orders.length) return;
  UI.order = o;
  for (const tr of $('orders').querySelectorAll('tr[data-o]')) tr.classList.toggle('sel', parseInt(tr.dataset.o, 10) === o);
  const row = $('orders').querySelector(`tr[data-o="${o}"]`);
  if (row) row.scrollIntoView({ block: 'nearest' });
  drawDlam(); drawResiduals();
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
  $('order_title').textContent = `Order ${d.o}`;
  $('order_note').textContent = [`${d.status}`, d.M !== null ? `M = ${d.M} (${d.source})` : '', row.nmatch ? `${row.nmatch} lines, rms ${fmt(d.rms, 0)} m/s` : '',
    row.lam_min ? `${fmt(row.lam_min, 3)}-${fmt(row.lam_max, 3)} nm` : `prior ${fmt(row.lam_prior, 1)} nm`, d.note].filter(Boolean).join('  ·  ');
  $('exclude').textContent = d.status === 'excluded' ? 'include' : 'exclude';
  $('mminus').disabled = $('mplus').disabled = d.M === null;
  $('mfree').disabled = !row.forced;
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
  // residuals along the order
  P.ores.set([{ type: 'hline', value: 0, color: 'rgba(0,0,0,0.3)' },
    { type: 'scatter', x: d.res.x, y: d.res.res, color: '#1a8f5a', size: 2, label: (i) => `${d.res.x[i].toFixed(1)} px  ${d.res.cat[i].toFixed(4)} nm  ${d.res.res[i].toFixed(0)} m/s` }]);
  // the integer spike
  if (d.pin) {
    const best = d.M;
    const ys = d.pin.score;
    P.spike.setOpt({ title: best !== null ? `chosen ${best}` : 'no integer' });
    P.spike.set([
      { type: 'line', x: d.pin.M, y: ys, color: '#4a5366', width: 1, nostep: true, label: (i) => `M ${d.pin.M[i]}: ${ys[i]} lines` },
      { type: 'vlines', x: best !== null ? [best] : [], color: '#1a8f5a', noextent: true, nohover: true },
    ]);
  } else { P.spike.setOpt({ title: d.source && d.source.startsWith('seed') ? 'seed order (no pin)' : '' }); P.spike.set([]); }
}

function interp(x, xs, ys) {
  // xs ascending integers 0..n-1
  const i = Math.max(0, Math.min(xs.length - 2, Math.floor(x)));
  const a = ys[i], b = ys[i + 1];
  if (a === null || b === null) return null;
  return a + (b - a) * (x - i);
}


/* ----------------------------------------------------------- the guide -- */
function flashCard(id) {
  const el = $(id);
  if (!el) return;
  el.scrollIntoView({ behavior: 'smooth', block: 'center' });
  el.classList.remove('flash'); void el.offsetWidth; el.classList.add('flash');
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
  if (anchor) { const t = box.querySelector(anchor); if (t) t.scrollIntoView({ block: 'start' }); }
}
function closeHelp() { $('help').hidden = true; }

function checks() {
  /* a first verdict on the fiber shown; each check opens its panel */
  const r = UI.result, out = [];
  if (!r || !r.orders) return out;
  const sm = r.summary || {};
  const c = r.cavity_search;
  if (c && c.total && c.total.length) {
    const peak = Math.max(...c.total.filter(Number.isFinite));
    const ratio = c.second > 0 ? peak / c.second : 99;
    out.push({ lv: ratio >= 2 ? 'ok' : ratio >= 1.3 ? 'warn' : 'bad', card: 'c_cavity',
      text: ratio >= 2 ? `cavity peak clear (${ratio.toFixed(1)}x the next)` : `cavity peak not clear (${ratio.toFixed(1)}x the next): look`,
      help: '#h-step5' });
  } else if (sm.ref) {
    out.push({ lv: 'ok', card: 'c_cavity', text: `cavity from fiber ${sm.ref}` });
  }
  const n = sm.n_orders || 0, tot = sm.n_total || r.orders.length, frac = n / Math.max(1, tot);
  const filled = r.orders.filter((o) => o.status === 'filled').length;
  out.push({ lv: frac >= 0.9 ? 'ok' : frac >= 0.7 ? 'warn' : 'bad', card: 'c_orders',
    text: `${n}/${tot} orders confirmed${filled ? `, ${filled} filled` : ''}` });
  const rms = sm.rms;
  if (Number.isFinite(rms)) out.push({ lv: rms <= 150 ? 'ok' : rms <= 400 ? 'warn' : 'bad', card: 'c_res', text: `scatter ${rms.toFixed(0)} m/s` });
  // integer steps: a jump of about one off the smooth curve
  const os = r.orders.filter((o) => o.m_centre !== null);
  const steps = [];
  for (let i = 1; i < os.length; i++) if (os[i].o === os[i - 1].o + 1) steps.push({ o: os[i].o, d: os[i - 1].m_centre - os[i].m_centre });
  if (steps.length > 4) {
    const bad = steps.filter((st, i) => {
      const nb = steps.slice(Math.max(0, i - 3), i + 4).filter((_, k) => k !== Math.min(3, i)).map((q) => q.d).sort((a, b) => a - b);
      const med = nb[Math.floor(nb.length / 2)];
      return Math.abs(st.d - med) > 0.5;
    }).map((st) => st.o);
    out.push(bad.length ? { lv: 'bad', card: 'c_int', order: bad[0], text: `integer step off near order ${bad.slice(0, 4).join(', ')}` }
      : { lv: 'ok', card: 'c_int', text: 'integer steps smooth' });
  }
  // continuity: each order against what its neighbours predict (grating equation)
  if (Number.isFinite(sm.grating_offset)) {
    const far = r.orders.filter((o) => Number.isFinite(o.nb) && Math.abs(o.nb) > 300).map((o) => o.o);
    out.push(far.length ? { lv: 'warn', card: 'c_orders', order: far[0], text: `order${far.length > 1 ? 's' : ''} ${far.slice(0, 4).join(', ')} off their neighbours (nb > 300 m/s)` }
      : { lv: 'ok', card: 'c_orders', text: `orders agree with their neighbours (${sm.grating_offset.toFixed(0)} m/s)` });
  }
  // orders worth a look: much larger scatter than the others, or disagreeing candidates
  const rmss = r.orders.filter((o) => o.status === 'solved' && Number.isFinite(o.rms)).map((o) => o.rms).sort((a, b) => a - b);
  const med = rmss.length ? rmss[Math.floor(rmss.length / 2)] : 0;
  const look = r.orders.filter((o) => o.status === 'solved' && ((Number.isFinite(o.rms) && o.rms > 3 * med && o.rms > 200) || (o.note || '').startsWith('candidates'))).map((o) => o.o);
  if (look.length) out.push({ lv: 'warn', card: 'c_orders', order: look[0], text: `look at order${look.length > 1 ? 's' : ''} ${look.slice(0, 5).join(', ')}${look.length > 5 ? '...' : ''}` });
  return out;
}

function updateGuide(busy, task, error) {
  const s = UI.state || {};
  const hasFiles = s.files && s.files.length;
  const solved = s.fibers && s.fibers.length;
  const saved = s.last_save && s.last_save.length;
  let step, text;
  if (error) { step = solved ? 4 : 3; text = `The run stopped: ${esc(error)}. See <a href="#" data-help="#h-step5">what to do</a>.`; }
  else if (busy) { step = 3; text = `<b>Step 3.</b> ${esc(task || 'working')}... Follow the log at the bottom; this takes seconds to a minute.`; }
  else if (!s.folder) { step = 1; text = '<b>Step 1.</b> Press <b>Browse&hellip;</b> to choose the folder that holds your HC and FP files (e2ds or e2dsff), or type it and press <b>Scan</b>. New here? Press <b>Help</b>.'; }
  else if (!hasFiles) { step = 1; text = '<b>Step 1.</b> No HC or FP file in this folder: check the path, then <b>Scan</b> again.'; }
  else if (!solved) {
    step = 3;
    text = `<b>Step 2.</b> Check &lambda; first and &lambda; last (centres of the first and last orders${s.instrument ? ' of ' + esc(s.instrument) : ''}); leave R and cavity empty if unknown. <b>Step 3.</b> Press <b>Solve</b>.`;
  } else if (!saved) { step = 4; text = `<b>Step 4.</b> Check fiber ${esc(UI.fiber)} (click a check to see its panel; tabs for the other fibers). <b>Step 5.</b> Then <b>Save products</b>.`; }
  else { step = 6; text = `Saved ${s.last_save.length} files. Done, or change something and solve again.`; }
  for (const el of document.querySelectorAll('.gstep')) {
    const k = parseInt(el.dataset.step, 10);
    el.classList.toggle('done', k < step || (k === 2 && step >= 3 && !busy && hasFiles));
    el.classList.toggle('now', k === step || (k === 2 && step === 3 && !solved && !busy));
  }
  $('guide_text').innerHTML = text;
  for (const a of $('guide_text').querySelectorAll('a[data-help]')) a.onclick = (e) => { e.preventDefault(); openHelp(a.dataset.help); };
  const cs = solved && !busy ? checks() : [];
  $('guide_checks').innerHTML = cs.map((c, i) => `<span class="chkpill ${c.lv}" data-i="${i}" title="show the panel">${c.lv === 'ok' ? '&#10003;' : c.lv === 'warn' ? '!' : '&#10007;'} ${esc(c.text)}</span>`).join('');
  for (const el of $('guide_checks').querySelectorAll('.chkpill')) {
    const c = cs[parseInt(el.dataset.i, 10)];
    el.onclick = () => { if (c.order !== undefined) selectOrder(c.order); flashCard(c.card); };
  }
}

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
  $('folder').value = path;
  $('scan').click();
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
async function act(kind, extra = {}) {
  if (!UI.fiber) return;
  try { await api.post('/api/action', Object.assign({ fiber: UI.fiber, kind, o: UI.order }, extra)); }
  catch (e) { alert(e.message); }
}

function bind() {
  $('scan').onclick = async () => {
    try { UI.state = await api.post('/api/scan', { folder: $('folder').value }); $('fibers').dataset.folder = ''; $('profile').dataset.folder = ''; renderSetup(); renderTabs(); }
    catch (e) { alert(e.message); }
  };
  $('folder').onkeydown = (e) => { if (e.key === 'Enter') $('scan').click(); };
  $('browse').onclick = browse;
  $('fb_close').onclick = closeFolders;
  $('fb').onclick = (e) => { if (e.target === $('fb')) closeFolders(); };
  $('fb_up').onclick = () => { if (UI.fb && UI.fb.parent) openFolders(UI.fb.parent); };
  $('fb_home').onclick = () => openFolders((UI.fb && UI.fb.home) || '~');
  $('fb_path').onkeydown = (e) => { if (e.key === 'Enter') openFolders($('fb_path').value); };
  $('fb_use').onclick = () => { if (UI.fb) useFolder(UI.fb.path); };
  $('profile').onchange = () => fillProfile(UI.state.profiles[$('profile').value]);
  $('solve').onclick = async () => {
    const f = readFibers(), prof = readProfile();
    if (!prof.wave_first || !prof.wave_last) { alert('set the central wavelengths of the first and last orders'); return; }
    if (!f.fibers.length) { alert('no fiber selected'); return; }
    try { await api.post('/api/run', { fibers: f.fibers, ref: f.ref, pairs: f.pairs, profile: prof, independent: $('independent').checked }); UI.order = null; }
    catch (e) { alert(e.message); }
  };
  $('save').onclick = async () => {
    try {
      const r = await api.post('/api/save', { out: $('out').value });
      $('saved').innerHTML = 'wrote: ' + r.written.map((p) => `<a href="/api/file?path=${encodeURIComponent(p)}" target="_blank">${esc(p.split('/').pop())}</a>`).join('') +
        `<span class="muted">in ${esc(r.written[0].split('/').slice(0, -1).join('/'))}</span>`;
    } catch (e) { alert(e.message); }
  };
  $('cav_use').onclick = () => { if (UI.pickedD) act('cavity', { D: UI.pickedD * 1e6 }); };
  $('cav_auto').onclick = () => { UI.pickedD = null; $('cav_pick').textContent = ''; act('cavity_auto'); };
  $('prev').onclick = () => selectOrder(UI.order - 1);
  $('next').onclick = () => selectOrder(UI.order + 1);
  $('show_fp').onchange = loadOrder;
  $('by_pixel').onchange = drawOrder;
  $('mminus').onclick = () => { const d = UI.detail; if (d && d.M !== null) act('force', { M: d.M - 1 }); };
  $('mplus').onclick = () => { const d = UI.detail; if (d && d.M !== null) act('force', { M: d.M + 1 }); };
  $('mfree').onclick = () => act('free');
  $('exclude').onclick = () => act(UI.detail && UI.detail.status === 'excluded' ? 'include' : 'exclude');
  $('help_open').onclick = () => openHelp();
  $('help_close').onclick = closeHelp;
  $('help').onclick = (e) => { if (e.target === $('help')) closeHelp(); };
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && !$('fb').hidden) { closeFolders(); return; }
    if (e.key === 'Escape' && !$('help').hidden) { closeHelp(); return; }
    if (['INPUT', 'SELECT', 'TEXTAREA'].includes(document.activeElement.tagName)) return;
    if (e.key === '?') { openHelp(); e.preventDefault(); return; }
    if (!$('help').hidden) return;
    if (e.key === 'ArrowLeft') { selectOrder(UI.order - 1); e.preventDefault(); }
    if (e.key === 'ArrowRight') { selectOrder(UI.order + 1); e.preventDefault(); }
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
    }
    UI.logNext = r.next;
    const pill = $('status');
    pill.className = 'pill ' + (r.busy ? 'busy' : r.error ? 'err' : (UI.state && UI.state.fibers.length ? 'ok' : 'idle'));
    pill.textContent = r.busy ? (r.task || 'working') : r.error ? 'error' : (UI.state && UI.state.fibers.length ? 'solved' : 'idle');
    $('task').textContent = r.busy ? r.task : (r.error ? r.error : '');
    for (const id of ['solve', 'save', 'cav_use', 'cav_auto', 'mminus', 'mplus', 'mfree', 'exclude']) {
      const el = $(id);
      if (r.busy) { el.dataset.wasDisabled = el.dataset.wasDisabled ?? String(el.disabled); el.disabled = true; }
      else if (el.dataset.wasDisabled !== undefined) { el.disabled = el.dataset.wasDisabled === 'true'; delete el.dataset.wasDisabled; }
    }
    if (r.version !== UI.version) {
      UI.version = r.version;
      UI.state = await api.get('/api/state');
      renderSetup(); renderTabs();
      if (!r.busy || UI.state.fibers.includes(UI.fiber)) await loadResult();
      if (!r.busy && UI.order !== null) drawOrders();
    }
    const gkey = `${r.busy}|${r.task}|${r.error}|${UI.version}|${UI.fiber}`;
    if (gkey !== UI.guideKey) { UI.guideKey = gkey; updateGuide(r.busy, r.task, r.error); }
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
  if (UI.state.fibers.length) await loadResult();
  logEdges();
  updateGuide(false, '', '');
  if (!localStorage.getItem('coarsewave_seen_help')) { localStorage.setItem('coarsewave_seen_help', '1'); openHelp(); }
  poll();
}
init();

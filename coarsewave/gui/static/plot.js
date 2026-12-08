/* A small canvas plot: lines, points, vertical ticks, bars.
 *
 *   const p = new Plot(div, {xlabel, ylabel, logx, logy, height, onclick});
 *   p.set([{type: 'line', x, y, color}, {type: 'scatter', x, y, colors, size},
 *          {type: 'vlines', x, color, y0: 0.0, y1: 0.15, ids}, ...], {keepView});
 *
 * Drag: zoom to a box (shift: x only). Wheel: zoom x around the cursor
 * (alt: y). Double click: back to everything. Hover: the nearest point is
 * read out in the corner. Click: onclick({x, y, series, index}).
 * Drawn at the container's pixel width, so text never scales with it.
 */
(function () {
  const FONT = '10px ui-monospace, "SF Mono", Menlo, Consolas, monospace';
  const AXIS = 'rgba(40, 50, 70, 0.55)';
  const GRID = 'rgba(40, 50, 70, 0.08)';
  const TEXT = '#4a5366';

  function niceStep(span, n) {
    const raw = span / Math.max(1, n);
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / mag;
    const s = f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10;
    return s * mag;
  }
  function fmt(v, step) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 1e5 || a < 1e-3) return v.toExponential(1);
    const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    return v.toFixed(Math.min(dec, 6));
  }
  function finite(v) { return v !== null && v !== undefined && Number.isFinite(v); }

  class Plot {
    constructor(el, opt = {}) {
      this.el = el;
      this.opt = Object.assign({ height: 220, margin: { l: 52, r: 8, t: 6, b: 26 } }, opt);
      this.series = [];
      this.view = null;      // {x0, x1, y0, y1}
      this.full = null;
      el.classList.add('plot');
      el.style.height = this.opt.height + 'px';
      this.canvas = document.createElement('canvas');
      this.over = document.createElement('canvas');
      this.read = document.createElement('div');
      this.read.className = 'plot-read';
      el.append(this.canvas, this.over, this.read);
      this.ctx = this.canvas.getContext('2d');
      this.octx = this.over.getContext('2d');
      this._events();
      this.ro = new ResizeObserver(() => this.draw());
      this.ro.observe(el);
    }

    set(series, opts = {}) {
      this.series = series || [];
      this.full = this._extent();
      if (!opts.keepView || !this.view) this.view = Object.assign({}, this.full);
      this.draw();
    }

    setOpt(o) { Object.assign(this.opt, o); this.full = this._extent(); this.view = Object.assign({}, this.full); this.draw(); }

    _extent() {
      let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
      const o = this.opt;
      for (const s of this.series) {
        if (s.noextent) continue;
        const n = s.x ? s.x.length : 0;
        for (let i = 0; i < n; i++) {
          const x = s.x[i];
          if (!finite(x) || (o.logx && x <= 0)) continue;
          x0 = Math.min(x0, x); x1 = Math.max(x1, x);
          if (s.type === 'vlines') continue;
          const y = s.y ? s.y[i] : null;
          if (!finite(y) || (o.logy && y <= 0)) continue;
          y0 = Math.min(y0, y); y1 = Math.max(y1, y);
          if (s.type === 'bars') { y0 = Math.min(y0, 0); }
        }
      }
      if (!finite(x0)) { x0 = o.logx ? 1 : 0; x1 = o.logx ? 10 : 1; }
      if (!finite(y0)) { y0 = o.logy ? 1 : 0; y1 = o.logy ? 10 : 1; }
      if (o.ylim) { y0 = o.ylim[0]; y1 = o.ylim[1]; }
      if (x0 === x1) { x0 -= 0.5; x1 += 0.5; }
      if (y0 === y1) { y0 -= 0.5; y1 += 0.5; }
      if (!o.logy) { const p = 0.04 * (y1 - y0); y0 -= p; y1 += p; }
      else { y0 = Math.max(y0 / 1.3, y1 * 1e-6); y1 *= 1.3; }
      if (o.logx && x0 <= 0) x0 = x1 * 1e-3;
      return { x0, x1, y0, y1 };
    }

    // data <-> pixels
    _tx(x) { const v = this.view, o = this.opt; const f = o.logx ? (Math.log10(x) - Math.log10(v.x0)) / (Math.log10(v.x1) - Math.log10(v.x0)) : (x - v.x0) / (v.x1 - v.x0); return this.pl + f * this.pw; }
    _ty(y) { const v = this.view, o = this.opt; const f = o.logy ? (Math.log10(y) - Math.log10(v.y0)) / (Math.log10(v.y1) - Math.log10(v.y0)) : (y - v.y0) / (v.y1 - v.y0); return this.pt + (1 - f) * this.ph; }
    _ix(px) { const v = this.view, o = this.opt; const f = (px - this.pl) / this.pw; return o.logx ? Math.pow(10, Math.log10(v.x0) + f * (Math.log10(v.x1) - Math.log10(v.x0))) : v.x0 + f * (v.x1 - v.x0); }
    _iy(py) { const v = this.view, o = this.opt; const f = 1 - (py - this.pt) / this.ph; return o.logy ? Math.pow(10, Math.log10(v.y0) + f * (Math.log10(v.y1) - Math.log10(v.y0))) : v.y0 + f * (v.y1 - v.y0); }

    draw() {
      const el = this.el, dpr = window.devicePixelRatio || 1;
      const W = el.clientWidth, H = el.clientHeight;
      if (!W || !H) return;
      for (const c of [this.canvas, this.over]) {
        c.width = W * dpr; c.height = H * dpr; c.style.width = W + 'px'; c.style.height = H + 'px';
      }
      const m = this.opt.margin;
      this.pl = m.l; this.pt = m.t; this.pw = W - m.l - m.r; this.ph = H - m.t - m.b;
      const ctx = this.ctx;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);
      if (!this.view) return;
      this._axes(ctx, W, H);
      ctx.save();
      ctx.beginPath(); ctx.rect(this.pl, this.pt, this.pw, this.ph); ctx.clip();
      for (const s of this.series) this._series(ctx, s);
      ctx.restore();
      if (this.opt.title) {
        ctx.fillStyle = TEXT; ctx.font = FONT; ctx.textAlign = 'right';
        ctx.fillText(this.opt.title, this.pl + this.pw - 4, this.pt + 11);
      }
    }

    _ticks(a0, a1, log, n) {
      const out = [];
      if (!finite(a0) || !finite(a1) || a1 <= a0) return out;
      if (log && (a0 <= 0 || Math.log10(a1) - Math.log10(a0) > 40)) log = false;
      if (log) {
        const l0 = Math.floor(Math.log10(a0)), l1 = Math.ceil(Math.log10(a1));
        const span = l1 - l0;
        for (let e = l0; e <= l1; e++) {
          for (const k of span > 4 ? [1] : span > 2 ? [1, 2, 5] : [1, 1.5, 2, 3, 5, 7]) {
            const v = k * Math.pow(10, e);
            if (v >= a0 && v <= a1) out.push([v, v.toPrecision(2).replace(/\.0$/, '')]);
          }
        }
        if (out.length < 2) { out.length = 0; const st = niceStep(a1 - a0, n); for (let v = Math.ceil(a0 / st) * st, k = 0; v <= a1 && k < 200; v += st, k++) out.push([v, fmt(v, st)]); }
        return out;
      }
      const st = niceStep(a1 - a0, n);
      if (!(st > 0)) return out;
      for (let v = Math.ceil(a0 / st) * st, k = 0; v <= a1 + st * 1e-9 && k < 200; v += st, k++) out.push([v, fmt(Math.abs(v) < st * 1e-9 ? 0 : v, st)]);
      return out;
    }

    _axes(ctx, W, H) {
      const v = this.view, o = this.opt;
      ctx.font = FONT; ctx.fillStyle = TEXT; ctx.strokeStyle = GRID; ctx.lineWidth = 1;
      const xt = this._ticks(v.x0, v.x1, o.logx, Math.max(2, Math.floor(this.pw / 70)));
      const yt = this._ticks(v.y0, v.y1, o.logy, Math.max(2, Math.floor(this.ph / 35)));
      ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      for (const [x, lab] of xt) {
        const px = Math.round(this._tx(x)) + 0.5;
        ctx.beginPath(); ctx.moveTo(px, this.pt); ctx.lineTo(px, this.pt + this.ph); ctx.stroke();
        ctx.fillText(lab, px, this.pt + this.ph + 3);
      }
      ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      for (const [y, lab] of yt) {
        const py = Math.round(this._ty(y)) + 0.5;
        ctx.beginPath(); ctx.moveTo(this.pl, py); ctx.lineTo(this.pl + this.pw, py); ctx.stroke();
        ctx.fillText(lab, this.pl - 3, py);
      }
      ctx.strokeStyle = AXIS;
      ctx.strokeRect(this.pl + 0.5, this.pt + 0.5, this.pw, this.ph);
      ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
      if (o.xlabel) ctx.fillText(o.xlabel, this.pl + this.pw / 2, H - 1);
      if (o.ylabel) {
        ctx.save(); ctx.translate(10, this.pt + this.ph / 2); ctx.rotate(-Math.PI / 2);
        ctx.textBaseline = 'middle'; ctx.fillText(o.ylabel, 0, 0); ctx.restore();
      }
    }

    _series(ctx, s) {
      const o = this.opt, x = s.x || [], y = s.y || [];
      ctx.globalAlpha = s.alpha === undefined ? 1 : s.alpha;
      if (s.type === 'line') {
        ctx.strokeStyle = s.color || '#1f6fd1'; ctx.lineWidth = s.width || 1;
        if (s.dash) ctx.setLineDash(s.dash);
        ctx.beginPath();
        let pen = false;
        const step = Math.max(1, Math.floor(x.length / (this.pw * 3)));
        for (let i = 0; i < x.length; i += (s.nostep ? 1 : step)) {
          const xv = x[i], yv = y[i];
          if (!finite(xv) || !finite(yv) || (o.logy && yv <= 0) || (o.logx && xv <= 0)) { pen = false; continue; }
          const px = this._tx(xv), py = this._ty(yv);
          if (pen) ctx.lineTo(px, py); else { ctx.moveTo(px, py); pen = true; }
        }
        ctx.stroke(); ctx.setLineDash([]);
      } else if (s.type === 'scatter') {
        const r = s.size || 2;
        for (let i = 0; i < x.length; i++) {
          const xv = x[i], yv = y[i];
          if (!finite(xv) || !finite(yv) || (o.logy && yv <= 0) || (o.logx && xv <= 0)) continue;
          ctx.fillStyle = s.colors ? s.colors[i] : (s.color || '#1f6fd1');
          const px = this._tx(xv), py = this._ty(yv);
          if (s.square) ctx.fillRect(px - r, py - r, 2 * r, 2 * r);
          else { ctx.beginPath(); ctx.arc(px, py, r, 0, 2 * Math.PI); ctx.fill(); }
        }
        if (s.ring) {
          ctx.strokeStyle = s.ringColor || '#111'; ctx.lineWidth = 1;
          for (let i = 0; i < x.length; i++) {
            if (!finite(x[i]) || !finite(y[i])) continue;
            ctx.beginPath(); ctx.arc(this._tx(x[i]), this._ty(y[i]), r + 2, 0, 2 * Math.PI); ctx.stroke();
          }
        }
      } else if (s.type === 'vlines') {
        ctx.lineWidth = s.width || 1;
        const ya = this.pt + this.ph * (1 - (s.y1 === undefined ? 1 : s.y1));
        const yb = this.pt + this.ph * (1 - (s.y0 === undefined ? 0 : s.y0));
        for (let i = 0; i < x.length; i++) {
          if (!finite(x[i])) continue;
          ctx.strokeStyle = s.colors ? s.colors[i] : (s.color || '#888');
          const px = Math.round(this._tx(x[i])) + 0.5;
          ctx.beginPath(); ctx.moveTo(px, ya); ctx.lineTo(px, yb); ctx.stroke();
        }
      } else if (s.type === 'hline') {
        ctx.strokeStyle = s.color || AXIS; ctx.lineWidth = s.width || 1;
        if (s.dash) ctx.setLineDash(s.dash);
        const py = Math.round(this._ty(s.value)) + 0.5;
        ctx.beginPath(); ctx.moveTo(this.pl, py); ctx.lineTo(this.pl + this.pw, py); ctx.stroke();
        ctx.setLineDash([]);
      } else if (s.type === 'bars') {
        const n = x.length; if (!n) return;
        const w = Math.max(1, 0.8 * this.pw / Math.max(1, (this.view.x1 - this.view.x0)) * (s.barw || 1));
        const y0 = this._ty(o.logy ? this.view.y0 : 0);
        for (let i = 0; i < n; i++) {
          if (!finite(x[i]) || !finite(y[i])) continue;
          ctx.fillStyle = s.colors ? s.colors[i] : (s.color || '#1f6fd1');
          const px = this._tx(x[i]), py = this._ty(y[i]);
          ctx.fillRect(px - w / 2, Math.min(py, y0), w, Math.abs(y0 - py));
        }
      }
      ctx.globalAlpha = 1;
    }

    _nearest(px, py) {
      let best = null, bd = 14 * 14;
      for (let si = 0; si < this.series.length; si++) {
        const s = this.series[si];
        if (s.nohover || !s.x) continue;
        for (let i = 0; i < s.x.length; i++) {
          const xv = s.x[i];
          if (!finite(xv)) continue;
          const qx = this._tx(xv);
          let d;
          if (s.type === 'vlines') d = (qx - px) * (qx - px) + 30;
          else {
            const yv = s.y ? s.y[i] : null;
            if (!finite(yv)) continue;
            const qy = this._ty(yv);
            d = (qx - px) * (qx - px) + (qy - py) * (qy - py);
          }
          if (d < bd) { bd = d; best = { series: s, si, index: i, x: xv, y: s.y ? s.y[i] : null }; }
        }
      }
      return best;
    }

    _events() {
      const el = this.over;
      let drag = null;
      const pos = (e) => { const r = el.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
      el.addEventListener('mousedown', (e) => { const [x, y] = pos(e); drag = { x, y, shift: e.shiftKey, moved: false }; });
      el.addEventListener('mousemove', (e) => {
        const [x, y] = pos(e);
        const dpr = window.devicePixelRatio || 1, c = this.octx;
        c.setTransform(dpr, 0, 0, dpr, 0, 0);
        c.clearRect(0, 0, el.width, el.height);
        if (drag) {
          if (Math.abs(x - drag.x) > 3 || Math.abs(y - drag.y) > 3) drag.moved = true;
          c.fillStyle = 'rgba(31, 111, 209, 0.10)'; c.strokeStyle = 'rgba(31, 111, 209, 0.6)';
          const y0 = drag.shift ? this.pt : Math.min(y, drag.y), h = drag.shift ? this.ph : Math.abs(y - drag.y);
          c.fillRect(Math.min(x, drag.x), y0, Math.abs(x - drag.x), h);
          c.strokeRect(Math.min(x, drag.x) + 0.5, y0 + 0.5, Math.abs(x - drag.x), h);
          return;
        }
        if (x < this.pl || x > this.pl + this.pw || y < this.pt || y > this.pt + this.ph) { this.read.textContent = ''; return; }
        const nb = this._nearest(x, y);
        c.strokeStyle = 'rgba(0,0,0,0.15)';
        c.beginPath(); c.moveTo(x + 0.5, this.pt); c.lineTo(x + 0.5, this.pt + this.ph); c.stroke();
        let txt = `x ${this._fmtv(this._ix(x))}  y ${this._fmtv(this._iy(y))}`;
        if (nb) {
          const label = nb.series.label ? nb.series.label(nb.index) : `${this._fmtv(nb.x)}, ${this._fmtv(nb.y)}`;
          txt = label;
          c.strokeStyle = '#111';
          const qx = this._tx(nb.x), qy = nb.series.type === 'vlines' ? y : this._ty(nb.y);
          c.beginPath(); c.arc(qx, qy, 4, 0, 2 * Math.PI); c.stroke();
        }
        this.read.textContent = txt;
      });
      el.addEventListener('mouseleave', () => { this.read.textContent = ''; const c = this.octx; c.clearRect(0, 0, el.width, el.height); });
      window.addEventListener('mouseup', (e) => {
        if (!drag) return;
        const [x, y] = pos(e);
        const d = drag; drag = null;
        const c = this.octx; c.clearRect(0, 0, el.width, el.height);
        if (d.moved) {
          const xa = this._ix(Math.min(x, d.x)), xb = this._ix(Math.max(x, d.x));
          const v = Object.assign({}, this.view, { x0: xa, x1: xb });
          if (!d.shift) { v.y0 = this._iy(Math.max(y, d.y)); v.y1 = this._iy(Math.min(y, d.y)); }
          if (Math.abs(x - d.x) > 3 && v.x1 > v.x0 && v.y1 > v.y0) { this.view = v; this.draw(); }
          return;
        }
        if (this.opt.onclick && e.target === el) {
          const nb = this._nearest(x, y);
          this.opt.onclick({ x: this._ix(x), y: this._iy(y), hit: nb });
        }
      });
      el.addEventListener('dblclick', () => { this.view = Object.assign({}, this.full); this.draw(); });
      el.addEventListener('wheel', (e) => {
        e.preventDefault();
        const [x, y] = pos(e);
        const k = e.deltaY > 0 ? 1.25 : 0.8, v = this.view, o = this.opt;
        if (e.altKey) {
          const yc = this._iy(y);
          if (o.logy) { const l = Math.log10(yc); v.y0 = Math.pow(10, l - (l - Math.log10(v.y0)) * k); v.y1 = Math.pow(10, l + (Math.log10(v.y1) - l) * k); }
          else { v.y0 = yc - (yc - v.y0) * k; v.y1 = yc + (v.y1 - yc) * k; }
        } else {
          const xc = this._ix(x);
          if (o.logx) { const l = Math.log10(xc); v.x0 = Math.pow(10, l - (l - Math.log10(v.x0)) * k); v.x1 = Math.pow(10, l + (Math.log10(v.x1) - l) * k); }
          else { v.x0 = xc - (xc - v.x0) * k; v.x1 = xc + (v.x1 - xc) * k; }
        }
        this.draw();
      }, { passive: false });
    }

    _fmtv(v) {
      if (!finite(v)) return '-';
      const a = Math.abs(v);
      if (a >= 1e5 || (a < 1e-3 && a > 0)) return v.toExponential(3);
      if (a >= 100) return v.toFixed(2);
      return v.toPrecision(5);
    }

    zoomX(x0, x1) { this.view = Object.assign({}, this.view, { x0, x1 }); this.draw(); }
  }

  /* order index -> colour (viridis-like ramp) */
  function ramp(t) {
    const stops = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
    // viridis without its pale yellow end, which vanishes on white
    t = Math.min(1, Math.max(0, t)) * 0.85 * (stops.length - 1);
    const i = Math.min(stops.length - 2, Math.floor(t)), f = t - i;
    const c = stops[i].map((a, k) => Math.round(a + f * (stops[i + 1][k] - a)));
    return `rgb(${c[0]},${c[1]},${c[2]})`;
  }

  window.Plot = Plot;
  window.ramp = ramp;
})();

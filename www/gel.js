/* gel.js: on-screen painter and mouse handling for the three gel tools.
   --------------------------------------------------------------------------
   Draws the scene that .gel_scene() (R/gel_figure.R) laid out, in mm, as SVG.
   It decides no positions of its own, so the screen matches the export.
   What the user does is sent back as one input, <canvas id>_evt; positions on
   an image go as fractions (0-1) across and down the part shown.
   The measuring tools (MW, Densitometry) send `marks` instead of a figure:
   lanes, bands and boxes drawn over one image, in fractions of it.          */
(function () {
  if (!window.Shiny || !Shiny.OutputBinding) return;
  var NS = 'http://www.w3.org/2000/svg', U = 10;                 // 10 SVG units per mm (small font sizes render badly)
  function set(e, a) { for (var k in a) if (a[k] !== null && a[k] !== undefined) e.setAttribute(k, a[k]); return e; }
  function mk(n, a, par) { var e = set(document.createElementNS(NS, n), a || {}); if (par) par.appendChild(e); return e; }
  function clear(g) { while (g.firstChild) g.removeChild(g.firstChild); }
  function arr(x) { return x === null || x === undefined ? [] : (Array.isArray(x) ? x : [x]); }
  function clamp(v, a, b) { return Math.max(a, Math.min(b, v)); }

  function build(el) {
    el.innerHTML = '';
    var s = el._svg = mk('svg', { preserveAspectRatio: 'xMidYMid meet', 'class': 'gel-svg' }, el);
    el._page = mk('rect', { 'class': 'gel-page', fill: '#FFFFFF' }, s);
    el._img = mk('g', {}, s); el._fig = mk('g', {}, s); el._ui = mk('g', { 'class': 'gel-ui' }, s);
    el._ims = {};
    s.addEventListener('pointerdown', function (e) { down(el, e); });
    s.addEventListener('pointermove', function (e) { move(el, e); });
    s.addEventListener('pointerup', function (e) { up(el, e); });
    s.addEventListener('pointercancel', function () { el._drag = null; drawUI(el); });
    s.addEventListener('pointerleave', function () { if (!el._drag) { el._hover = null; drawUI(el); } });
    if (window.ResizeObserver) new ResizeObserver(function () { drawUI(el); }).observe(el);
  }
  function send(el, o) { o.n = Math.random(); Shiny.setInputValue(el.id + '_evt', o, { priority: 'event' }); }

  function render(el, d) {
    if (!d || !d.W) { el.innerHTML = '<div class="ws-empty"><div><b>No image open</b>' + ((d && d.msg) || '') + '</div></div>'; el._svg = null; el._d = null; return; }
    if (!el._svg) build(el);
    el._d = d; d.panels = arr(d.panels); d.handles = arr(d.handles); if (d.marks !== undefined) d.marks = arr(d.marks); el._drag = null;
    el.setAttribute('data-tool', d.tool || 'select');
    set(el._svg, { viewBox: '0 0 ' + d.W * U + ' ' + d.H * U });
    set(el._page, { x: 0, y: 0, width: d.W * U, height: d.H * U });
    // Images are kept between redraws, so moving a label never reloads them.
    var seen = {};
    d.panels.forEach(function (p) {
      var im = el._ims[p.id]; seen[p.id] = 1;
      if (!im) im = el._ims[p.id] = mk('image', { preserveAspectRatio: 'none' }, el._img);
      set(im, { x: p.x * U, y: p.y * U, width: p.w * U, height: p.h * U });
      if (p.href && im._href !== p.href) {
        im._href = p.href;                                       // swap only once loaded, so it doesn't flash
        var pre = new Image(), go = function () { if (im._href === p.href) im.setAttribute('href', p.href); };
        pre.onload = go; pre.onerror = go; pre.src = p.href;
      }
    });
    Object.keys(el._ims).forEach(function (k) { if (!seen[k]) { el._ims[k].remove(); delete el._ims[k]; } });
    var g = el._fig; clear(g);
    arr(d.rects).forEach(function (r) {
      mk('rect', { x: r.x * U, y: r.y * U, width: r.w * U, height: r.h * U, fill: r.fill, 'fill-opacity': r.alpha, stroke: r.stroke, 'stroke-width': r.sw * U }, g);
    });
    arr(d.lines).forEach(function (l) { mk('line', { x1: l.x1 * U, y1: l.y1 * U, x2: l.x2 * U, y2: l.y2 * U, stroke: '#000', 'stroke-width': 0.2 * U }, g); });
    arr(d.texts).forEach(function (t) {
      var x = t.x * U, y = t.y * U;
      mk('text', { x: x, y: y, 'font-size': d.pt * 0.3528 * U, 'text-anchor': t.hj, 'font-weight': d.bold ? 700 : 400,
        transform: t.angle ? 'rotate(' + (-t.angle) + ' ' + x + ' ' + y + ')' : null }, g).textContent = t.s;
    });
    drawUI(el);
  }

  /* ---- handles, guides, crop box (screen only) ---- */
  function px(el) { var m = el._svg.getScreenCTM(); return m && m.a ? 1 / (m.a * U) : 0.2; }       // mm per screen pixel
  function guide(g, d, p, kind, at, s, k) {
    if (kind === 'ladder') mk('line', { x1: p.x * U, x2: (p.x + p.w) * U, y1: at * U, y2: at * U, 'class': 'gd', 'stroke-width': k * U }, g);
    else mk('line', { x1: at * U, x2: at * U, y1: d.panels[0].y * U, y2: (p.y + p.h) * U, 'class': 'gd', 'stroke-width': k * U }, g);
    if (!s) return;
    var fs = 12 * k * U, x = kind === 'ladder' ? p.x * U + 8 * k * U : at * U + 8 * k * U, y = kind === 'ladder' ? at * U - 7 * k * U : p.y * U + 26 * k * U;
    var t = mk('text', { x: x, y: y, 'font-size': fs, 'class': 'gt' }, g); t.textContent = s;
    var b = t.getBBox(), r = mk('rect', { x: b.x - 4 * k * U, y: b.y - 2 * k * U, width: b.width + 8 * k * U, height: b.height + 4 * k * U, rx: 3 * k * U, 'class': 'gb' });
    g.insertBefore(r, t);
  }
  function drawUI(el) {
    var d = el._d, g = el._ui; if (!d || !g) return; clear(g);
    var k = px(el), dr = el._drag;
    if (d.tool === 'crop' && d.crop) return drawCrop(el, g, d, k);
    if (dr && dr.kind === 'level' && dr.b) {
      mk('line', { x1: dr.a.x * U, y1: dr.a.y * U, x2: dr.b.x * U, y2: dr.b.y * U, 'class': 'lv', 'stroke-width': 2 * k * U }, g); return;
    }
    if (d.marks) return drawMarks(el, g, d, k);
    d.panels.forEach(function (p) {
      if (p.id === d.sel && d.panels.length > 1) mk('rect', { x: p.x * U, y: p.y * U, width: p.w * U, height: p.h * U, fill: 'none', 'class': 'ps', 'stroke-width': 1.5 * k * U }, g);
    });
    if (d.show !== false) d.handles.forEach(function (h, i) {
      var x = h.x, y = h.y; if (dr && dr.i === i) { if (h.kind === 'ladder') y = dr.at; else x = dr.at; }
      // Just inside the image, so ticks and labels stay visible.
      if (h.kind === 'ladder') x += (x > d.W / 2 ? -8 : 8) * k; else y += 8 * k;
      var c = mk('circle', { cx: x * U, cy: y * U, r: 5 * k * U, 'stroke-width': 1.5 * k * U, 'class': 'hd ' + h.kind, 'data-h': i }, g);
      mk('title', {}, c).textContent = h.s + ': drag to move, double-click to remove';
    });
    if (dr && dr.i !== undefined && dr.moved) { var h = d.handles[dr.i]; guide(g, d, panel(d, h.panel), h.kind, dr.at, h.s, k); }
    else if (!dr && el._hover && (d.tool === 'ladder' || d.tool === 'lanes')) {
      var q = el._hover, kind = d.tool === 'ladder' ? 'ladder' : 'lane';
      if (kind === 'lane' || d.next) guide(g, d, q.p, kind, kind === 'ladder' ? q.y : q.x, kind === 'ladder' ? d.next : 'Add lane', k);
    }
  }
  /* ---- lanes, bands and boxes (MW estimation, Densitometry) ---- */
  function label(g, x, y, s, k, cls, anchor) {
    var t = mk('text', { x: x, y: y, 'font-size': 11 * k * U, 'class': 'mt ' + cls, 'text-anchor': anchor || 'start' }, g); t.textContent = s;
    var b = t.getBBox(), r = mk('rect', { x: b.x - 2.5 * k * U, y: b.y - 0.5 * k * U, width: b.width + 5 * k * U, height: b.height + k * U, rx: 2 * k * U, 'class': 'mb' }); g.insertBefore(r, t);
  }
  function drawMarks(el, g, d, k) {
    var P = d.panels[0], dr = el._drag, X = function (u) { return (P.x + u * P.w) * U; }, Y = function (v) { return (P.y + v * P.h) * U; }, sw = 1.4 * k * U, tops = [];
    d.marks.forEach(function (m, i) {
      var q = dr && dr.m === i && dr.moved ? dr.q : null, t;
      if (m.k === 'lane') {
        var du = q ? q.u - dr.a.u : 0, x1 = X(m.x1 + du), x2 = X(m.x2 + du), y1 = Y(m.y1), y2 = Y(m.y2), w = m.w * P.w * U / 2;
        mk('path', { d: 'M' + (x1 - w) + ' ' + y1 + 'L' + (x1 + w) + ' ' + y1 + 'L' + (x2 + w) + ' ' + y2 + 'L' + (x2 - w) + ' ' + y2 + 'Z', 'class': 'ln ' + m.c, 'stroke-width': (m.sel ? 1.8 : 1) * k * U, 'data-m': i }, g);
        t = mk('path', { d: 'M' + (x1 - 5 * k * U) + ' ' + (y1 - 9 * k * U) + 'h' + 10 * k * U + 'l' + (-5 * k * U) + ' ' + 8 * k * U + 'Z', 'class': 'lh ' + m.c, 'stroke-width': k * U, 'data-m': i, 'data-g': 1 }, g);
        mk('title', {}, t).textContent = (m.s || 'Lane') + ': drag to move, double-click to remove';
        if (m.s) label(g, x1, y1 - 13 * k * U, m.s, k, 'lane', 'middle');
      } else if (m.k === 'band') {
        var v = q ? q.v : m.y, x = X(m.x), hw = m.w * P.w * U / 2;
        mk('line', { x1: x - hw, x2: x + hw, y1: Y(v), y2: Y(v), 'class': 'bd ' + m.c, 'stroke-width': (m.sel ? 2.6 : 1.8) * k * U }, g);
        t = mk('rect', { x: x - hw, y: Y(v) - 6 * k * U, width: 2 * hw, height: 12 * k * U, 'class': 'bh', 'data-m': i }, g); mk('title', {}, t).textContent = m.s + ': drag to move, double-click to remove';
        if (m.s && m.side === 't') {                                // above the band; higher if a neighbour's label is there
          var hw2 = (m.s.length * 3.2 + 4) * k * U, ly = Y(v) - 6 * k * U, n = 0;
          while (n++ < 4 && tops.some(function (o) { return Math.abs(o.x - x) < o.w + hw2 && Math.abs(o.y - ly) < 13 * k * U; })) ly -= 14 * k * U;
          tops.push({ x: x, y: ly, w: hw2 }); label(g, x, ly, m.s, k, m.c, 'middle');
        }
        else if (m.s) label(g, m.side === 'l' ? x - hw - 4 * k * U : x + hw + 4 * k * U, Y(v) + 3.8 * k * U, m.s, k, m.c, m.side === 'l' ? 'end' : 'start');
      } else if (m.k === 'box') {
        var bv = q ? q.v : m.y, bh = m.h * P.h * U, bw = m.w * P.w * U;
        t = mk('rect', { x: X(m.x) - bw / 2, y: Y(bv) - bh / 2, width: bw, height: bh, 'class': 'bx ' + m.c, 'stroke-width': (m.sel ? 2 : 1.3) * k * U, 'data-m': i }, g); mk('title', {}, t).textContent = m.s + ': drag up or down';
      } else if (m.k === 'line') {
        mk('line', { x1: X(0), x2: X(1), y1: Y(m.y), y2: Y(m.y), 'class': 'rf', 'stroke-width': sw }, g); label(g, X(0) + 6 * k * U, Y(m.y) - 5 * k * U, m.s, k, 'rf');
      }
    });
    if (dr && dr.kind === 'span' && dr.q) { var a = Math.min(dr.a.v, dr.q.v), b = Math.max(dr.a.v, dr.q.v); mk('rect', { x: X(0), y: Y(a), width: P.w * U, height: (b - a) * P.h * U, 'class': 'sp', 'stroke-width': k * U }, g); }
    var h = el._hover; if (!dr && h && !h.on && d.guide) {
      if (d.tool === 'lanes') mk('line', { x1: h.x * U, x2: h.x * U, y1: Y(0), y2: Y(1), 'class': 'gd', 'stroke-width': k * U }, g);
      else mk('line', { x1: h.x * U - 26 * k * U, x2: h.x * U + 26 * k * U, y1: h.y * U, y2: h.y * U, 'class': 'gd', 'stroke-width': k * U }, g);
      label(g, h.x * U + 10 * k * U, h.y * U - 9 * k * U, d.guide, k, 'gd');
    }
  }
  function frac(P, q) { return { u: (q.x - P.x) / P.w, v: (q.y - P.y) / P.h }; }
  function panel(d, id) { return d.panels.filter(function (p) { return p.id === id; })[0] || d.panels[0]; }
  function panelAt(d, q) { return d.panels.filter(function (p) { return q.x >= p.x && q.x <= p.x + p.w && q.y >= p.y && q.y <= p.y + p.h; })[0]; }
  function pos(el, e) { var m = el._svg.getScreenCTM().inverse(); return { x: (e.clientX * m.a + e.clientY * m.c + m.e) / U, y: (e.clientX * m.b + e.clientY * m.d + m.f) / U }; }

  function drawCrop(el, g, d, k) {
    var c = (el._drag && el._drag.c) || d.crop, W = d.W * U, H = d.H * U, x = c.x * W, y = c.y * H, w = c.w * W, h = c.h * H;
    mk('path', { d: 'M0 0H' + W + 'V' + H + 'H0Z M' + x + ' ' + y + 'v' + h + 'h' + w + 'v' + (-h) + 'Z', 'fill-rule': 'evenodd', 'class': 'cm' }, g);
    mk('rect', { x: x, y: y, width: w, height: h, 'class': 'cb', 'stroke-width': 1.5 * k * U, 'data-c': 'm' }, g);
    var s = 9 * k * U;
    [['nw', 0, 0], ['n', .5, 0], ['ne', 1, 0], ['e', 1, .5], ['se', 1, 1], ['s', .5, 1], ['sw', 0, 1], ['w', 0, .5]].forEach(function (q) {
      mk('rect', { x: x + q[1] * w - s / 2, y: y + q[2] * h - s / 2, width: s, height: s, 'class': 'ch ' + q[0], 'stroke-width': 1.5 * k * U, 'data-c': q[0] }, g);
    });
  }

  /* ---- mouse, pen and touch ---- */
  // Which mark a press takes hold of: the Ladder and Lanes tools leave the others alone, so a click on one still marks.
  function grab(d, t) {
    var i = t.getAttribute('data-m'), m = i === null ? null : d.marks[+i]; if (!m || d.grab === false) return -1;
    if (m.k === 'lane' ? !t.getAttribute('data-g') || d.tool === 'ladder' : d.tool === 'lanes' || (d.tool === 'ladder' && m.c !== 'ladder')) return -1;
    return +i;
  }
  function down(el, e) {
    var d = el._d; if (!d || e.button > 0) return;
    var q = pos(el, e), hd = e.target.getAttribute('data-h'), cr = e.target.getAttribute('data-c');
    if (d.tool === 'crop') {
      var full = d.crop.w > 0.995 && d.crop.h > 0.995;           // nothing cropped yet: any drag starts a new box
      el._drag = { kind: 'crop', how: cr && !(cr === 'm' && full) ? cr : 'new', a: q, c0: d.crop, c: d.crop };
    } else if (d.marks && d.tool !== 'level') {
      var mi = grab(d, e.target), f = frac(d.panels[0], q);
      if (mi >= 0) el._drag = { m: mi, a: f, q: f, p: q };
      else el._drag = { kind: d.tool === 'span' ? 'span' : 'click', a: f, p: q };
    } else if (hd !== null && d.tool !== 'level') el._drag = { i: +hd, a: q, at: d.handles[+hd].kind === 'ladder' ? d.handles[+hd].y : d.handles[+hd].x };
    else if (d.tool === 'level') { if (panelAt(d, q)) el._drag = { kind: 'level', a: q, p: panelAt(d, q) }; }
    else el._drag = { kind: 'click', a: q };
    if (el._drag) { try { el._svg.setPointerCapture(e.pointerId); } catch (x) {} e.preventDefault(); if (document.activeElement && document.activeElement.blur) document.activeElement.blur(); }
  }
  function move(el, e) {
    var d = el._d; if (!d) return; var q = pos(el, e), dr = el._drag;
    if (!dr && d.marks) { el._hover = panelAt(d, q) ? { x: q.x, y: q.y, on: grab(d, e.target) >= 0 } : null; if (d.guide) drawUI(el); return; }
    if (dr && d.marks && dr.kind !== 'level' && dr.kind !== 'crop') {
      var mk_ = dr.m !== undefined ? d.marks[dr.m] : null; dr.q = frac(d.panels[0], q); dr.q.v = clamp(dr.q.v, 0, 1); dr.q.u = clamp(dr.q.u, -0.05, 1.05);
      if (mk_ && mk_.k !== 'lane') dr.q.v = clamp(mk_.y + dr.q.v - dr.a.v, 0, 1);
      if (Math.hypot(q.x - dr.p.x, q.y - dr.p.y) > 3 * px(el)) dr.moved = true; drawUI(el); return;
    }
    if (!dr) { var p = panelAt(d, q); el._hover = p ? { p: p, x: q.x, y: q.y } : null; if (d.tool === 'ladder' || d.tool === 'lanes') drawUI(el); return; }
    if (dr.i !== undefined) {
      var h = d.handles[dr.i], pp = panel(d, h.panel);
      if (Math.hypot(q.x - dr.a.x, q.y - dr.a.y) > 2 * px(el)) dr.moved = true;
      if (dr.moved) dr.at = h.kind === 'ladder' ? clamp(q.y, pp.y, pp.y + pp.h) : clamp(q.x, pp.x, pp.x + pp.w);
    } else if (dr.kind === 'level') dr.b = q;
    else if (dr.kind === 'crop') {
      var x = clamp(q.x / d.W, 0, 1), y = clamp(q.y / d.H, 0, 1), ax = clamp(dr.a.x / d.W, 0, 1), ay = clamp(dr.a.y / d.H, 0, 1), c = dr.c0, min = 0.02;
      if (dr.how === 'new') dr.c = { x: Math.min(x, ax), y: Math.min(y, ay), w: Math.abs(x - ax), h: Math.abs(y - ay) };
      else if (dr.how === 'm') dr.c = { x: clamp(c.x + x - ax, 0, 1 - c.w), y: clamp(c.y + y - ay, 0, 1 - c.h), w: c.w, h: c.h };
      else {
        var l = c.x, t = c.y, r = c.x + c.w, b = c.y + c.h;
        if (dr.how.indexOf('w') >= 0) l = Math.min(x, r - min); if (dr.how.indexOf('e') >= 0) r = Math.max(x, l + min);
        if (dr.how.indexOf('n') >= 0) t = Math.min(y, b - min); if (dr.how.indexOf('s') >= 0) b = Math.max(y, t + min);
        dr.c = { x: l, y: t, w: r - l, h: b - t };
      }
    }
    drawUI(el);
  }
  function up(el, e) {
    var d = el._d, dr = el._drag; if (!d || !dr) return; var q = pos(el, e), p;
    if (d.marks && dr.kind !== 'level' && dr.kind !== 'crop') {
      if (dr.m !== undefined) {
        var m = d.marks[dr.m], key = m.k + m.id, now2 = performance.now();
        if (dr.moved) send(el, { type: 'move', k: m.k, id: m.id, lane: m.lane, u: dr.q.u - dr.a.u, v: dr.q.v });
        else if (el._last && el._last.id === key && now2 - el._last.t < 450) { el._last = null; send(el, { type: 'remove', k: m.k, id: m.id, lane: m.lane }); }
        else { el._last = { id: key, t: now2 }; send(el, { type: 'pick', k: m.k, id: m.id, lane: m.lane }); }
      } else if (dr.kind === 'span' && dr.moved && Math.abs(dr.q.v - dr.a.v) > 0.004) send(el, { type: 'span', u: dr.a.u, v0: Math.min(dr.a.v, dr.q.v), v1: Math.max(dr.a.v, dr.q.v) });
      else if (panelAt(d, dr.p)) send(el, { type: 'click', u: dr.a.u, v: dr.a.v });
      if (!dr.moved || dr.m === undefined) { el._drag = null; drawUI(el); } return;
    }
    if (dr.i !== undefined) {
      if (dr.moved) {
        var h = d.handles[dr.i]; p = panel(d, h.panel);
        send(el, { type: 'move', kind: h.kind, id: h.id, panel: h.panel, f: h.kind === 'ladder' ? (dr.at - p.y) / p.h : (dr.at - p.x) / p.w });
        return;                                                  // the handle stays put until the redraw arrives
      }
      // Double-click, timed here: redrawing replaces the handle, so the browser never reports one.
      var k = d.handles[dr.i], id = [k.kind, k.panel, k.id].join(), now = performance.now(), l = el._last;
      el._last = { id: id, t: now };
      if (l && l.id === id && now - l.t < 450) { el._last = null; send(el, { type: 'remove', kind: k.kind, id: k.id, panel: k.panel }); }
    } else if (dr.kind === 'level') {
      if (dr.b && Math.hypot(dr.b.x - dr.a.x, dr.b.y - dr.a.y) > 15 * px(el)) send(el, { type: 'level', panel: dr.p.id, dx: dr.b.x - dr.a.x, dy: dr.b.y - dr.a.y });
    } else if (dr.kind === 'crop') {
      if (dr.c !== dr.c0 && dr.c.w > 0.02 && dr.c.h > 0.02) { d.crop = dr.c; send(el, { type: 'crop', x: dr.c.x, y: dr.c.y, w: dr.c.w, h: dr.c.h }); }
    } else if (Math.hypot(q.x - dr.a.x, q.y - dr.a.y) < 8 * px(el) && (p = panelAt(d, q))) {
      send(el, { type: d.tool === 'ladder' || d.tool === 'lanes' ? d.tool : 'pick', panel: p.id, u: (q.x - p.x) / p.w, v: (q.y - p.y) / p.h });
    }
    el._drag = null; drawUI(el);
  }

  var binding = new Shiny.OutputBinding();
  $.extend(binding, {
    find: function (scope) { return $(scope).find('.gel-canvas'); },
    renderValue: render,
    renderError: function (el, err) { el._svg = null; el._d = null; el.innerHTML = '<div class="ws-empty"><div><b>Couldn’t draw the figure</b>' + $('<i>').text(err.message).html() + '</div></div>'; },
    clearError: function () {}
  });
  Shiny.outputBindings.register(binding, 'cg.gelCanvas');

  // Ctrl+Z undoes, unless a text box has the focus (it has its own undo).
  document.addEventListener('keydown', function (e) {
    if (!(e.ctrlKey || e.metaKey) || e.shiftKey || e.key.toLowerCase() !== 'z' || /^(INPUT|TEXTAREA|SELECT)$/.test(e.target.tagName) && !/^(range|radio|checkbox|button)$/.test(e.target.type)) return;
    var el = [].filter.call(document.querySelectorAll('.gel-canvas'), function (x) { return x.offsetParent !== null; })[0];
    if (el) { e.preventDefault(); Shiny.setInputValue(el.id + '_undo', Math.random(), { priority: 'event' }); }
  });

  // Lane table: pasting cells from Excel (or a list, one per line) fills along the row.
  document.addEventListener('paste', function (e) {
    var i = e.target; if (!i.matches || !i.matches('.lane-grid input[data-lane]')) return;
    var t = (e.clipboardData || window.clipboardData).getData('text').replace(/\r/g, '').replace(/\n+$/, '');
    if (!/[\n\t]/.test(t)) return;
    e.preventDefault();
    var m = t.indexOf('\t') >= 0 ? t.split('\n').map(function (r) { return r.split('\t'); }) : [t.split('\n')];
    Shiny.setInputValue(i.closest('.lane-grid').getAttribute('data-input'), { row: i.getAttribute('data-row'), lane: i.getAttribute('data-lane'), m: JSON.stringify(m), n: Math.random() }, { priority: 'event' });
  });
  // Enter moves to the next lane.
  document.addEventListener('keydown', function (e) {
    if (e.key !== 'Enter' || !e.target.matches || !e.target.matches('.lane-grid input[data-lane]')) return;
    var all = [].slice.call(e.target.closest('tr').querySelectorAll('input[data-lane]')), n = all[all.indexOf(e.target) + 1];
    if (n) { n.focus(); n.select(); } else e.target.blur();
  });
})();

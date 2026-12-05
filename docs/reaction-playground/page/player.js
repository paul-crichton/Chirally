(() => {
  const RCOV = { H: 0.31, C: 0.76, O: 0.66, S: 1.05, Cl: 1.02 };
  const RDRAW = { H: 0.17, C: 0.27, O: 0.26, S: 0.35, Cl: 0.33 };
  const VALENCE = { H: 1, C: 4, O: 2, S: 2, Cl: 1 };
  const LIVE_FS_PER_S = n => n <= 8 ? 800 : n <= 13 ? 450 : 330; // M4 estimates from the plan
  const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  const MINUS = '−';
  const fmtQ = q => (q < 0 ? MINUS : '+') + Math.abs(q).toFixed(2);

  const stage = document.getElementById('stage');
  const spark = document.getElementById('spark');
  const hud = document.getElementById('hud');
  const playBtn = document.getElementById('play');
  const scrub = document.getElementById('scrub');
  const speedSel = document.getElementById('speed');
  const list = document.getElementById('traj-list');
  const detail = document.getElementById('traj-detail');
  const optCloud = document.getElementById('opt-cloud');
  const optFrag = document.getElementById('opt-frag');
  const optQnum = document.getElementById('opt-qnum');
  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  let data = [], cur = null, frames = [], wbo = [], charges = [], t = 0, playing = !reduce, last = 0, holdUntil = 0;
  let yaw = 0.5, pitch = -0.35, scale = 40, zoom = 1, offX = 0, offY = 0, colors = {};

  function readColors() {
    colors = {
      C: css('--atom-c'), H: css('--atom-h'), O: css('--atom-o'), S: css('--atom-s'), Cl: css('--atom-cl'),
      stroke: css('--atom-stroke'), ink: css('--ink'), muted: css('--muted'), line: css('--line'),
      accent: css('--accent'), forced: css('--forced'), stage: css('--stage'), surface: css('--surface'),
      neg: css('--neg'), pos: css('--pos'), partial: css('--partial'), mono: css('--font-mono')
    };
  }
  function rgba(color, a) {
    const c = document.createElement('canvas').getContext('2d');
    c.fillStyle = color; const hex = c.fillStyle;
    if (hex.startsWith('#')) {
      const n = parseInt(hex.slice(1), 16);
      return `rgba(${(n >> 16) & 255},${(n >> 8) & 255},${n & 255},${a})`;
    }
    return hex.replace(/rgba?\(([^)]+)\)/, (m, v) => `rgba(${v.split(',').slice(0, 3).join(',')},${a})`);
  }

  function sizeCanvas(c, h) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = c.clientWidth;
    c.width = Math.round(w * dpr); c.height = Math.round(h * dpr);
    c.style.height = h + 'px';
    c.getContext('2d').setTransform(dpr, 0, 0, dpr, 0, 0);
  }
  function resize() {
    const w = stage.clientWidth;
    sizeCanvas(stage, Math.max(280, Math.min(480, Math.round(w * 0.64))));
    sizeCanvas(spark, 56);
    fit(); draw();
  }

  function select(id) {
    cur = data.find(d => d.id === id) || data[0];
    frames = cur.xyz.map(f => Float32Array.from(f, v => v / 100));
    // 3-frame moving average of bond orders, so bonds do not flicker at a threshold
    wbo = cur.wbo.map(series => {
      const s = series.map(v => v / 100);
      return Float32Array.from(s, (v, k) => {
        const a = s[Math.max(0, k - 1)], b = s[Math.min(s.length - 1, k + 1)];
        return (a + v + b) / 3;
      });
    });
    charges = cur.q.map(f => Float32Array.from(f, v => v / 100));
    t = cur.t[0];
    for (const b of list.querySelectorAll('button')) b.setAttribute('aria-pressed', String(b.dataset.id === cur.id));
    detail.innerHTML = '';
    const cond = document.createElement('p'); cond.className = 'cond'; cond.textContent = cur.conditions;
    const note = document.createElement('p'); note.textContent = cur.note;
    detail.append(cond, note);
    scrub.max = String(Math.round(cur.t[cur.t.length - 1]));
    fit(); draw();
  }

  // Fit the whole trajectory, as seen from the current viewing angle, into the canvas
  function fit() {
    if (!cur) return;
    const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const f of frames) for (let i = 0; i < f.length; i += 3) {
      const x = f[i], y = f[i + 1], z = f[i + 2];
      const px = cy * x + sy * z, pz = -sy * x + cy * z, py = cp * y - sp * pz;
      if (px < x0) x0 = px; if (px > x1) x1 = px; if (py < y0) y0 = py; if (py > y1) y1 = py;
    }
    const w = stage.clientWidth, h = stage.clientHeight || 300, pad = 0.9, top = 64, side = 24;
    scale = Math.min((w - 2 * side) / (x1 - x0 + 2 * pad), (h - top - side) / (y1 - y0 + 2 * pad));
    offX = -(x0 + x1) / 2; offY = -(y0 + y1) / 2; topPad = top - side;
  }
  let topPad = 40;

  function frameAt(time) {
    const ts = cur.t, n = ts.length;
    if (time <= ts[0]) return [0, 0];
    if (time >= ts[n - 1]) return [n - 2, 1];
    const k = Math.min(n - 2, Math.floor((time - ts[0]) / cur.dt));
    return [k, (time - ts[k]) / (ts[k + 1] - ts[k])];
  }
  const lerp = (a, b, u) => a + (b - a) * u;
  function positionsAt(k, u) {
    const a = frames[k], b = frames[k + 1], out = new Float32Array(a.length);
    for (let i = 0; i < a.length; i++) out[i] = lerp(a[i], b[i], u);
    return out;
  }

  function bondStyle(order, d, rsum) {
    if (order >= 0.75 && d < 1.3 * rsum) {
      if (order >= 2.5) return 'triple';
      if (order >= 1.55) return 'double';
      if (order >= 1.3) return 'aromatic';
      return 'single';
    }
    if (order >= 0.3 && d < 1.55 * rsum) return 'partial';
    return null;
  }

  // Bonds start and end at each sphere's edge, so they never paint over an atom face or its label
  function stick(ctx, a, b, off, width, colA, colB, dash) {
    const dx = b.x - a.x, dy = b.y - a.y, L = Math.hypot(dx, dy) || 1, ux = dx / L, uy = dy / L;
    const ta = Math.min(a.r * 0.8, L * 0.45), tb = Math.min(b.r * 0.8, L * 0.45);
    const ax = a.x + ux * ta + off[0], ay = a.y + uy * ta + off[1], bx = b.x - ux * tb + off[0], by = b.y - uy * tb + off[1];
    const mx = (ax + bx) / 2, my = (ay + by) / 2;
    ctx.setLineDash(dash || []);
    ctx.lineCap = dash ? 'butt' : 'round';
    ctx.strokeStyle = colors.stroke; ctx.lineWidth = width + 2;
    if (!dash) { ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke(); }
    ctx.lineWidth = width;
    if (colB) {
      ctx.strokeStyle = colA; ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(mx, my); ctx.stroke();
      ctx.strokeStyle = colB; ctx.beginPath(); ctx.moveTo(mx, my); ctx.lineTo(bx, by); ctx.stroke();
    } else {
      ctx.strokeStyle = colA; ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke();
    }
    ctx.setLineDash([]);
  }

  function draw() {
    if (!cur) return;
    const ctx = stage.getContext('2d');
    const w = stage.clientWidth, h = stage.clientHeight;
    ctx.clearRect(0, 0, w, h);
    const [k, u] = frameAt(t);
    const p = positionsAt(k, u), syms = cur.symbols, n = syms.length;
    const q = new Float32Array(n);
    for (let i = 0; i < n; i++) q[i] = lerp(charges[k][i], charges[k + 1][i], u);
    const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
    const P = [];
    for (let i = 0; i < n; i++) {
      const x = p[3 * i], y = p[3 * i + 1], z = p[3 * i + 2];
      const x1 = cy * x + sy * z, z1 = -sy * x + cy * z;
      const y2 = cp * y - sp * z1, z2 = sp * y + cp * z1;
      const S = scale * zoom;
      P.push({ i, x: w / 2 + (x1 + offX) * S, y: (h + topPad) / 2 - (y2 + offY) * S, z: z2, s: syms[i], ax: x, ay: y, az: z, r: RDRAW[syms[i]] * S });
    }

    // Bonds from Wiberg bond orders
    const bonds = [], sumBO = new Float32Array(n), parent = Array.from({ length: n }, (_, i) => i);
    const find = i => { while (parent[i] !== i) i = parent[i] = parent[parent[i]]; return i; };
    cur.pairs.forEach(([a, b], idx) => {
      const order = lerp(wbo[idx][k], wbo[idx][k + 1], u);
      sumBO[a] += order; sumBO[b] += order;
      const A = P[a], B = P[b];
      const d = Math.hypot(A.ax - B.ax, A.ay - B.ay, A.az - B.az);
      const style = bondStyle(order, d, RCOV[A.s] + RCOV[B.s]);
      if (!style) return;
      if (style !== 'partial') parent[find(a)] = find(b);
      bonds.push({ kind: 'b', a: A, b: B, style, order, z: (A.z + B.z) / 2 - 0.01 });
    });

    // Charge clouds (behind everything)
    if (optCloud.checked) {
      for (const A of P) {
        const qa = q[A.i], m = Math.min(1, Math.abs(qa) / 0.7);
        if (Math.abs(qa) < 0.12) continue;
        const R = A.r * (1.6 + 0.9 * m);
        const col = qa < 0 ? colors.neg : colors.pos;
        const g = ctx.createRadialGradient(A.x, A.y, A.r * 0.6, A.x, A.y, R);
        g.addColorStop(0, rgba(col, 0.5 * m + 0.12));
        g.addColorStop(1, rgba(col, 0));
        ctx.fillStyle = g; ctx.beginPath(); ctx.arc(A.x, A.y, R, 0, Math.PI * 2); ctx.fill();
      }
    }

    const items = bonds.concat(P.map(A => ({ kind: 'a', a: A, z: A.z })));
    items.sort((s1, s2) => s1.z - s2.z);
    const bw = Math.max(2.4, scale * zoom * 0.11);
    for (const it of items) {
      if (it.kind === 'b') {
        const { a, b, style } = it;
        const dx = b.x - a.x, dy = b.y - a.y, L = Math.hypot(dx, dy) || 1;
        const nx = -dy / L, ny = dx / L;
        const gap = bw * 0.78;
        const cA = colors[a.s], cB = colors[b.s];
        if (style === 'single') stick(ctx, a, b, [0, 0], bw, cA, cB);
        else if (style === 'double') {
          stick(ctx, a, b, [nx * gap, ny * gap], bw * 0.62, cA, cB);
          stick(ctx, a, b, [-nx * gap, -ny * gap], bw * 0.62, cA, cB);
        } else if (style === 'aromatic') {
          stick(ctx, a, b, [nx * gap, ny * gap], bw * 0.62, cA, cB);
          stick(ctx, a, b, [-nx * gap, -ny * gap], bw * 0.55, cA, cB, [bw * 0.9, bw * 0.8]);
        } else if (style === 'triple') {
          stick(ctx, a, b, [0, 0], bw * 0.5, cA, cB);
          stick(ctx, a, b, [nx * gap * 1.5, ny * gap * 1.5], bw * 0.5, cA, cB);
          stick(ctx, a, b, [-nx * gap * 1.5, -ny * gap * 1.5], bw * 0.5, cA, cB);
        } else {
          stick(ctx, a, b, [0, 0], bw * 0.7, colors.partial, null, [bw * 1.1, bw * 0.9]);
        }
      } else {
        const A = it.a, r = A.r;
        const g = ctx.createRadialGradient(A.x - r * 0.35, A.y - r * 0.35, r * 0.1, A.x, A.y, r);
        g.addColorStop(0, '#ffffff'); g.addColorStop(0.28, colors[A.s]); g.addColorStop(1, colors[A.s]);
        ctx.fillStyle = g; ctx.strokeStyle = colors.stroke; ctx.lineWidth = 1;
        ctx.beginPath(); ctx.arc(A.x, A.y, r, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        if (A.s !== 'C' && A.s !== 'H' && r >= 6) {
          ctx.fillStyle = A.s === 'S' ? '#2a2206' : '#ffffff';
          ctx.font = `600 ${Math.round(Math.min(14, Math.max(9, r * 1.05)))}px ${colors.mono}`;
          ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
          ctx.fillText(A.s, A.x, A.y + 0.5);
        }
      }
    }
    ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';

    // Unpaired electrons: valence left over after the computed bond orders (radical systems only)
    if (cur.radicals) {
      for (const A of P) {
        if (A.s === 'H') continue;
        const free = VALENCE[A.s] - sumBO[A.i];
        if (free < 0.2) continue;
        let vx = 0, vy = 0;
        for (const it of bonds) {
          if (it.style === 'partial') continue;
          const o = it.a === A ? it.b : it.b === A ? it.a : null;
          if (o) { vx += o.x - A.x; vy += o.y - A.y; }
        }
        let L = Math.hypot(vx, vy);
        if (L < 1e-3) { vx = 0; vy = -1; L = 1; }
        const dx = -vx / L, dy = -vy / L, rr = A.r + 7;
        ctx.fillStyle = rgba(colors.ink, Math.min(1, 0.25 + free));
        ctx.beginPath(); ctx.arc(A.x + dx * rr, A.y + dy * rr, 3.2 + 1.2 * Math.min(1, free), 0, Math.PI * 2); ctx.fill();
      }
    }

    // Atom charge numbers
    if (optQnum.checked) {
      ctx.font = `500 11px ${colors.mono}`;
      for (const A of P) {
        const qa = q[A.i];
        if (Math.abs(qa) < 0.2) continue;
        ctx.fillStyle = qa < 0 ? colors.neg : colors.pos;
        ctx.fillText(fmtQ(qa), A.x + A.r * 0.75, A.y + A.r + 11);
      }
    }

    // Net charge on each molecule (connected fragment)
    if (optFrag.checked) {
      const groups = new Map();
      for (const A of P) {
        const root = find(A.i);
        if (!groups.has(root)) groups.set(root, []);
        groups.get(root).push(A);
      }
      ctx.font = `600 12px ${colors.mono}`;
      for (const atoms of groups.values()) {
        const Q = atoms.reduce((s, A) => s + q[A.i], 0);
        if (Math.abs(Q) < 0.2) continue;
        const top = Math.min(...atoms.map(A => A.y - A.r));
        const cx = atoms.reduce((s, A) => s + A.x, 0) / atoms.length;
        const label = fmtQ(Q) + ' e';
        const tw = ctx.measureText(label).width, bh = 20, bx = Math.max(4, Math.min(w - tw - 20, cx - tw / 2 - 8)), by = Math.max(4, top - bh - 8);
        const col = Q < 0 ? colors.neg : colors.pos;
        ctx.fillStyle = colors.surface; ctx.strokeStyle = col; ctx.lineWidth = 1.5;
        ctx.beginPath();
        if (ctx.roundRect) ctx.roundRect(bx, by, tw + 16, bh, 10); else ctx.rect(bx, by, tw + 16, bh);
        ctx.fill(); ctx.stroke();
        ctx.fillStyle = col; ctx.fillText(label, bx + 8, by + 14);
      }
    }

    const e = lerp(cur.epot[k], cur.epot[k + 1], u), eb = lerp(cur.ebias[k], cur.ebias[k + 1], u);
    const spin = cur.uhf ? 'doublet' : (cur.radicals ? 'singlet radical pair' : 'closed shell');
    const tot = cur.charge ? (cur.charge < 0 ? MINUS : '+') + Math.abs(cur.charge) : '0';
    hud.innerHTML = `<strong>${cur.title}</strong><br>t = ${t.toFixed(0)} fs · ΔE = ${e >= 0 ? '+' : MINUS}${Math.abs(e).toFixed(1)} kcal/mol` +
      `<br>total charge ${tot} · ${spin}` +
      (Math.max(...cur.ebias) > 0.01 ? `<br>spring ${eb.toFixed(1)} kcal/mol` : '');
    scrub.value = String(Math.round(t));
    drawSpark(k, u);
  }

  function drawSpark(k, u) {
    const ctx = spark.getContext('2d'), w = spark.clientWidth, h = 56, pad = 6;
    ctx.clearRect(0, 0, w, h);
    const ts = cur.t, t0 = ts[0], t1 = ts[ts.length - 1];
    const all = cur.epot.concat(cur.ebias);
    let lo = Math.min(...all), hi = Math.max(...all);
    if (hi - lo < 1) { hi += 0.5; lo -= 0.5; }
    const X = v => pad + (v - t0) / (t1 - t0) * (w - 2 * pad);
    const Y = v => h - pad - (v - lo) / (hi - lo) * (h - 2 * pad);
    ctx.strokeStyle = colors.line; ctx.lineWidth = 1; ctx.setLineDash([]);
    ctx.beginPath(); ctx.moveTo(pad, Y(0)); ctx.lineTo(w - pad, Y(0)); ctx.stroke();
    const line = (arr, color, dash) => {
      ctx.strokeStyle = color; ctx.lineWidth = 1.5; ctx.setLineDash(dash);
      ctx.beginPath(); arr.forEach((v, j) => { const x = X(ts[j]), y = Y(v); j ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }); ctx.stroke();
    };
    if (Math.max(...cur.ebias) > 0.01) line(cur.ebias, colors.forced, [4, 3]);
    line(cur.epot, colors.accent, []);
    ctx.setLineDash([]);
    const x = X(t);
    ctx.strokeStyle = colors.ink; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(x, 2); ctx.lineTo(x, h - 2); ctx.stroke();
    ctx.fillStyle = colors.accent; ctx.beginPath(); ctx.arc(x, Y(lerp(cur.epot[k], cur.epot[k + 1], u)), 3, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = colors.muted; ctx.font = '11px ' + colors.mono;
    ctx.fillText('E (kcal/mol)', pad + 2, 12);
    const label = `${t1.toFixed(0)} fs`; ctx.fillText(label, w - pad - ctx.measureText(label).width, 12);
  }

  function rate() {
    const v = speedSel.value;
    return v === 'live' ? LIVE_FS_PER_S(cur.symbols.length) : Number(v);
  }
  function tick(now) {
    if (playing && cur) {
      if (!last) last = now;
      const dt = Math.min(0.1, (now - last) / 1000);
      last = now;
      const end = cur.t[cur.t.length - 1];
      if (now < holdUntil) { /* hold the last frame briefly before looping */ }
      else if (t >= end) { t = cur.t[0]; }
      else { t = Math.min(end, t + dt * rate()); if (t >= end) holdUntil = now + 1500; }
      draw();
    } else { last = 0; }
    requestAnimationFrame(tick);
  }

  playBtn.addEventListener('click', () => { playing = !playing; playBtn.textContent = playing ? 'Pause' : 'Play'; last = 0; });
  scrub.addEventListener('input', () => { t = Number(scrub.value); holdUntil = 0; draw(); });
  speedSel.addEventListener('change', () => { last = 0; });
  for (const el of [optCloud, optFrag, optQnum]) el.addEventListener('change', draw);
  document.getElementById('zoom-in').addEventListener('click', () => { zoom = Math.min(4, zoom * 1.25); draw(); });
  document.getElementById('zoom-out').addEventListener('click', () => { zoom = Math.max(0.4, zoom / 1.25); draw(); });
  document.getElementById('zoom-fit').addEventListener('click', () => { zoom = 1; fit(); draw(); });

  let drag = null;
  stage.addEventListener('pointerdown', e => { drag = { x: e.clientX, y: e.clientY }; stage.setPointerCapture(e.pointerId); });
  stage.addEventListener('pointermove', e => {
    if (!drag) return;
    yaw += (e.clientX - drag.x) * 0.01; pitch += (e.clientY - drag.y) * 0.01;
    pitch = Math.max(-1.5, Math.min(1.5, pitch));
    drag = { x: e.clientX, y: e.clientY }; draw();
  });
  const endDrag = () => { if (drag) { drag = null; fit(); draw(); } };
  stage.addEventListener('pointerup', endDrag); stage.addEventListener('pointercancel', endDrag);

  window.addEventListener('resize', resize);
  const mq = window.matchMedia('(prefers-color-scheme: dark)');
  const recolor = () => { readColors(); draw(); };
  if (mq.addEventListener) mq.addEventListener('change', recolor);
  new MutationObserver(recolor).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });

  readColors();
  playBtn.textContent = playing ? 'Pause' : 'Play';
  fetch('trajectories.json').then(r => r.json()).then(d => {
    data = d;
    for (const tr of data) {
      const li = document.createElement('li');
      const b = document.createElement('button');
      b.type = 'button'; b.dataset.id = tr.id; b.setAttribute('aria-pressed', 'false');
      const nm = document.createElement('span'); nm.className = 'name'; nm.textContent = tr.title;
      const pill = document.createElement('span'); pill.className = 'pill ' + tr.label.replace(/\s+/g, '-'); pill.textContent = tr.label;
      b.append(nm, pill);
      b.addEventListener('click', () => { zoom = 1; select(tr.id); holdUntil = 0; });
      li.append(b); list.append(li);
    }
    resize();
    select(data[0].id);
    requestAnimationFrame(tick);
  }).catch(() => {
    detail.innerHTML = '<p class="cond">The trajectory file could not be loaded.</p>';
  });
})();

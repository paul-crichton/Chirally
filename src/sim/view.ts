// Canvas renderer for the Reaction Playground: bonds from bond orders (single, double, triple,
// delocalised, dashed partial), charge clouds, per-molecule charge badges and unpaired-electron dots.
// Drag empty space to rotate, wheel to zoom, drag an atom to pull it with a spring.
import type { LiveBond, Perception } from './bonds';

const RDRAW: Record<string, number> = { H: 0.17, B: 0.27, C: 0.27, N: 0.26, O: 0.26, F: 0.24, P: 0.33, S: 0.35, Cl: 0.33, Br: 0.36, I: 0.4 };
const VALENCE: Record<string, number> = { H: 1, B: 3, C: 4, N: 3, O: 2, F: 1, P: 3, S: 2, Cl: 1, Br: 1, I: 1 };
const COLOR_VAR: Record<string, string> = { H: '--pg-h', C: '--pg-c', N: '--pg-n', O: '--pg-o', S: '--pg-s', Cl: '--pg-cl', B: '--pg-b', Br: '--pg-br' };
const MINUS = '−';

export interface ViewOptions {
  clouds: boolean;
  fragmentCharges: boolean;
  atomCharges: boolean;
  /** Show unpaired-electron dots (only meaningful for open-shell systems). */
  radicals: boolean;
}

type P2 = { i: number; x: number; y: number; z: number; r: number };

export class PlaygroundView {
  opts: ViewOptions = { clouds: true, fragmentCharges: true, atomCharges: false, radicals: false };
  onGrab: ((atom: number) => void) | null = null;
  onDrag: ((target: [number, number, number]) => void) | null = null;
  onRelease: (() => void) | null = null;
  private ctx: CanvasRenderingContext2D;
  private symbols: string[] = [];
  private yaw = 0.5;
  private pitch = -0.35;
  private zoom = 1;
  private scale = 40;
  /** Pixels at the top kept clear of badges (the panel's HUD text sits there). */
  topInset = 4;
  private centre: [number, number, number] = [0, 0, 0];
  private proj: P2[] = [];
  private last: { x: Float64Array; p: Perception | null; q: Float64Array | null } | null = null;
  private drag: { kind: 'rotate' | 'atom'; x: number; y: number; atom?: number; depth?: number } | null = null;
  private colors: Record<string, string> = {};
  private ro: ResizeObserver | null = null;

  constructor(readonly canvas: HTMLCanvasElement) {
    this.ctx = canvas.getContext('2d')!;
    canvas.addEventListener('pointerdown', (e) => this.down(e));
    canvas.addEventListener('pointermove', (e) => this.move(e));
    canvas.addEventListener('pointerup', (e) => this.up(e));
    canvas.addEventListener('pointercancel', (e) => this.up(e));
    canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      this.zoom = Math.min(5, Math.max(0.3, this.zoom * (e.deltaY < 0 ? 1.12 : 1 / 1.12)));
      this.redraw();
    }, { passive: false });
    if (typeof ResizeObserver !== 'undefined') {
      this.ro = new ResizeObserver(() => this.resize());
      this.ro.observe(canvas);
    }
    this.readColors();
  }

  dispose(): void {
    this.ro?.disconnect();
  }

  readColors(): void {
    const cs = getComputedStyle(this.canvas);
    const v = (n: string, fb: string) => cs.getPropertyValue(n).trim() || fb;
    this.colors = {
      H: v('--pg-h', '#f2f4f7'), C: v('--pg-c', '#59606b'), N: v('--pg-n', '#3b62d9'), O: v('--pg-o', '#d9443a'),
      S: v('--pg-s', '#d9a521'), Cl: v('--pg-cl', '#2f9e52'), B: v('--pg-b', '#f0a080'), Br: v('--pg-br', '#a5482a'),
      other: v('--pg-other', '#c060c0'), stroke: v('--pg-stroke', 'rgba(20,28,40,.55)'), ink: v('--pg-ink', '#18202c'),
      neg: v('--pg-neg', '#e0413b'), pos: v('--pg-pos', '#2f6cf0'), partial: v('--pg-partial', '#c77a12'),
      surface: v('--pg-surface', '#ffffff'), mono: v('--pg-mono', 'ui-monospace, Menlo, monospace'),
    };
    void COLOR_VAR;
    this.redraw();
  }

  setSystem(symbols: string[], x: Float64Array): void {
    this.symbols = symbols;
    this.zoom = 1;
    this.fit(x);
  }

  /** Centres and scales the view on the given coordinates. */
  fit(x: Float64Array): void {
    const n = this.symbols.length;
    let c: [number, number, number] = [0, 0, 0];
    for (let i = 0; i < n; i++) for (let d = 0; d < 3; d++) c[d] += x[3 * i + d] / n;
    let r = 0;
    for (let i = 0; i < n; i++) r = Math.max(r, Math.hypot(x[3 * i] - c[0], x[3 * i + 1] - c[1], x[3 * i + 2] - c[2]));
    this.centre = c;
    const w = this.canvas.clientWidth || 300, h = this.canvas.clientHeight || 300;
    this.scale = Math.min(w, h) / (2 * (r + 1.6));
  }

  resetView(): void {
    this.yaw = 0.5; this.pitch = -0.35; this.zoom = 1;
    if (this.last) this.fit(this.last.x);
    this.redraw();
  }

  private resize(): void {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    if (!w || !h) return;
    this.canvas.width = Math.round(w * dpr);
    this.canvas.height = Math.round(h * dpr);
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    this.redraw();
  }

  private rot(): number[] {
    const cy = Math.cos(this.yaw), sy = Math.sin(this.yaw), cp = Math.cos(this.pitch), sp = Math.sin(this.pitch);
    // rows of the rotation matrix world → camera
    return [cy, 0, sy, -sp * sy, cp, sp * cy, -cp * sy, -sp, cp * cy];
  }

  private redraw(): void {
    if (this.last) this.draw(this.last.x, this.last.p, this.last.q);
  }

  draw(x: Float64Array, p: Perception | null, q: Float64Array | null): void {
    this.last = { x, p, q };
    const ctx = this.ctx, w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    if (!w || !h) return;
    ctx.clearRect(0, 0, w, h);
    const R = this.rot(), S = this.scale * this.zoom, c = this.centre, n = this.symbols.length;
    const P: P2[] = [];
    for (let i = 0; i < n; i++) {
      const X = x[3 * i] - c[0], Y = x[3 * i + 1] - c[1], Z = x[3 * i + 2] - c[2];
      const cx = R[0] * X + R[1] * Y + R[2] * Z, cyy = R[3] * X + R[4] * Y + R[5] * Z, cz = R[6] * X + R[7] * Y + R[8] * Z;
      P.push({ i, x: w / 2 + cx * S, y: h / 2 - cyy * S, z: cz, r: (RDRAW[this.symbols[i]] ?? 0.3) * S });
    }
    this.proj = P;
    const bonds = p?.bonds ?? [];
    const col = (s: string) => this.colors[s] ?? this.colors.other;

    if (this.opts.clouds && q) {
      for (const A of P) {
        const qa = q[A.i];
        if (Math.abs(qa) < 0.12) continue;
        const m = Math.min(1, Math.abs(qa) / 0.7), Rr = A.r * (1.6 + 0.9 * m);
        const g = ctx.createRadialGradient(A.x, A.y, A.r * 0.6, A.x, A.y, Rr);
        g.addColorStop(0, withAlpha(qa < 0 ? this.colors.neg : this.colors.pos, 0.5 * m + 0.12));
        g.addColorStop(1, withAlpha(qa < 0 ? this.colors.neg : this.colors.pos, 0));
        ctx.fillStyle = g;
        ctx.beginPath(); ctx.arc(A.x, A.y, Rr, 0, 2 * Math.PI); ctx.fill();
      }
    }

    type Item = { z: number; bond?: LiveBond; atom?: P2 };
    const items: Item[] = bonds.map((b) => ({ z: (P[b.i].z + P[b.j].z) / 2 - 0.01, bond: b }));
    for (const A of P) items.push({ z: A.z, atom: A });
    items.sort((a, b) => a.z - b.z);
    const bw = Math.max(2.4, S * 0.11);
    for (const it of items) {
      if (it.bond) this.drawBond(it.bond, P, bw, col);
      else this.drawAtom(it.atom!, col);
    }

    if (this.opts.radicals) {
      const sum = new Float64Array(n);
      for (const b of bonds) { sum[b.i] += b.order; sum[b.j] += b.order; }
      for (const A of P) {
        const v = VALENCE[this.symbols[A.i]];
        if (!v || this.symbols[A.i] === 'H') continue;
        const free = v - sum[A.i];
        if (free < 0.35) continue;
        let vx = 0, vy = 0;
        for (const b of bonds) {
          if (b.style === 'partial') continue;
          const o = b.i === A.i ? P[b.j] : b.j === A.i ? P[b.i] : null;
          if (o) { vx += o.x - A.x; vy += o.y - A.y; }
        }
        const L = Math.hypot(vx, vy) || 1;
        const dx = vx ? -vx / L : 0, dy = vx || vy ? -vy / L : -1;
        ctx.fillStyle = withAlpha(this.colors.ink, Math.min(1, 0.3 + free));
        ctx.beginPath(); ctx.arc(A.x + dx * (A.r + 7), A.y + dy * (A.r + 7), 3.4, 0, 2 * Math.PI); ctx.fill();
      }
    }

    if (this.opts.atomCharges && q) {
      ctx.font = `500 11px ${this.colors.mono}`;
      for (const A of P) {
        const qa = q[A.i];
        if (Math.abs(qa) < 0.2) continue;
        ctx.fillStyle = qa < 0 ? this.colors.neg : this.colors.pos;
        ctx.fillText(fmtQ(qa), A.x + A.r * 0.75, A.y + A.r + 11);
      }
    }

    if (this.opts.fragmentCharges && p && q) {
      ctx.font = `600 12px ${this.colors.mono}`;
      const groups = new Map<number, P2[]>();
      for (const A of P) {
        const f = p.fragmentOf[A.i];
        if (!groups.has(f)) groups.set(f, []);
        groups.get(f)!.push(A);
      }
      for (const [f, atoms] of groups) {
        const Q = p.fragmentCharge[f];
        if (Math.abs(Q) < 0.2) continue;
        const top = Math.min(...atoms.map((A) => A.y - A.r));
        const cx = atoms.reduce((s, A) => s + A.x, 0) / atoms.length;
        const label = fmtQ(Q) + ' e', tw = ctx.measureText(label).width;
        const bottom = Math.max(...atoms.map((A) => A.y + A.r));
        // above the molecule unless that would run under the HUD text, then below it
        const bx = Math.max(4, Math.min(w - tw - 20, cx - tw / 2 - 8));
        const by = top - 28 >= this.topInset ? top - 28 : Math.min(bottom + 8, h - 24);
        const cc = Q < 0 ? this.colors.neg : this.colors.pos;
        ctx.fillStyle = this.colors.surface; ctx.strokeStyle = cc; ctx.lineWidth = 1.5;
        ctx.beginPath();
        if (ctx.roundRect) ctx.roundRect(bx, by, tw + 16, 20, 10); else ctx.rect(bx, by, tw + 16, 20);
        ctx.fill(); ctx.stroke();
        ctx.fillStyle = cc; ctx.fillText(label, bx + 8, by + 14);
      }
    }
  }

  private stick(a: P2, b: P2, off: [number, number], width: number, ca: string, cb: string | null, dash: number[] | null): void {
    const ctx = this.ctx;
    const dx = b.x - a.x, dy = b.y - a.y, L = Math.hypot(dx, dy) || 1, ux = dx / L, uy = dy / L;
    const ta = Math.min(a.r * 0.8, L * 0.45), tb = Math.min(b.r * 0.8, L * 0.45);
    const ax = a.x + ux * ta + off[0], ay = a.y + uy * ta + off[1], bx = b.x - ux * tb + off[0], by = b.y - uy * tb + off[1];
    const mx = (ax + bx) / 2, my = (ay + by) / 2;
    ctx.setLineDash(dash ?? []);
    ctx.lineCap = dash ? 'butt' : 'round';
    if (!dash) {
      ctx.strokeStyle = this.colors.stroke; ctx.lineWidth = width + 2;
      ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke();
    }
    ctx.lineWidth = width;
    if (cb) {
      ctx.strokeStyle = ca; ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(mx, my); ctx.stroke();
      ctx.strokeStyle = cb; ctx.beginPath(); ctx.moveTo(mx, my); ctx.lineTo(bx, by); ctx.stroke();
    } else {
      ctx.strokeStyle = ca; ctx.beginPath(); ctx.moveTo(ax, ay); ctx.lineTo(bx, by); ctx.stroke();
    }
    ctx.setLineDash([]);
  }

  private drawBond(b: LiveBond, P: P2[], bw: number, col: (s: string) => string): void {
    const A = P[b.i], B = P[b.j];
    const dx = B.x - A.x, dy = B.y - A.y, L = Math.hypot(dx, dy) || 1, nx = -dy / L, ny = dx / L, gap = bw * 0.78;
    const ca = col(this.symbols[b.i]), cb = col(this.symbols[b.j]);
    switch (b.style) {
      case 'single': this.stick(A, B, [0, 0], bw, ca, cb, null); break;
      case 'double':
        this.stick(A, B, [nx * gap, ny * gap], bw * 0.62, ca, cb, null);
        this.stick(A, B, [-nx * gap, -ny * gap], bw * 0.62, ca, cb, null);
        break;
      case 'aromatic':
        this.stick(A, B, [nx * gap, ny * gap], bw * 0.62, ca, cb, null);
        this.stick(A, B, [-nx * gap, -ny * gap], bw * 0.55, ca, cb, [bw * 0.9, bw * 0.8]);
        break;
      case 'triple':
        this.stick(A, B, [0, 0], bw * 0.5, ca, cb, null);
        this.stick(A, B, [nx * gap * 1.5, ny * gap * 1.5], bw * 0.5, ca, cb, null);
        this.stick(A, B, [-nx * gap * 1.5, -ny * gap * 1.5], bw * 0.5, ca, cb, null);
        break;
      default: this.stick(A, B, [0, 0], bw * 0.7, this.colors.partial, null, [bw * 1.1, bw * 0.9]);
    }
  }

  private drawAtom(A: P2, col: (s: string) => string): void {
    const ctx = this.ctx, r = A.r, s = this.symbols[A.i], c = col(s);
    const g = ctx.createRadialGradient(A.x - r * 0.35, A.y - r * 0.35, r * 0.1, A.x, A.y, r);
    g.addColorStop(0, '#ffffff'); g.addColorStop(0.28, c); g.addColorStop(1, c);
    ctx.fillStyle = g; ctx.strokeStyle = this.colors.stroke; ctx.lineWidth = this.drag?.atom === A.i ? 2.5 : 1;
    ctx.beginPath(); ctx.arc(A.x, A.y, r, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
    if (s !== 'C' && s !== 'H' && r >= 6) {
      ctx.fillStyle = s === 'S' ? '#2a2206' : '#ffffff';
      ctx.font = `600 ${Math.round(Math.min(14, Math.max(9, r * 1.05)))}px ${this.colors.mono}`;
      ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
      ctx.fillText(s, A.x, A.y + 0.5);
      ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
    }
  }

  // ── interaction

  private local(e: PointerEvent): [number, number] {
    const r = this.canvas.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  }

  /** Nearest atom under the pointer (front-most), or -1. */
  pick(x: number, y: number): number {
    let best = -1, bz = -Infinity;
    for (const A of this.proj) {
      if (Math.hypot(A.x - x, A.y - y) <= Math.max(A.r, 7) && A.z > bz) { best = A.i; bz = A.z; }
    }
    return best;
  }

  /** World coordinates of a screen point at camera depth `depth` (camera z). */
  private unproject(sx: number, sy: number, depth: number): [number, number, number] {
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight, S = this.scale * this.zoom, R = this.rot();
    const cx = (sx - w / 2) / S, cy = -(sy - h / 2) / S, cz = depth;
    // inverse rotation = transpose
    return [
      R[0] * cx + R[3] * cy + R[6] * cz + this.centre[0],
      R[1] * cx + R[4] * cy + R[7] * cz + this.centre[1],
      R[2] * cx + R[5] * cy + R[8] * cz + this.centre[2],
    ];
  }

  private down(e: PointerEvent): void {
    const [x, y] = this.local(e);
    this.canvas.setPointerCapture(e.pointerId);
    const atom = this.onGrab ? this.pick(x, y) : -1;
    if (atom >= 0) {
      this.drag = { kind: 'atom', x, y, atom, depth: this.proj[atom].z };
      this.onGrab!(atom);
      this.onDrag?.(this.unproject(x, y, this.drag.depth!));
    } else this.drag = { kind: 'rotate', x, y };
  }

  private move(e: PointerEvent): void {
    if (!this.drag) {
      const [x, y] = this.local(e);
      this.canvas.style.cursor = this.onGrab && this.pick(x, y) >= 0 ? 'grab' : 'default';
      return;
    }
    const [x, y] = this.local(e);
    if (this.drag.kind === 'rotate') {
      this.yaw += (x - this.drag.x) * 0.01;
      this.pitch = Math.max(-1.5, Math.min(1.5, this.pitch + (y - this.drag.y) * 0.01));
      this.drag.x = x; this.drag.y = y;
      this.redraw();
    } else {
      this.onDrag?.(this.unproject(x, y, this.drag.depth!));
    }
  }

  private up(e: PointerEvent): void {
    if (this.drag?.kind === 'atom') this.onRelease?.();
    this.drag = null;
    try { this.canvas.releasePointerCapture(e.pointerId); } catch { /* already released */ }
    this.redraw();
  }
}

function fmtQ(q: number): string {
  return (q < 0 ? MINUS : '+') + Math.abs(q).toFixed(2);
}

function withAlpha(color: string, a: number): string {
  const m = /^#([0-9a-f]{6})$/i.exec(color.trim());
  if (m) {
    const n = parseInt(m[1], 16);
    return `rgba(${(n >> 16) & 255},${(n >> 8) & 255},${n & 255},${a})`;
  }
  const r = /rgba?\(([^)]+)\)/.exec(color);
  if (r) return `rgba(${r[1].split(',').slice(0, 3).join(',')},${a})`;
  return color;
}

import { describe, it, expect } from 'vitest';
import { parseSmiles } from '../src/chem/smiles';
import { embed3D, UFF, coordsOf } from '../src/chem/3d/index';
import { Mol } from '../src/chem/mol';

const MASS: Record<string, number> = { H: 1.008, C: 12.011, N: 14.007, O: 15.999 };
const ACC = 4.184e-4; // 1 kcal/mol/Å/amu in Å/fs²

/** Atom indices of each connected component. */
function components(m: Mol): number[][] {
  const adj: number[][] = m.atoms.map(() => []);
  for (const b of m.bonds) { adj[b.a].push(b.b); adj[b.b].push(b.a); }
  const seen = new Array(m.atoms.length).fill(false), out: number[][] = [];
  for (let s = 0; s < m.atoms.length; s++) {
    if (seen[s]) continue;
    const comp: number[] = [], stack = [s];
    seen[s] = true;
    while (stack.length) {
      const i = stack.pop()!;
      comp.push(i);
      for (const j of adj[i]) if (!seen[j]) { seen[j] = true; stack.push(j); }
    }
    out.push(comp);
  }
  return out;
}

/** Butadiene and ethylene, centres of mass `gap` Å apart along x, with relative kinetic energy `ekcal` toward each other. */
function collisionSetup(gap: number, ekcal: number) {
  const m = embed3D(parseSmiles('C=CC=C.C=C'), { seed: 5 });
  const [A, B] = components(m).sort((p, q) => q.length - p.length);
  const x = coordsOf(m);
  const mass = Float64Array.from(m.atoms, (a) => MASS[a.el]);
  const com = (idx: number[]) => {
    const c = [0, 0, 0];
    let mt = 0;
    for (const i of idx) { for (let d = 0; d < 3; d++) c[d] += mass[i] * x[3 * i + d]; mt += mass[i]; }
    return { c: c.map((v) => v / mt), mt };
  };
  const a = com(A), b = com(B);
  for (const i of A) for (let d = 0; d < 3; d++) x[3 * i + d] -= a.c[d];
  for (const i of B) for (let d = 0; d < 3; d++) x[3 * i + d] += (d === 0 ? gap : 0) - b.c[d];
  const mu = (a.mt * b.mt) / (a.mt + b.mt);
  const vrel = Math.sqrt((2 * ekcal * ACC) / mu);
  const v = new Float64Array(x.length);
  for (const i of A) v[3 * i] = (vrel * b.mt) / (a.mt + b.mt);
  for (const i of B) v[3 * i] = (-vrel * a.mt) / (a.mt + b.mt);
  return { m, x, v, mass, A, B };
}

describe('UFF non-bonded pair list follows the atoms', () => {
  it('molecules started out of each other\'s range collide instead of passing through each other', () => {
    // 19 Å between centres leaves no atom pair inside the 12 Å cutoff at the start
    const { m, x, v, mass, A, B } = collisionSetup(19, 30);
    const ff = new UFF(m, {}, x);
    const carbons = (idx: number[]) => idx.filter((i) => m.atoms[i].el === 'C');
    const cA = carbons(A), cB = carbons(B);
    const closestCC = () => {
      let best = Infinity;
      for (const i of cA) for (const j of cB) {
        const dx = x[3 * i] - x[3 * j], dy = x[3 * i + 1] - x[3 * j + 1], dz = x[3 * i + 2] - x[3 * j + 2];
        best = Math.min(best, Math.hypot(dx, dy, dz));
      }
      return best;
    };
    let startMin = Infinity;
    for (const i of A) for (const j of B) startMin = Math.min(startMin, Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]));
    expect(startMin).toBeGreaterThan(12);
    const dt = 0.5, g = new Float64Array(x.length);
    ff.energy(x, g);
    let closest = closestCC();
    let endCOMgap = 0;
    for (let step = 0; step < 2400; step++) {
      for (let k = 0; k < x.length; k++) {
        v[k] -= (0.5 * dt * ACC * g[k]) / mass[Math.floor(k / 3)];
        x[k] += dt * v[k];
      }
      ff.energy(x, g);
      for (let k = 0; k < x.length; k++) v[k] -= (0.5 * dt * ACC * g[k]) / mass[Math.floor(k / 3)];
      closest = Math.min(closest, closestCC());
    }
    const comX = (idx: number[]) => idx.reduce((s, i) => s + mass[i] * x[3 * i], 0) / idx.reduce((s, i) => s + mass[i], 0);
    endCOMgap = comX(B) - comX(A);
    expect(closest).toBeLessThan(4.5); // they really met
    expect(closest).toBeGreaterThan(2.5); // and repelled
    expect(endCOMgap).toBeGreaterThan(0); // ethylene bounced back instead of tunnelling through
    expect(ff.pairListBuilds).toBeGreaterThan(1);
  });

  it('energy does not depend on when the list was last rebuilt', () => {
    const { m, x, B } = collisionSetup(14, 30);
    const ff = new UFF(m, { electrostatics: true }, x);
    const y = x.slice();
    for (const i of B) y[3 * i] -= 9; // drag ethylene to ~5 Å
    const moved = ff.energy(y);
    const fresh = new UFF(m, { electrostatics: true }, y).energy(y);
    expect(moved).toBeCloseTo(fresh, 10);
  });

  it('energy and gradient stay smooth across the cutoff switch', () => {
    const { m, x, B } = collisionSetup(11, 0);
    const ff = new UFF(m, { electrostatics: true }, x);
    const n = x.length, g = new Float64Array(n);
    let prev = NaN;
    for (let s = 0; s <= 40; s++) {
      const y = x.slice();
      for (const i of B) y[3 * i] += 0.05 * s; // sweep the pair distance through the 10–12 Å switch
      const e = ff.energy(y, g);
      if (!Number.isNaN(prev)) expect(Math.abs(e - prev)).toBeLessThan(0.05);
      prev = e;
      const h = 1e-5, k = 3 * B[0], yp = y.slice(), ym = y.slice();
      yp[k] += h; ym[k] -= h;
      expect(Math.abs((ff.energy(yp) - ff.energy(ym)) / (2 * h) - g[k])).toBeLessThan(1e-5);
    }
  });
});

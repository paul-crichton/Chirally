import { describe, it, expect } from 'vitest';
import { parseSmiles } from '../src/chem/smiles';
import { embed3D } from '../src/chem/3d/index';
import { systemFromMol } from '../src/sim/scene';
import { kabsch, pathEndpoints, maxDisplacement } from '../src/sim/path';

function rotate(x: Float64Array, axis: [number, number, number], deg: number, shift: [number, number, number] = [0, 0, 0], about?: [number, number, number], only?: number[]): Float64Array {
  const [ux, uy, uz] = (() => { const l = Math.hypot(...axis); return axis.map((v) => v / l); })();
  const t = (deg * Math.PI) / 180, c = Math.cos(t), s = Math.sin(t);
  const R = [
    [c + ux * ux * (1 - c), ux * uy * (1 - c) - uz * s, ux * uz * (1 - c) + uy * s],
    [uy * ux * (1 - c) + uz * s, c + uy * uy * (1 - c), uy * uz * (1 - c) - ux * s],
    [uz * ux * (1 - c) - uy * s, uz * uy * (1 - c) + ux * s, c + uz * uz * (1 - c)],
  ];
  const o = about ?? [0, 0, 0];
  const out = Float64Array.from(x);
  const idx = only ?? Array.from({ length: x.length / 3 }, (_, i) => i);
  for (const i of idx) {
    const p = [x[3 * i] - o[0], x[3 * i + 1] - o[1], x[3 * i + 2] - o[2]];
    for (let a = 0; a < 3; a++) out[3 * i + a] = R[a][0] * p[0] + R[a][1] * p[1] + R[a][2] * p[2] + o[a] + shift[a];
  }
  return out;
}

function sys3d(smiles: string) {
  return systemFromMol(embed3D(parseSmiles(smiles), { seed: 3 }));
}
const ethanol = () => sys3d('CCO');

describe('path end points', () => {
  it('Kabsch undoes a rigid rotation and translation (and never reflects)', () => {
    const sys = ethanol();
    const moved = rotate(sys.x, [1, 2, 0.5], 73, [4, -2, 1]);
    const back = kabsch(moved, sys.x);
    expect(maxDisplacement(back, sys.x)).toBeLessThan(1e-8);
    // a mirror image cannot be superposed: the best proper rotation leaves a residual
    const chiral = sys3d('CC(O)N');
    const mirror = Float64Array.from(chiral.x, (v, k) => (k % 3 === 0 ? -v : v));
    expect(maxDisplacement(kabsch(mirror, chiral.x), chiral.x)).toBeGreaterThan(0.1);
  });

  it('renumbers methyl hydrogens after a 120° turn instead of swapping them through each other', () => {
    const sys = ethanol();
    const H = sys.symbols.map((s, i) => (s === 'H' ? i : -1)).filter((i) => i >= 0);
    // methyl hydrogens: the three nearest C0
    const d0 = (i: number) => Math.hypot(sys.x[3 * i] - sys.x[0], sys.x[3 * i + 1] - sys.x[1], sys.x[3 * i + 2] - sys.x[2]);
    const methyl = H.filter((i) => d0(i) < 1.25);
    expect(methyl).toHaveLength(3);
    const c0: [number, number, number] = [sys.x[0], sys.x[1], sys.x[2]];
    const axis: [number, number, number] = [sys.x[3] - c0[0], sys.x[4] - c0[1], sys.x[5] - c0[2]];
    const turned = rotate(sys.x, axis, 120, [0, 0, 0], c0, methyl);
    expect(maxDisplacement(turned, sys.x)).toBeGreaterThan(1.5);
    const moved = rotate(turned, [0, 0, 1], 40, [1, 1, 1]);
    const { product, swapped } = pathEndpoints(sys, sys.x, moved);
    expect(swapped).toBe(3);
    expect(maxDisplacement(product, sys.x)).toBeLessThan(0.15); // the embedded methyl is not exactly threefold
  });

  it('leaves a hydrogen that moved to another atom alone', () => {
    const sys = ethanol();
    const o = sys.symbols.indexOf('O');
    const hO = sys.symbols.map((s, i) => i).filter((i) => sys.symbols[i] === 'H' && Math.hypot(sys.x[3 * i] - sys.x[3 * o], sys.x[3 * i + 1] - sys.x[3 * o + 1], sys.x[3 * i + 2] - sys.x[3 * o + 2]) < 1.1)[0];
    // move the O–H hydrogen 3 Å away (a transfer to a partner that is not modelled)
    const P = Float64Array.from(sys.x);
    P[3 * hO] += 3;
    const { product, swapped } = pathEndpoints(sys, sys.x, P);
    expect(swapped).toBe(0);
    expect(maxDisplacement(product, sys.x)).toBeGreaterThan(2);
  });
});

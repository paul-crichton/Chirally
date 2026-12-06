import { describe, it, expect } from 'vitest';
import { PRESETS, buildPreset } from '../src/sim/presets';
import { closestApproach, spinChoices, systemFromMol } from '../src/sim/scene';
import { parseSmiles } from '../src/chem/smiles';
import { embed3D } from '../src/chem/3d/index';

const dist = (x: Float64Array, i: number, j: number) => Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);

describe('Playground presets', () => {
  for (const p of PRESETS) {
    it(`${p.id}: builds two fragments with the reactive atoms ${p.distance} Å apart and no clashes`, () => {
      const sys = buildPreset(p);
      expect(sys.fragments.length).toBe(2);
      expect(sys.fragmentOf[p.pair[0]]).not.toBe(sys.fragmentOf[p.pair[1]]);
      expect(dist(sys.x, sys.target[0], sys.target[1])).toBeCloseTo(p.distance, 6);
      if (p.viaH) expect(sys.symbols[sys.target[1]]).toBe('H');
      expect(closestApproach(sys)).toBeGreaterThan(1.6);
      // the reactive pair is (close to) the closest heavy-atom contact between the fragments
      const heavy = sys.symbols.map((s, i) => (s === 'H' ? -1 : i)).filter((i) => i >= 0);
      let best = Infinity;
      for (const i of heavy) for (const j of heavy) if (sys.fragmentOf[i] !== sys.fragmentOf[j]) best = Math.min(best, dist(sys.x, i, j));
      expect(best).toBeGreaterThan((p.viaH ? p.distance + 0.9 : p.distance) - 0.6);
      const electrons = sys.numbers.reduce((s, z) => s + z, 0) - sys.charge;
      expect((electrons - (p.uhf ?? sys.defaultUhf)) % 2).toBe(0);
    });
  }

  it('derives charge and spin from the structure', () => {
    const thiol = systemFromMol(embed3D(parseSmiles('C[S-].C=CC(=O)OC')));
    expect(thiol.charge).toBe(-1);
    expect(thiol.defaultUhf).toBe(0);
    expect(spinChoices(thiol)).toEqual([[0, 'Singlet']]);
    const methyls = systemFromMol(embed3D(parseSmiles('[CH3].[CH3]')));
    expect(methyls.radicalFragments).toBe(2);
    expect(spinChoices(methyls)).toEqual([[0, 'Singlet'], [2, 'Triplet']]);
    const hoo = systemFromMol(embed3D(parseSmiles('[O]O.C=CCC=C')));
    expect(hoo.defaultUhf).toBe(1);
    expect(spinChoices(hoo)).toEqual([[1, 'Doublet']]);
  });

  it('SN2 placement puts the nucleophile behind the leaving group', () => {
    const p = PRESETS.find((q) => q.id === 'sn2-push')!;
    const sys = buildPreset(p);
    // Cl(0) ... C(1)-Br(2) roughly collinear
    const v1 = [0, 1, 2].map((d) => sys.x[d] - sys.x[3 + d]), v2 = [0, 1, 2].map((d) => sys.x[6 + d] - sys.x[3 + d]);
    const cos = (v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]) / (Math.hypot(...v1) * Math.hypot(...v2));
    expect(cos).toBeLessThan(-0.95);
  });

  it('a thiolate meets the alkene from the side of its C–S bond and the acrylate from above its plane', () => {
    const p = PRESETS.find((q) => q.id === 'thiol-acrylate')!;
    const sys = buildPreset(p);
    const P = (k: number) => [0, 1, 2].map((d) => sys.x[3 * k + d]);
    const ang = (i: number, j: number, k: number) => {
      const u = P(i).map((c, d) => c - P(j)[d]), v = P(k).map((c, d) => c - P(j)[d]);
      return (Math.acos((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (Math.hypot(...u) * Math.hypot(...v))) * 180) / Math.PI;
    };
    // atoms: C0 S1 | C2(beta)=C3 ...
    expect(ang(0, 1, 2)).toBeGreaterThan(95);
    expect(ang(0, 1, 2)).toBeLessThan(115);
    expect(ang(1, 2, 3)).toBeGreaterThan(80);
    expect(ang(1, 2, 3)).toBeLessThan(100);
  });
});

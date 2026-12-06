import { describe, it, expect } from 'vitest';
import { PRESETS, buildPreset } from '../src/sim/presets';
import { closestApproach, spinChoices, systemFromMol, solvate, groupOf, groupAtoms, placeFacing, openDirection, geometricNeighbours } from '../src/sim/scene';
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

  it('counts O₂ as a triplet and offers doublet or quartet with a methyl radical', () => {
    const o2 = systemFromMol(embed3D(parseSmiles('O=O'), { seed: 7 }));
    expect(o2.defaultUhf).toBe(2);
    expect(spinChoices(o2).map((c) => c[1])).toEqual(['Singlet', 'Triplet']);
    const pair = buildPreset(PRESETS.find((p) => p.id === 'methyl-o2')!);
    expect(pair.fragmentUnpaired).toEqual([1, 2]);
    expect(pair.defaultUhf).toBe(1);
    expect(spinChoices(pair)).toEqual([[1, 'Doublet'], [3, 'Quartet']]);
    const ethene = systemFromMol(embed3D(parseSmiles('C=C.O=O'), { seed: 7 }));
    expect(ethene.defaultUhf).toBe(2); // one radical species: start in its ground state
  });

  it('explicit waters hydrogen-bond to the hydroxide, keep the attack face open and travel with it', () => {
    const p = PRESETS.find((q) => q.id === 'ester-hydroxide-3w')!;
    const built = buildPreset(p);
    const sys = solvate(built, 3, built.target)!;
    const n0 = built.symbols.length;
    expect(sys.symbols.length).toBe(n0 + 9);
    expect(sys.charge).toBe(-1);
    expect(sys.defaultUhf).toBe(0);
    expect(sys.hostOf.filter((h) => h === sys.fragmentOf[0])).toHaveLength(3);
    const P = (k: number) => [0, 1, 2].map((d) => sys.x[3 * k + d]);
    const dist = (a: number, b: number) => Math.hypot(...P(a).map((c, d) => c - P(b)[d]));
    const open = openDirection(built, 0, geometricNeighbours(built)[0]);
    for (let w = 0; w < 3; w++) {
      const O = n0 + 3 * w, H1 = O + 1;
      expect(dist(O, 0)).toBeCloseTo(2.75, 2);
      expect(dist(H1, 0)).toBeCloseTo(1.78, 2); // donor H points at the hydroxide oxygen
      expect(dist(O, H1)).toBeCloseTo(0.97, 2);
      const u = P(O).map((c, d) => c - P(0)[d]);
      const cos = (u[0] * open[0] + u[1] * open[1] + u[2] * open[2]) / Math.hypot(...u);
      expect(cos).toBeLessThan(Math.cos((75 * Math.PI) / 180) + 1e-9);
      // waters clear of the ester
      for (let j = 0; j < n0; j++) if (sys.fragmentOf[j] !== sys.fragmentOf[0]) expect(dist(O, j)).toBeGreaterThan(2.4);
    }
    // waters count as part of the hydroxide for contact and launching, and move with it when placed
    const g = groupOf(sys);
    expect(new Set(Array.from(g)).size).toBe(2);
    expect(groupAtoms(sys, sys.fragmentOf[0])).toHaveLength(2 + 9);
    const before = dist(n0, 0);
    placeFacing(sys, sys.fragmentOf[2], 2, sys.fragmentOf[0], 0, 3.0);
    expect(dist(n0, 0)).toBeCloseTo(before, 6);
  });

  it('refuses explicit waters when there is no anion or reactive atom', () => {
    const sys = systemFromMol(embed3D(parseSmiles('CC.O'), { seed: 7 }));
    expect(solvate(sys, 3, null)).toBeNull();
  });
});

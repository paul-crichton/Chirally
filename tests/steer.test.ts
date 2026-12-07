import { describe, it, expect } from 'vitest';
import { createDoc, insertMol } from '../src/doc/document';
import { parseSmiles } from '../src/chem/smiles';
import { ChemDoc, Anchor } from '../src/doc/types';
import { embed3D } from '../src/chem/3d/index';
import { arrowSteering, addSteering, plainSmiles, steerTarget } from '../src/sim/steer';
import { systemFromMol } from '../src/sim/scene';
import { buildPreset, presetSteering, PRESETS } from '../src/sim/presets';
import { Simulation } from '../src/sim/core';
import { Engine, EngineResult, SimSpec } from '../src/sim/engine';

function put(doc: ChemDoc, smiles: string, x0: number): number[] {
  const m = parseSmiles(smiles);
  m.atoms.forEach((a, i) => { a.x = x0 + i; a.y = (i % 2) * 0.5; });
  return insertMol(doc, m).atomIds;
}
function arrow(doc: ChemDoc, from: Anchor, to: Anchor): number {
  const id = doc.nextId++;
  doc.curved.set(id, { id, type: 'curved', electrons: 2, from, to, c1: { t: 0.3, h: -0.4 }, c2: { t: 0.7, h: -0.4 } });
  return id;
}
function bondId(doc: ChemDoc, a: number, b: number): number {
  for (const bd of doc.bonds.values()) if ((bd.a === a && bd.b === b) || (bd.a === b && bd.b === a)) return bd.id;
  throw new Error('no bond');
}
const canon = (s: string) => plainSmiles(parseSmiles(s));

/** An engine that never needs to answer: only restraint bookkeeping is tested here. */
const idle: Engine = {
  label: 'test', close() {},
  async setup(_s: SimSpec, x: Float64Array): Promise<EngineResult> { return { energy: 0, gradient: new Float64Array(x.length), bonds: [], charges: new Float64Array(x.length / 3), scfRetried: false, ms: 0 }; },
  async compute(x: Float64Array): Promise<EngineResult> { return this.setup({} as SimSpec, x); },
};

describe('arrow steering', () => {
  it('thiolate Michael addition: three arrows → one bond to form, enolate predicted', () => {
    const doc = createDoc();
    const [, s] = put(doc, 'C[S-]', 0);
    const [c2, c3, c4, o5] = put(doc, 'C=CC(=O)OC', 4);
    const ids = [arrow(doc, { type: 'atom', id: s }, { type: 'between', a: s, b: c2 }),
      arrow(doc, { type: 'bond', id: bondId(doc, c2, c3) }, { type: 'bond', id: bondId(doc, c3, c4) }),
      arrow(doc, { type: 'bond', id: bondId(doc, c4, o5) }, { type: 'atom', id: o5 })];
    const index = new Map([...doc.atoms.keys()].map((id, k) => [id, k]));
    const st = arrowSteering(doc, ids, index)!;
    expect(st.bonds).toEqual([{ i: index.get(s), j: index.get(c2), kind: 'form' }]);
    expect(st.predicted).toBe(canon('CSCC=C([O-])OC'));
    expect(st.summary).toBe('forms S–C');
  });

  it('SN2: forms C–O and (opt-in) breaks C–Br', () => {
    const doc = createDoc();
    const [o] = put(doc, '[OH-]', 0);
    const [c, br] = put(doc, 'CBr', 3);
    const ids = [arrow(doc, { type: 'atom', id: o }, { type: 'atom', id: c }), arrow(doc, { type: 'bond', id: bondId(doc, c, br) }, { type: 'atom', id: br })];
    const index = new Map([...doc.atoms.keys()].map((id, k) => [id, k]));
    const st = arrowSteering(doc, ids, index)!;
    expect(st.bonds.map((b) => b.kind)).toEqual(['form', 'break']);
    expect(st.predicted).toBe(canon('CO.[Br-]'));
  });

  it('proton transfer: the H to move is found from the change in H counts and chosen nearest its acceptor', async () => {
    const doc = createDoc();
    const [o] = put(doc, '[OH-]', 0);
    const [, , , oh] = put(doc, 'CC(=O)O', 3);
    const ids = [arrow(doc, { type: 'atom', id: o }, { type: 'atom', id: oh, h: true }), arrow(doc, { type: 'atom', id: oh, h: true }, { type: 'atom', id: oh })];
    const index = new Map([...doc.atoms.keys()].map((id, k) => [id, k]));
    const st = arrowSteering(doc, ids, index)!;
    expect(st.summary).toBe('moves H from O to O');
    expect(st.predicted).toBe(canon('O.CC(=O)[O-]'));
    // resolve in 3D: the hydrogen pulled is the acid's O–H hydrogen
    const sys = systemFromMol(embed3D(parseSmiles('[OH-].CC(=O)O'), { seed: 2 }));
    const sim = new Simulation(idle, { numbers: sys.numbers, charge: -1, uhf: 0, solvent: null, etemp: 300, method: 'GFN2-xTB' }, sys.x, sys.mass, sys.covRadius, sys.fragmentOf);
    const rs = addSteering(sim, sys, st, true);
    expect(rs).toHaveLength(2);
    const h = rs[0].i;
    expect(sys.symbols[h]).toBe('H');
    expect(rs[1].i).toBe(h);
    expect(rs[1].releaseBelowOrder).toBe(0.25);
    const d = (p: number, q: number) => Math.hypot(...[0, 1, 2].map((k) => sys.x[3 * p + k] - sys.x[3 * q + k]));
    expect(d(h, index.get(oh)!)).toBeLessThan(1.2);
    expect(steerTarget(st, sys)).toEqual([index.get(o), index.get(oh)]);
  });

  it('the steered Diels–Alder preset starts as an s-cis diene and pulls two bonds that release on formation', () => {
    const p = PRESETS.find((q) => q.id === 'diels-alder-steered')!;
    const sys = buildPreset(p);
    const d = (i: number, j: number) => Math.hypot(...[0, 1, 2].map((k) => sys.x[3 * i + k] - sys.x[3 * j + k]));
    expect(d(0, 3)).toBeLessThan(3.2); // s-cis C1···C4 ≈ 2.9 Å (s-trans ≈ 3.7)
    const st = presetSteering(p)!;
    expect(st.predicted).toBe(canon('C1=CCCCC1'));
    const sim = new Simulation(idle, { numbers: sys.numbers, charge: 0, uhf: 0, solvent: null, etemp: 300, method: 'GFN2-xTB' }, sys.x, sys.mass, sys.covRadius, sys.fragmentOf);
    const rs = addSteering(sim, sys, st);
    expect(rs.map((r) => [r.i, r.j, r.releaseAtOrder, r.k, r.rampFs])).toEqual([[0, 4, 0.5, 161, 500], [3, 5, 0.5, 161, 500]]);
  });
});

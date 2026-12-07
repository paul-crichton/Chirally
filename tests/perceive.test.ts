import { describe, it, expect } from 'vitest';
import { parseSmiles, writeSmiles } from '../src/chem/smiles';
import { embed3D } from '../src/chem/3d/index';
import { perceive, perceivedSmiles } from '../src/sim/perceive';

const canon = (s: string) => writeSmiles(parseSmiles(s));

/** Perceives a SMILES from its 3D connectivity alone, with Wiberg orders `wbo(i, j, order)` and partial charges from formal ones. */
function roundTrip(smiles: string, opts: { uhf?: number; wbo?: (i: number, j: number, order: number) => number; q?: (i: number, el: string, c: number) => number } = {}) {
  const m = embed3D(parseSmiles(smiles), { seed: 3 });
  const x = new Float64Array(3 * m.atoms.length);
  m.atoms.forEach((a, i) => { x[3 * i] = a.x; x[3 * i + 1] = a.y; x[3 * i + 2] = a.z ?? 0; });
  const bonds = m.bonds.map((b) => [b.a, b.b, opts.wbo ? opts.wbo(b.a, b.b, b.order) : b.order === 1.5 ? 1.45 : b.order * 0.95] as [number, number, number]);
  const charges = Float64Array.from(m.atoms, (a, i) => (opts.q ? opts.q(i, a.el, a.charge) : a.charge * 0.7));
  const charge = m.atoms.reduce((s, a) => s + a.charge, 0);
  return perceive({ symbols: m.atoms.map((a) => a.el), x, bonds, charges, charge, uhf: opts.uhf ?? 0 });
}

describe('product perception (bond orders and formal charges from 3D)', () => {
  it.each([
    'C1=CCCCC1', 'CC(=O)OC', 'C=CC(=O)OC', 'c1ccccc1O', 'C#N', 'CC(=O)[O-]', 'C[NH3+]', 'OCC(O)CO', 'CS(=O)(=O)O', '[Cl-].CBr', 'O=C=O', 'CC#CC',
  ])('recovers %s from connectivity and Wiberg orders', (s) => {
    const p = roundTrip(s);
    expect(p.exact).toBe(true);
    expect(perceivedSmiles(p.mol)).toBe(canon(s));
  });

  it('puts the charge of the thiolate–acrylate adduct on oxygen: the enolate', () => {
    // Michael adduct with delocalised Cα–C(O) and C–O⁻ orders, as GFN2 gives them
    const p = roundTrip('CSCC=C([O-])OC', {
      wbo: (_i, _j, o) => (o === 2 ? 1.45 : 1.0),
      q: (_i, el, c) => (c ? -0.75 : el === 'O' ? -0.3 : 0),
    });
    expect(p.charge).toBe(-1);
    expect(perceivedSmiles(p.mol)).toBe(canon('CSCC=C([O-])OC'));
  });

  it('keeps radicals: two methyls as a triplet, and as an unreacted singlet pair', () => {
    expect(perceivedSmiles(roundTrip('[CH3].[CH3]', { uhf: 2 }).mol)).toBe(canon('[CH3].[CH3]'));
    const singlet = roundTrip('[CH3].[CH3]', { uhf: 0 });
    expect(singlet.radicals).toBe(2);
    expect(perceivedSmiles(roundTrip('CO[O]', { uhf: 1 }).mol)).toBe(canon('CO[O]'));
  });

  it('drops the weaker bond of a hydrogen caught between two atoms', () => {
    const m = embed3D(parseSmiles('O.O'), { seed: 1 });
    const x = new Float64Array(3 * m.atoms.length);
    const bonds: [number, number, number][] = m.bonds.map((b) => [b.a, b.b, 0.9]);
    const h = m.atoms.findIndex((a) => a.el === 'H');
    bonds.push([h, 1, 0.3]); // the H of water 0 also bonded weakly to the other oxygen
    const p = perceive({ symbols: m.atoms.map((a) => a.el), x, bonds, charges: new Float64Array(m.atoms.length), charge: 0, uhf: 0 });
    expect(p.dropped).toEqual([[1, h].sort((a, b) => a - b)]);
    expect(perceivedSmiles(p.mol)).toBe(canon('O.O'));
  });
});

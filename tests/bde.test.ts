import { describe, it, expect } from 'vitest';
import { parseSmiles } from '../src/chem/smiles';
import { embed3D } from '../src/chem/3d/index';
import { bondKind, BDE_EXAMPLES } from '../src/sim/bde';

const kinds = (smiles: string) => {
  const m = embed3D(parseSmiles(smiles), { seed: 1 });
  const heavy = m.atoms.map((a, i) => i).filter((i) => m.atoms[i].el !== 'H' && m.bonds.some((b) => (b.a === i || b.b === i) && m.atoms[b.a === i ? b.b : b.a].el === 'H'));
  return heavy.map((i) => bondKind(m, i));
};

describe('X–H bond kinds', () => {
  it('names phenolic, aromatic and alcohol hydrogens', () => {
    expect(kinds('Oc1ccccc1')).toEqual(['O–H (phenolic)', ...Array(5).fill('C–H (aromatic ring)')]);
    expect(kinds('CCO')).toEqual(['C–H (alkyl)', 'C–H (next to O)', 'O–H (alcohol)']);
  });

  it('finds the bis-allylic CH2 of a linoleate model and the allylic one of an oleate model', () => {
    expect(kinds('C=CCC=C')[2]).toBe('C–H (bis-allylic)');
    expect(kinds('CC=CCC')).toEqual(['C–H (allylic)', 'C–H (on a C=C)', 'C–H (on a C=C)', 'C–H (allylic)', 'C–H (alkyl)']);
  });

  it('names benzylic, acid, thiol and hydroperoxide hydrogens', () => {
    expect(kinds('Cc1ccccc1')[0]).toBe('C–H (benzylic)');
    expect(kinds('CC(=O)O')).toEqual(['C–H (next to C=O)', 'O–H (acid)']);
    expect(kinds('CCS')[2]).toBe('S–H (thiol)');
    expect(kinds('COO')[1]).toBe('O–H (hydroperoxide)');
  });

  it('the tocopherol model has a phenolic O–H and its literature anchor', () => {
    const pmc = BDE_EXAMPLES.find((e) => e.id === 'pmc')!;
    expect(kinds(pmc.smiles)[0]).toBe('O–H (phenolic)');
    expect(pmc.lit?.value).toBe(77.1);
  });
});

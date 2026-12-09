// X–H bond strengths: what kind of bond each site is, and literature anchors for the example molecules.
import { Mol } from '../chem/mol';

export interface BdeExample {
  id: string;
  name: string;
  smiles: string;
  /** What it stands for in a formulation. */
  role: string;
  /** Literature bond dissociation enthalpy of its weakest X–H, kcal/mol, with the source. */
  lit?: { value: number; range?: string; text: string };
}

// Values: α-tocopherol 77.1 (Lucarini, Pedulli and Cipollone, J. Org. Chem. 59, 5063, 1994, in benzene);
// 1,4-pentadiene 76.4 (Trenwith, J. Chem. Soc. Faraday Trans. 1 78, 3131, 1982, gas). Phenol: the gas-phase
// values recommended in different reviews run from 87 to 88.7.
export const BDE_EXAMPLES: BdeExample[] = [
  { id: 'phenol', name: 'Phenol', smiles: 'Oc1ccccc1', role: 'reference phenol', lit: { value: 87.5, range: '87–88.7', text: 'gas phase; recommended values differ' } },
  { id: 'pmc', name: 'α-Tocopherol head group (PMC)', smiles: 'Oc1c(C)c(C)c2OC(C)(C)CCc2c1C', role: 'vitamin E without its phytyl tail (2,2,5,7,8-pentamethyl-6-chromanol)', lit: { value: 77.1, text: 'α-tocopherol, in benzene (Lucarini, Pedulli and Cipollone 1994)' } },
  { id: 'bht', name: 'BHT', smiles: 'Oc1c(C(C)(C)C)cc(C)cc1C(C)(C)C', role: 'synthetic antioxidant' },
  { id: 'pentadiene', name: '1,4-Pentadiene', smiles: 'C=CCC=C', role: 'the bis-allylic CH₂ of linoleic acid (unsaturated oils), where rancidity starts', lit: { value: 76.4, text: 'gas phase (Trenwith 1982)' } },
  { id: 'oleate', name: '2-Pentene (oleate model)', smiles: 'CC=CCC', role: 'the allylic CH₂ of oleic acid, for comparison with linoleate' },
];

/** Names the kind of X–H bond at heavy atom `a` of a molecule with explicit hydrogens (Kekulé bond orders). */
export function bondKind(mol: Mol, a: number): string {
  const nbr = (i: number) => mol.bonds.filter((b) => b.a === i || b.b === i).map((b) => ({ j: b.a === i ? b.b : b.a, order: b.order }));
  const el = (i: number) => mol.atoms[i].el;
  const hasDouble = (i: number, to?: (j: number) => boolean) => nbr(i).some((n) => n.order === 2 && (!to || to(n.j)));
  const aromatic = (i: number) => inAromaticRing(mol, i);
  const x = el(a);
  if (x === 'O') {
    const heavy = nbr(a).filter((n) => el(n.j) !== 'H').map((n) => n.j);
    if (heavy.some((j) => el(j) === 'O')) return 'O–H (hydroperoxide)';
    if (heavy.some((j) => el(j) === 'C' && aromatic(j))) return 'O–H (phenolic)';
    if (heavy.some((j) => el(j) === 'C' && hasDouble(j, (k) => el(k) === 'O'))) return 'O–H (acid)';
    if (heavy.some((j) => el(j) === 'C' && hasDouble(j, (k) => el(k) === 'C'))) return 'O–H (enol)';
    return heavy.length ? 'O–H (alcohol)' : 'O–H (water)';
  }
  if (x === 'N') return 'N–H';
  if (x === 'S') return 'S–H (thiol)';
  if (x !== 'C') return `${x}–H`;
  if (aromatic(a)) return 'C–H (aromatic ring)';
  if (hasDouble(a)) return hasDouble(a, (k) => el(k) === 'O') ? 'C–H (aldehyde)' : 'C–H (on a C=C)';
  const heavy = nbr(a).filter((n) => el(n.j) !== 'H').map((n) => n.j);
  const allylic = heavy.filter((j) => el(j) === 'C' && !aromatic(j) && hasDouble(j, (k) => el(k) === 'C')).length;
  const benzylic = heavy.filter((j) => el(j) === 'C' && aromatic(j)).length;
  if (allylic >= 2) return 'C–H (bis-allylic)';
  if (allylic === 1 && benzylic) return 'C–H (allylic and benzylic)';
  if (allylic === 1) return 'C–H (allylic)';
  if (benzylic) return 'C–H (benzylic)';
  if (heavy.some((j) => el(j) === 'O' || el(j) === 'N')) return `C–H (next to ${heavy.some((j) => el(j) === 'O') ? 'O' : 'N'})`;
  if (heavy.some((j) => el(j) === 'C' && hasDouble(j, (k) => el(k) === 'O'))) return 'C–H (next to C=O)';
  return 'C–H (alkyl)';
}

/** In a 6-membered ring whose atoms all carry a double bond inside the ring (a Kekulé aromatic ring). */
function inAromaticRing(mol: Mol, a: number): boolean {
  const adj = new Map<number, number[]>();
  for (const b of mol.bonds) {
    if (mol.atoms[b.a].el === 'H' || mol.atoms[b.b].el === 'H') continue;
    adj.set(b.a, [...(adj.get(b.a) ?? []), b.b]);
    adj.set(b.b, [...(adj.get(b.b) ?? []), b.a]);
  }
  const order = (i: number, j: number) => mol.bonds.find((b) => (b.a === i && b.b === j) || (b.a === j && b.b === i))?.order ?? 0;
  const rings: number[][] = [];
  const walk = (path: number[]) => {
    const last = path[path.length - 1];
    for (const j of adj.get(last) ?? []) {
      if (j === a && path.length === 6) rings.push(path.slice());
      else if (!path.includes(j) && path.length < 6) walk([...path, j]);
    }
  };
  walk([a]);
  return rings.some((ring) => ring.every((i, k) => {
    const prev = ring[(k + ring.length - 1) % ring.length], next = ring[(k + 1) % ring.length];
    return order(i, prev) === 2 || order(i, next) === 2;
  }));
}

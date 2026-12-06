// Ready-made Playground experiments. Atom indices refer to heavy atoms in SMILES order (embed3D keeps
// that order and appends hydrogens). Notes quote the measurements in docs/reaction-playground/m4/RESULTS.md.
import { Solvent } from './engine';

export interface Preset {
  id: string;
  title: string;
  /** Dot-separated SMILES; the first component is fragment A, the second fragment B. */
  smiles: string;
  /** Reactive atom pair [atom in A, atom in B]. */
  pair: [number, number];
  /** Distance (Å) between the reactive atoms when placed. */
  distance: number;
  mode: 'relax' | 'collide';
  /** Launch energy (kcal/mol, centre-of-mass frame) for collide mode. */
  energy: number;
  solvent: Solvent;
  /** Electronic temperature (K): 300, or 1000 for gas-phase anions and low-spin radical couplings (see defaultEtemp). */
  etemp: number;
  /** Optional unpaired-electron override (e.g. 0 = singlet radical pair). */
  uhf?: number;
  /** Optional constant attraction between the reactive pair (kcal/mol/Å). */
  push?: number;
  /** Explicit water molecules on the anion (or pair[0]), added on top of the medium. */
  waters?: number;
  /** Aim at a hydrogen on atom pair[1] instead of the atom itself (hydrogen abstraction). */
  viaH?: boolean;
  /** What the user should expect and why it may mislead. */
  note: string;
}

export const PRESETS: Preset[] = [
  {
    id: 'bh3-nh3', title: 'BH₃ + NH₃ (Lewis adduct)', smiles: 'B.N', pair: [0, 1], distance: 2.8,
    mode: 'relax', energy: 0, solvent: null, etemp: 300,
    note: 'The nitrogen lone pair donates into boron\'s empty orbital, forming a dative B–N bond. Barrierless in reality too.',
  },
  {
    id: 'thiol-acrylate', title: 'Thiolate + methyl acrylate (gas)', smiles: 'C[S-].C=CC(=O)OC', pair: [1, 2], distance: 3.8,
    mode: 'collide', energy: 1, solvent: null, etemp: 300,
    note: 'The thiolate adds to the β-carbon: the cysteine–acrylate step behind skin sensitisation. From this start it added in 5 of 5 test runs (9 of 20 in the wider 20-run ensemble). Too easy: ωB97M-V puts the barrier near 16.5 kcal/mol (experiment ≈ 19–22), GFN2-xTB near 0. Gas-phase anions also leak charge to their partner.',
  },
  {
    id: 'thiol-acrylate-water', title: 'Thiolate + methyl acrylate (water)', smiles: 'C[S-].C=CC(=O)OC', pair: [1, 2], distance: 3.8,
    mode: 'collide', energy: 1, solvent: 'water', etemp: 300,
    note: 'Same reaction in implicit water (ALPB): it still added in 4 of 5 test runs from this start (8 of 20 in the wider ensemble). The enolate adduct holds better than in the gas phase. Still a false positive: the real barrier is high enough that this takes minutes to hours, not picoseconds.',
  },
  {
    id: 'sn2-push', title: 'Cl⁻ + CH₃Br SN2 (push together)', smiles: '[Cl-].CBr', pair: [0, 1], distance: 3.4,
    mode: 'collide', energy: 0, solvent: null, etemp: 1000, push: 11.5,
    note: 'A constant pull drives backside attack and Walden inversion. The outcome is forced: the time it takes reflects the push, not kinetics. Gas-phase hard anion, so the electronic temperature is 1000 K.',
  },
  {
    id: 'methyl-radicals', title: 'CH₃• + CH₃• (try singlet vs triplet)', smiles: '[CH3].[CH3]', pair: [0, 1], distance: 4.5,
    mode: 'collide', energy: 1, solvent: null, etemp: 300, uhf: 0,
    note: 'Radical recombination. As a singlet the bond formed in every test run (5 of 5 here, 20 of 20 in the ensemble); as a triplet in none. Only about a quarter of real radical-pair encounters are singlet.',
  },
  {
    id: 'methyl-o2', title: 'CH₃• + O₂ (try doublet vs quartet)', smiles: '[CH3].O=O', pair: [0, 1], distance: 3.6,
    mode: 'collide', energy: 1, solvent: null, etemp: 1000, uhf: 1,
    note: 'A carbon radical traps oxygen to give a peroxyl radical, CH₃OO•: the step that starts autoxidation of oils. O₂ is a triplet, so the pair is a doublet or a quartet. Only the doublet can form the C–O bond; on the quartet surface the two repel. Barrierless in reality too. The doublet needs a 1000 K electronic temperature for its SCF to converge at long range.',
  },
  {
    id: 'hoo-pentadiene', title: 'HOO• + 1,4-pentadiene (lipid autoxidation)', smiles: '[O]O.C=CCC=C', pair: [0, 4], distance: 2.6,
    mode: 'collide', energy: 3, solvent: null, etemp: 300, viaH: true,
    note: 'The radical pulls off a doubly allylic H, the propagation step of oil rancidity. From this aimed start it happened on its own in 5 of 5 test runs (7–12 of 20 from 5 Å). A false positive: ωB97M-V gives a 15.5 kcal/mol barrier, GFN2-xTB none. Do not use this to rank antioxidants.',
  },
  {
    id: 'ester-hydroxide-water', title: 'OH⁻ + methyl acetate (water)', smiles: '[OH-].CC(=O)OC', pair: [0, 2], distance: 3.2,
    mode: 'collide', energy: 1, solvent: 'water', etemp: 300,
    note: 'Saponification\'s first step. With implicit water the hydroxide adds far too easily (5 of 5 test runs from this start, 11 of 20 in the wider ensemble). Even DFT with implicit water gives only about 3 kcal/mol, against ΔG‡ ≈ 18.8 in reality, because a continuum cannot strip hydroxide\'s water shell. Try the 3-explicit-waters version.',
  },
  {
    id: 'ester-hydroxide-3w', title: 'OH⁻ (3 explicit waters) + methyl acetate', smiles: '[OH-].CC(=O)OC', pair: [0, 2], distance: 3.2,
    mode: 'collide', energy: 1, solvent: 'water', etemp: 300, waters: 3,
    note: 'The same saponification step with three water molecules hydrogen-bonded to the hydroxide, inside implicit water. The hydroxide now has to shed part of its solvation shell to attack, which is what makes the real reaction slow (ΔG‡ ≈ 18.8 kcal/mol). It added in 0 of 5 test runs, against 5 of 5 with implicit water alone. That is the right direction, not a barrier: three waters is a minimal shell, and a longer run could still react.',
  },
  {
    id: 'sn2-water', title: 'OH⁻ + CH₃Cl (water vs gas)', smiles: '[OH-].CCl', pair: [0, 1], distance: 3.2,
    mode: 'collide', energy: 3, solvent: 'water', etemp: 300,
    note: 'In implicit water nothing happens (0 of 5 test runs here, 0 of 20 in the ensemble), as expected: in water this substitution is slow. Switch the medium to gas phase to see substitution and proton-transfer channels compete.',
  },
];

import { parseSmiles } from '../chem/smiles';
import { embed3D } from '../chem/3d/index';
import { PlaygroundSystem, systemFromMol, placeFacing } from './scene';

/** Builds the 3D system for a preset: UFF-embedded fragments, reactive atoms facing at the preset distance. */
export function buildPreset(p: Preset, seed = 7): PlaygroundSystem & { target: [number, number] } {
  const mol = embed3D(parseSmiles(p.smiles), { seed });
  const sys = systemFromMol(mol);
  const a = p.pair[0];
  let b = p.pair[1];
  if (p.viaH) {
    const h = mol.bonds.map((bd) => (bd.a === b ? bd.b : bd.b === b ? bd.a : -1)).find((j) => j >= 0 && sys.symbols[j] === 'H');
    if (h !== undefined) b = h;
  }
  placeFacing(sys, sys.fragmentOf[a], a, sys.fragmentOf[b], b, p.distance);
  return { ...sys, target: [a, b] };
}

// Arrow-driven steering: the bonds a set of curved arrows makes (and, opt-in, breaks) become restraints in the
// simulation, ramped weakly and released as soon as the engine's bond order says the bond has formed.
// Also compares what the arrows predicted with what the simulation produced.
import { Mol } from '../chem/mol';
import { ChemDoc } from '../doc/types';
import { applyArrows } from '../doc/mechanism';
import { docToMol } from '../doc/document';
import { expandAbbreviations } from '../chem/abbreviations';
import { totalH } from '../chem/valence';
import { writeSmiles, suppressHydrogens } from '../chem/smiles';
import { Simulation, PairRestraint } from './core';
import { PlaygroundSystem } from './scene';

/**
 * A bond the arrows make or break, between system atoms i and j. `hOf`: i is not an atom itself but one of the
 * hydrogens on atom hOf (the one nearest j when steering starts), for proton and hydrogen-atom transfers.
 */
export interface SteerBond {
  i: number;
  j: number;
  kind: 'form' | 'break';
  hOf?: number;
}

export interface Steering {
  bonds: SteerBond[];
  /** Canonical SMILES (no stereo) the arrows predict for the molecules involved, or null when unknown. */
  predicted: string | null;
  /** Human-readable, e.g. "forms S–C, breaks C=C π". */
  summary: string;
  /** The arrows' product is not a valid structure (the panel says so; steering still works). */
  invalid?: boolean;
}

/** Pull settings measured in the benchmark: a 500 fs linear ramp at k = 161 kcal/mol/Å² formed every bond tried. */
export const STEER_DEFAULTS = { k: 161, rampFs: 500, formAt: 0.5, breakAt: 0.25 };

/** SMILES without stereo marks, for comparing structures from different sources. */
export function plainSmiles(mol: Mol): string {
  const m = suppressHydrogens(mol);
  m.tetra = [];
  m.dbStereo = [];
  for (const b of m.bonds) if (b.style === 'wedge' || b.style === 'hash' || b.style === 'wavy') b.style = 'plain';
  return writeSmiles(m);
}

/**
 * Bonds made and broken by applying the curved arrows `arrowIds`, as system atom pairs. `docIndex` maps a
 * document atom id to its system atom (heavy atoms; hydrogens are found from the change in H counts).
 */
export function arrowSteering(doc: ChemDoc, arrowIds: number[], docIndex: Map<number, number>): Steering | null {
  if (!arrowIds.length) return null;
  const r = applyArrows(doc, arrowIds);
  if (!r.changed) return null;
  const product = expandAbbreviations(r.product);
  const { mol: drawn } = docToMol(doc, r.reactantAtomIds);
  const reactant = expandAbbreviations(drawn);
  // first heavy atom carrying each id (an expanded label shares its id with the attachment atom)
  const firstIndex = (m: Mol) => {
    const map = new Map<number, number>();
    m.atoms.forEach((a, i) => { if (a.el !== 'H' && !map.has(a.id)) map.set(a.id, i); });
    return map;
  };
  const inP = firstIndex(product), inR = firstIndex(reactant);
  const bonds: SteerBond[] = [];
  const names: string[] = [];
  const sym = (id: number) => doc.atoms.get(id)?.el ?? '?';
  const sys = (id: number) => docIndex.get(id);
  // heavy-atom bonds made and broken
  const key = (a: number, b: number) => (a < b ? `${a}:${b}` : `${b}:${a}`);
  const pairs = (m: Mol) => {
    const s = new Set<string>();
    for (const b of m.bonds) {
      const A = m.atoms[b.a], B = m.atoms[b.b];
      if (A.el !== 'H' && B.el !== 'H') s.add(key(A.id, B.id));
    }
    return s;
  };
  const pp = pairs(product), rp = pairs(reactant);
  for (const k of pp) if (!rp.has(k)) {
    const [a, b] = k.split(':').map(Number);
    const i = sys(a), j = sys(b);
    if (i !== undefined && j !== undefined) { bonds.push({ i, j, kind: 'form' }); names.push(`forms ${sym(a)}–${sym(b)}`); }
  }
  for (const k of rp) if (!pp.has(k)) {
    const [a, b] = k.split(':').map(Number);
    const i = sys(a), j = sys(b);
    if (i !== undefined && j !== undefined) { bonds.push({ i, j, kind: 'break' }); names.push(`breaks ${sym(a)}–${sym(b)}`); }
  }
  // hydrogen transfers: atoms that lost an H give it to atoms that gained one
  const donors: number[] = [], acceptors: number[] = [];
  for (const [id, ri] of inR) {
    const pi = inP.get(id);
    if (pi === undefined || reactant.atoms[ri].abbrev || product.atoms[pi].abbrev) continue;
    const d = totalH(product, pi) - totalH(reactant, ri);
    for (let n = 0; n < Math.abs(d); n++) (d < 0 ? donors : acceptors).push(id);
  }
  for (let n = 0; n < Math.min(donors.length, acceptors.length); n++) {
    const from = sys(donors[n]), to = sys(acceptors[n]);
    if (from === undefined || to === undefined) continue;
    bonds.push({ i: -1, j: to, kind: 'form', hOf: from }, { i: -1, j: from, kind: 'break', hOf: from });
    names.push(`moves H from ${sym(donors[n])} to ${sym(acceptors[n])}`);
  }
  if (!bonds.length) return null;
  let predicted: string | null = null;
  try { predicted = plainSmiles(product); } catch { predicted = null; }
  return { bonds, predicted, summary: names.join(', '), invalid: !r.ok || undefined };
}

/** Which system atom a steer bond acts on now (resolves "a hydrogen of atom X" to the H nearest the partner). */
function resolve(b: SteerBond, sys: PlaygroundSystem, x: Float64Array, taken: Set<number>): number {
  if (b.hOf === undefined) return b.i;
  const d = (p: number, q: number) => Math.hypot(x[3 * p] - x[3 * q], x[3 * p + 1] - x[3 * q + 1], x[3 * p + 2] - x[3 * q + 2]);
  let best = -1, bd = Infinity;
  for (let h = 0; h < sys.symbols.length; h++) {
    if (sys.symbols[h] !== 'H' || taken.has(h)) continue;
    if (d(h, b.hOf) > 1.35 * (sys.covRadius[h] + sys.covRadius[b.hOf])) continue;
    const dist = b.kind === 'form' ? d(h, b.j) : 0;
    if (dist < bd) { bd = dist; best = h; }
  }
  return best;
}

/**
 * Adds the restraints for a steering plan: bonds to form are pulled to their bonded length and released at
 * bond order 0.5; bonds to break (only when `breaks` is set) are pulled apart and released at order 0.25.
 */
export function addSteering(sim: Simulation, sys: PlaygroundSystem, st: Steering, breaks = false, o = STEER_DEFAULTS): PairRestraint[] {
  const out: PairRestraint[] = [];
  const hFor = new Map<number, number>(); // donor atom → the H chosen for its transfer
  const taken = new Set<number>();
  for (const b of st.bonds) {
    if (b.kind === 'break' && !breaks) continue;
    let i = b.hOf !== undefined ? hFor.get(b.hOf) ?? -1 : b.i;
    if (i < 0) {
      i = resolve(b, sys, sim.x, taken);
      if (i < 0) continue;
      if (b.hOf !== undefined) { hFor.set(b.hOf, i); taken.add(i); }
    }
    const rs = sys.covRadius[i] + sys.covRadius[b.j];
    if (b.kind === 'form') out.push(sim.addRestraint({ i, j: b.j, kind: 'pull', k: o.k, rampFs: o.rampFs, target: rs, releaseAtOrder: o.formAt }));
    else out.push(sim.addRestraint({ i, j: b.j, kind: 'pull', k: o.k, rampFs: o.rampFs, target: 2.2 * rs, releaseBelowOrder: o.breakAt }));
  }
  return out;
}

/** The first bond to form between two different molecules: where to aim the collision. */
export function steerTarget(st: Steering, sys: PlaygroundSystem): [number, number] | null {
  for (const b of st.bonds) {
    if (b.kind !== 'form') continue;
    const i = b.hOf ?? b.i;
    if (sys.fragmentOf[i] !== sys.fragmentOf[b.j]) {
      // first fragment's atom first
      return sys.fragmentOf[i] < sys.fragmentOf[b.j] ? [i, b.j] : [b.j, i];
    }
  }
  return null;
}

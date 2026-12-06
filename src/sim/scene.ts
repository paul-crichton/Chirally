// Builds a Playground system from 3D fragments: atomic numbers, masses, radii, fragment membership,
// total charge and spin, and places the fragments either side by side or with chosen atoms facing.
import { Mol } from '../chem/mol';
import { BY_SYMBOL } from '../chem/elements';

export interface PlaygroundSystem {
  symbols: string[];
  numbers: number[];
  x: Float64Array;
  mass: Float64Array;
  covRadius: Float64Array;
  fragmentOf: Int32Array;
  /** Atom indices of each fragment. */
  fragments: number[][];
  charge: number;
  /** Formal charge per atom (from the drawing or SMILES). */
  formalCharge: Int8Array;
  /** Fragments with an odd number of electrons (radicals). */
  radicalFragments: number;
  /** Default number of unpaired electrons: 0 for an even electron count, 1 for odd. */
  defaultUhf: number;
}

/** Atom indices of each connected component of a molecule. */
export function componentsOf(m: Mol): number[][] {
  // built from the bonds: Mol.adj is cached and can predate hydrogens added by embed3D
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
    out.push(comp.sort((a, b) => a - b));
  }
  return out;
}

/** System from a 3D molecule (explicit hydrogens, coordinates in Å). Fragments are its connected components. */
export function systemFromMol(m: Mol): PlaygroundSystem {
  const n = m.atoms.length;
  const symbols = m.atoms.map((a) => a.el);
  const bad = symbols.find((s) => !BY_SYMBOL.has(s));
  if (bad) throw new Error(`"${bad}" is not an element the engine can simulate. Expand abbreviations and generic groups first.`);
  const numbers = symbols.map((s) => BY_SYMBOL.get(s)!.z);
  const x = new Float64Array(3 * n);
  m.atoms.forEach((a, i) => { x[3 * i] = a.x; x[3 * i + 1] = a.y; x[3 * i + 2] = a.z ?? 0; });
  const fragments = componentsOf(m);
  const fragmentOf = new Int32Array(n);
  fragments.forEach((f, k) => f.forEach((i) => (fragmentOf[i] = k)));
  const charge = m.atoms.reduce((s, a) => s + (a.charge || 0), 0);
  let radicalFragments = 0;
  for (const f of fragments) {
    const electrons = f.reduce((s, i) => s + numbers[i] - (m.atoms[i].charge || 0), 0);
    if (electrons % 2) radicalFragments++;
  }
  const total = numbers.reduce((s, z) => s + z, 0) - charge;
  return {
    symbols, numbers, x,
    mass: Float64Array.from(symbols, (s) => BY_SYMBOL.get(s)!.mass),
    covRadius: Float64Array.from(symbols, (s) => BY_SYMBOL.get(s)!.covRadius),
    fragmentOf, fragments, charge, radicalFragments,
    formalCharge: Int8Array.from(m.atoms, (a) => a.charge || 0),
    defaultUhf: total % 2,
  };
}

/** Spin choices offered for a system: [uhf, label][]. */
export function spinChoices(sys: PlaygroundSystem): [number, string][] {
  const odd = sys.defaultUhf === 1;
  const out: [number, string][] = odd ? [[1, 'Doublet']] : [[0, 'Singlet']];
  if (sys.radicalFragments >= 2) out.push(odd ? [3, 'Quartet'] : [2, 'Triplet']);
  return out;
}

type V = [number, number, number];
const sub = (a: V, b: V): V => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a: V, b: V): V => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const scale = (a: V, s: number): V => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a: V, b: V) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a: V, b: V): V => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a: V) => Math.hypot(a[0], a[1], a[2]);
const unit = (a: V): V => { const L = norm(a) || 1; return [a[0] / L, a[1] / L, a[2] / L]; };

function pos(sys: PlaygroundSystem, i: number): V {
  return [sys.x[3 * i], sys.x[3 * i + 1], sys.x[3 * i + 2]];
}

function centre(sys: PlaygroundSystem, idx: number[]): V {
  let c: V = [0, 0, 0], mt = 0;
  for (const i of idx) { c = add(c, scale(pos(sys, i), sys.mass[i])); mt += sys.mass[i]; }
  return scale(c, 1 / mt);
}

/** Rotates the given atoms about `pivot` so that unit vector `from` points along unit vector `to`. */
function rotateAtoms(sys: PlaygroundSystem, idx: number[], pivot: V, from: V, to: V): void {
  const c = dot(from, to);
  let axis = cross(from, to);
  const s = norm(axis);
  if (s < 1e-9) {
    if (c > 0) return;
    axis = unit(cross(from, Math.abs(from[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0])); // 180° about any perpendicular axis
  } else axis = scale(axis, 1 / s);
  const ang = Math.atan2(s, c), ca = Math.cos(ang), sa = Math.sin(ang);
  for (const i of idx) {
    const p = sub(pos(sys, i), pivot);
    const r = add(add(scale(p, ca), scale(cross(axis, p), sa)), scale(axis, dot(axis, p) * (1 - ca)));
    sys.x[3 * i] = pivot[0] + r[0]; sys.x[3 * i + 1] = pivot[1] + r[1]; sys.x[3 * i + 2] = pivot[2] + r[2];
  }
}

const LONE_PAIR_TERMINAL = new Set(['O', 'S', 'Se', 'F', 'Cl', 'Br', 'I']);
/** Angle (degrees) between the bond and the attack direction at a terminal lone-pair atom. */
const LONE_PAIR_ANGLE = 105;

/**
 * Direction in which an atom's free side points: away from its neighbours, or along the plane normal
 * for a planar (sp²) centre, which is where a nucleophile attacks a C=C or C=O carbon.
 */
export function openDirection(sys: PlaygroundSystem, i: number, neighbours: number[]): V {
  const p = pos(sys, i);
  if (!neighbours.length) return [1, 0, 0];
  const vs = neighbours.map((j) => unit(sub(pos(sys, j), p)));
  if (neighbours.length >= 4) {
    // tetrahedral centre: backside attack, opposite the heaviest neighbour (the leaving group in SN2)
    let k = 0;
    neighbours.forEach((j, q) => { if (sys.mass[j] > sys.mass[neighbours[k]]) k = q; });
    return scale(vs[k], -1);
  }
  if (neighbours.length === 1 && LONE_PAIR_TERMINAL.has(sys.symbols[i])) {
    // terminal O/S/halogen (thiolate, alkoxide, peroxyl): the lone pairs or SOMO sit about 105° from the bond,
    // not along it, so approach from the side; tilt towards the side anti to one of the neighbour's substituents
    const j = neighbours[0], b = vs[0];
    const others = geometricNeighbours(sys)[j].filter((k) => k !== i);
    let perp: V = others.length ? scale(sub(pos(sys, others[0]), pos(sys, j)), -1) : (Math.abs(b[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]);
    perp = sub(perp, scale(b, dot(perp, b)));
    if (norm(perp) < 1e-6) perp = cross(b, Math.abs(b[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]);
    const a = (LONE_PAIR_ANGLE * Math.PI) / 180;
    return unit(add(scale(b, Math.cos(a)), scale(unit(perp), Math.sin(a))));
  }
  const sum = vs.reduce((a, v) => add(a, v), [0, 0, 0] as V);
  if (neighbours.length >= 3 && norm(sum) < 0.6) {
    const nrm = unit(cross(vs[0], vs[1]));
    return dot(nrm, sub(p, centre(sys, [...Array(sys.symbols.length).keys()].filter((k) => sys.fragmentOf[k] === sys.fragmentOf[i])))) >= 0 ? nrm : scale(nrm, -1);
  }
  return unit(scale(sum, -1));
}

/** Neighbour lists from distances (used before the engine has given bond orders). */
export function geometricNeighbours(sys: PlaygroundSystem): number[][] {
  const n = sys.symbols.length, nb: number[][] = Array.from({ length: n }, () => []);
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    if (sys.fragmentOf[i] !== sys.fragmentOf[j]) continue;
    const d = norm(sub(pos(sys, i), pos(sys, j)));
    if (d < 1.25 * (sys.covRadius[i] + sys.covRadius[j])) { nb[i].push(j); nb[j].push(i); }
  }
  return nb;
}

/**
 * Places fragment B so that its atom `b` sits `distance` Å from atom `a` of fragment A, on a's open
 * side, with b's own open side facing a. Fragment A stays put.
 */
export function placeFacing(sys: PlaygroundSystem, A: number, a: number, B: number, b: number, distance: number): void {
  const nb = geometricNeighbours(sys);
  const idxB = sys.fragments[B];
  const dA = openDirection(sys, a, nb[a]);
  const dB = openDirection(sys, b, nb[b]);
  rotateAtoms(sys, idxB, pos(sys, b), dB, scale(dA, -1));
  const shift = sub(add(pos(sys, a), scale(dA, distance)), pos(sys, b));
  for (const i of idxB) for (let d = 0; d < 3; d++) sys.x[3 * i + d] += shift[d];
  void A;
}

/** Places every fragment after the first along +x with at least `gap` Å between their closest atoms. */
export function lineUp(sys: PlaygroundSystem, gap: number): void {
  const frags = sys.fragments;
  for (let k = 1; k < frags.length; k++) {
    const placed = frags.slice(0, k).flat();
    const maxX = Math.max(...placed.map((i) => sys.x[3 * i]));
    const minX = Math.min(...frags[k].map((i) => sys.x[3 * i]));
    const cPlaced = centre(sys, placed), cK = centre(sys, frags[k]);
    for (const i of frags[k]) {
      sys.x[3 * i] += maxX - minX + gap;
      sys.x[3 * i + 1] += cPlaced[1] - cK[1];
      sys.x[3 * i + 2] += cPlaced[2] - cK[2];
    }
  }
}

/** Smallest distance between atoms of different fragments. */
export function closestApproach(sys: PlaygroundSystem, x: Float64Array = sys.x): number {
  let best = Infinity;
  const n = sys.symbols.length;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    if (sys.fragmentOf[i] === sys.fragmentOf[j]) continue;
    best = Math.min(best, Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]));
  }
  return best;
}

/** Charge and default unpaired electrons of one fragment on its own (for pre-relaxing it separately). */
export function fragmentSpec(sys: PlaygroundSystem, f: number): { charge: number; uhf: number } {
  const idx = sys.fragments[f];
  const charge = idx.reduce((s, i) => s + sys.formalCharge[i], 0);
  const electrons = idx.reduce((s, i) => s + sys.numbers[i], 0) - charge;
  return { charge, uhf: electrons % 2 };
}

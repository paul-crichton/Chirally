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
  /** For each fragment, the fragment it solvates (explicit waters move with their host), or -1. */
  hostOf: number[];
  /** Fragments with unpaired electrons (radicals, triplet O₂, carbenes). */
  radicalFragments: number;
  /** Unpaired electrons of each fragment on its own (its ground state as drawn: 2 for O₂, 1 for CH₃•). */
  fragmentUnpaired: number[];
  /**
   * Default unpaired electrons for the whole system: low spin (0 or 1) when two or more radicals meet, so
   * they can pair up; otherwise the sum of the fragments' own (so O₂ + ethylene starts as a triplet).
   */
  defaultUhf: number;
}

/** Usual valence of neutral main-group atoms, for counting unpaired electrons from the structure. */
const VALENCE: Record<string, number> = { H: 1, B: 3, C: 4, Si: 4, N: 3, P: 3, O: 2, S: 2, Se: 2, F: 1, Cl: 1, Br: 1, I: 1 };

/**
 * Unpaired electrons on one atom from its valence: usual valence (charge-adjusted) minus the bond orders
 * it uses. 0 when the element is not in the table or the atom is hypervalent.
 */
function atomUnpaired(el: string, charge: number, used: number): number {
  const v0 = VALENCE[el];
  if (v0 === undefined) return 0;
  let v: number;
  if (el === 'C' || el === 'Si') v = 4 - Math.abs(charge);
  else if (el === 'B') v = 3 - charge;
  else if (el === 'H') v = 1 - Math.abs(charge);
  else v = v0 + charge; // N⁺ 4, O⁻ 1, Cl⁻ 0
  return Math.max(0, Math.round(v - used));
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
  const used = new Float64Array(n);
  for (const b of m.bonds) { used[b.a] += b.order; used[b.b] += b.order; }
  const fragmentUnpaired = fragments.map((f) => {
    const electrons = f.reduce((s, i) => s + numbers[i] - (m.atoms[i].charge || 0), 0);
    const u = f.reduce((s, i) => s + (m.atoms[i].radical ?? atomUnpaired(symbols[i], m.atoms[i].charge || 0, used[i])), 0);
    // O₂ is a ground-state triplet however it is drawn (O=O is the usual drawing)
    if (f.length === 2 && f.every((i) => symbols[i] === 'O') && electrons === 16) return 2;
    return u % 2 === electrons % 2 ? u : electrons % 2; // parity must match the electron count
  });
  const radicalFragments = fragmentUnpaired.filter((u) => u > 0).length;
  const total = numbers.reduce((s, z) => s + z, 0) - charge;
  const sumU = fragmentUnpaired.reduce((a, b) => a + b, 0);
  return {
    symbols, numbers, x,
    mass: Float64Array.from(symbols, (s) => BY_SYMBOL.get(s)!.mass),
    covRadius: Float64Array.from(symbols, (s) => BY_SYMBOL.get(s)!.covRadius),
    fragmentOf, fragments, charge, radicalFragments,
    formalCharge: Int8Array.from(m.atoms, (a) => a.charge || 0),
    fragmentUnpaired,
    hostOf: fragments.map(() => -1),
    defaultUhf: radicalFragments >= 2 ? total % 2 : sumU,
  };
}

/** Spin choices offered for a system: [uhf, label][]. */
export function spinChoices(sys: PlaygroundSystem): [number, string][] {
  const NAMES = ['Singlet', 'Doublet', 'Triplet', 'Quartet', 'Quintet', 'Sextet'];
  const max = Math.max(sys.fragmentUnpaired.reduce((a, b) => a + b, 0), sys.defaultUhf);
  const out: [number, string][] = [];
  for (let u = max % 2; u <= max; u += 2) out.push([u, NAMES[u] ?? `${u + 1}-et`]);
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
  const idxB = groupAtoms(sys, B);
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
  return { charge, uhf: sys.fragmentUnpaired[f] };
}

/** Atoms of fragment f together with any explicit waters attached to it. */
export function groupAtoms(sys: PlaygroundSystem, f: number): number[] {
  return sys.fragments.flatMap((atoms, k) => (k === f || sys.hostOf[k] === f ? atoms : []));
}

/** Fragments that move on their own: those that are not waters attached to another fragment. */
export function hostFragments(sys: PlaygroundSystem): number[] {
  return sys.fragments.map((_, k) => k).filter((k) => sys.hostOf[k] < 0);
}

/** The atom explicit waters should solvate: the most negative formal charge, else `fallback`. */
export function solvationSite(sys: PlaygroundSystem, fallback: number | null): number | null {
  let best = -1;
  for (let i = 0; i < sys.symbols.length; i++) if (sys.formalCharge[i] < 0 && (best < 0 || sys.formalCharge[i] < sys.formalCharge[best])) best = i;
  return best >= 0 ? best : fallback;
}

/**
 * Returns a copy of `sys` with `n` water molecules hydrogen-bonded to atom `site` (O···X 2.75 Å, one O–H
 * pointing at X), spread as far apart as possible, away from X's own bonds and at least 75° from the
 * `keepOpen` direction (the attack face). The waters are new fragments attached to the site's fragment.
 */
export function withWaters(sys: PlaygroundSystem, site: number, n: number, keepOpen: V | null): PlaygroundSystem {
  if (n <= 0) return sys;
  const nb = geometricNeighbours(sys)[site];
  const X = pos(sys, site);
  const bondDirs = nb.map((j) => unit(sub(pos(sys, j), X)));
  // candidate directions: a Fibonacci sphere
  const cands: V[] = [];
  const M = 96;
  for (let k = 0; k < M; k++) {
    const z = 1 - (2 * (k + 0.5)) / M, r = Math.sqrt(1 - z * z), phi = k * Math.PI * (3 - Math.sqrt(5));
    cands.push([r * Math.cos(phi), r * Math.sin(phi), z]);
  }
  const others = [...Array(sys.symbols.length).keys()];
  const ok = (u: V) => {
    if (keepOpen && dot(u, unit(keepOpen)) > Math.cos((75 * Math.PI) / 180)) return false;
    if (bondDirs.some((b) => dot(u, b) > Math.cos((60 * Math.PI) / 180))) return false;
    const O = add(X, scale(u, 2.75));
    return others.every((i) => i === site || norm(sub(pos(sys, i), O)) > 2.4);
  };
  const free = cands.filter(ok);
  const chosen: V[] = [];
  while (chosen.length < n && free.length) {
    // farthest-point choice: maximise the smallest angle to the directions already taken (and the bonds)
    const ref = [...chosen, ...bondDirs, ...(keepOpen ? [unit(keepOpen)] : [])];
    let best = 0, bestScore = -Infinity;
    free.forEach((u, k) => {
      const score = ref.length ? -Math.max(...ref.map((r) => dot(u, r))) : 0;
      if (score > bestScore) { bestScore = score; best = k; }
    });
    const u = free.splice(best, 1)[0];
    // waters must also keep clear of each other (O···O ≥ 2.6 Å)
    if (chosen.every((c) => norm(sub(scale(c, 2.75), scale(u, 2.75))) >= 2.6)) chosen.push(u);
  }
  const host = sys.fragmentOf[site];
  const nAdd = 3 * chosen.length, n0 = sys.symbols.length;
  const x = new Float64Array(3 * (n0 + nAdd));
  x.set(sys.x);
  const symbols = [...sys.symbols], numbers = [...sys.numbers], fragments = sys.fragments.map((f) => [...f]);
  const fragmentOf = new Int32Array(n0 + nAdd);
  fragmentOf.set(sys.fragmentOf);
  const hostOf = [...sys.hostOf], fragmentUnpaired = [...sys.fragmentUnpaired];
  const ang = (104.5 * Math.PI) / 180;
  chosen.forEach((u, k) => {
    const O = add(X, scale(u, 2.75));
    const h1 = add(O, scale(u, -0.97)); // donor H points at the solvated atom
    let w = cross(u, Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0]);
    w = unit(w);
    const h2 = add(O, scale(add(scale(u, -Math.cos(ang)), scale(w, Math.sin(ang))), 0.97));
    const base = n0 + 3 * k, f = fragments.length;
    [O, h1, h2].forEach((p, q) => { x[3 * (base + q)] = p[0]; x[3 * (base + q) + 1] = p[1]; x[3 * (base + q) + 2] = p[2]; fragmentOf[base + q] = f; });
    symbols.push('O', 'H', 'H');
    numbers.push(8, 1, 1);
    fragments.push([base, base + 1, base + 2]);
    hostOf.push(host);
    fragmentUnpaired.push(0);
  });
  const extra = (a: Float64Array, v: number[]) => { const out = new Float64Array(a.length + v.length); out.set(a); out.set(v, a.length); return out; };
  const waterMass = [BY_SYMBOL.get('O')!.mass, BY_SYMBOL.get('H')!.mass, BY_SYMBOL.get('H')!.mass];
  const waterR = [BY_SYMBOL.get('O')!.covRadius, BY_SYMBOL.get('H')!.covRadius, BY_SYMBOL.get('H')!.covRadius];
  const fc = new Int8Array(n0 + nAdd);
  fc.set(sys.formalCharge);
  return {
    ...sys, symbols, numbers, x, fragments, fragmentOf, hostOf, fragmentUnpaired, formalCharge: fc,
    mass: extra(sys.mass, chosen.flatMap(() => waterMass)),
    covRadius: extra(sys.covRadius, chosen.flatMap(() => waterR)),
  };
}

/** Per-atom group index for the simulation: explicit waters count as part of the molecule they solvate. */
export function groupOf(sys: PlaygroundSystem): Int32Array {
  return Int32Array.from(sys.fragmentOf, (f) => (sys.hostOf[f] >= 0 ? sys.hostOf[f] : f));
}

/** Deep copy (positions and per-atom arrays), so a scene can be rebuilt from its starting system. */
export function cloneSystem(sys: PlaygroundSystem): PlaygroundSystem {
  return {
    ...sys, symbols: [...sys.symbols], numbers: [...sys.numbers], x: Float64Array.from(sys.x), mass: Float64Array.from(sys.mass),
    covRadius: Float64Array.from(sys.covRadius), fragmentOf: Int32Array.from(sys.fragmentOf), fragments: sys.fragments.map((f) => [...f]),
    formalCharge: Int8Array.from(sys.formalCharge), hostOf: [...sys.hostOf], fragmentUnpaired: [...sys.fragmentUnpaired],
  };
}

/**
 * `sys` plus `n` explicit waters on the anion (else the first reactive atom), keeping the attack face open
 * when that atom is reactive. Returns null when there is nowhere to put them.
 */
export function solvate(sys: PlaygroundSystem, n: number, target: [number, number] | null): PlaygroundSystem | null {
  if (n <= 0) return sys;
  const site = solvationSite(sys, target?.[0] ?? null);
  if (site === null) return null;
  const keepOpen = target && target.includes(site) ? openDirection(sys, site, geometricNeighbours(sys)[site]) : null;
  return withWaters(sys, site, n, keepOpen);
}

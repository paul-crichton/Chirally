// Turns a simulation frame back into a chemical structure: which atoms are bonded (from the live bonds),
// integer bond orders, formal charges and radicals, with the total charge and unpaired electrons of the run
// as constraints (an xyz2mol-style assignment guided by the engine's Wiberg bond orders and partial charges).
//
// Each atom chooses a state (formal charge c, unpaired electrons r) that fits its valence for the bond
// orders it carries. Among all assignments meeting the constraints, the one with the lowest cost wins:
//   Σ bonds (order − Wiberg order)²                         bond orders close to the engine's
// + Σ atoms 1.5|c| − 1.5·c·q + 0.3·c·(χ − 2.5)              charges where the engine puts them, on electronegative atoms
// + Σ atoms radical cost                                   few radicals
// Bond orders are enumerated per conjugated block; the charge and radical totals are combined across blocks
// by dynamic programming, so the search stays small for the molecules the Playground handles.
import { Mol } from '../chem/mol';
import { chargedValences } from '../chem/valence';
import { BY_SYMBOL } from '../chem/elements';
import { writeSmiles, suppressHydrogens } from '../chem/smiles';

export interface PerceiveInput {
  symbols: string[];
  /** Coordinates (Å), 3 per atom. */
  x: Float64Array;
  /** Bonded pairs with the engine's Wiberg order (i < j not required). */
  bonds: [number, number, number][];
  /** Partial charge per atom (e). */
  charges: Float64Array;
  /** Total charge of the system. */
  charge: number;
  /** Unpaired electrons of the run (0 singlet, 1 doublet, …). */
  uhf: number;
}

export interface Perceived {
  /** All atoms (hydrogens explicit), in system order, with 3D coordinates. */
  mol: Mol;
  /** Total formal charge and radicals that were assigned. */
  charge: number;
  radicals: number;
  /** False when no assignment met the charge/spin constraints and the closest one was used. */
  exact: boolean;
  /** Bonds dropped because an atom had more partners than its valence allows (mid-transfer H, …). */
  dropped: [number, number][];
}

const CHARGES = [-1, 0, 1];
const MAX_LEAVES = 20000;

interface AtomState { c: number; r: number; cost: number }

function chi(el: string): number {
  return BY_SYMBOL.get(el)?.en || 2.5;
}

/** Valences an atom may have for a formal charge; hypervalent S/P/halogen states are allowed but cost more. */
function valences(el: string, c: number): number[] {
  return chargedValences(el, c);
}

function maxValence(el: string): number {
  let m = 0;
  for (const c of CHARGES) for (const v of valences(el, c)) m = Math.max(m, v);
  return m;
}

/** Possible states of an atom carrying bond-order sum B, with their costs. */
function atomStates(el: string, B: number, q: number): AtomState[] {
  const out: AtomState[] = [];
  const base = valences(el, 0);
  for (const c of CHARGES) {
    const vs = valences(el, c);
    vs.forEach((v, k) => {
      const r = v - B;
      if (r < 0 || r > 2) return;
      // expanded valences (S 4/6, P 5) only when needed; the first listed valence is the usual one
      const hyper = k > 0 && v > (base[0] ?? v) ? 0.8 * k : 0;
      const qc = Math.max(-1, Math.min(1, q));
      const cost = 1.5 * Math.abs(c) - 1.5 * c * qc + 0.3 * c * (chi(el) - 2.5) + (r === 1 ? 1 : r === 2 ? 2.5 : 0) + hyper;
      out.push({ c, r, cost });
    });
  }
  // an atom no valence fits (unknown element or impossible bond count): keep it neutral at a high cost
  if (!out.length) out.push({ c: 0, r: 0, cost: 50 });
  return out;
}

const CMIN = -6, CMAX = 6, RMAX = 8;
const NC = CMAX - CMIN + 1, NR = RMAX + 1;
type Table = Float64Array; // cost per (c, r), Infinity when unreachable
const tIndex = (c: number, r: number) => (c - CMIN) * NR + r;
const emptyTable = () => new Float64Array(NC * NR).fill(Infinity);

/** Min-plus combination of per-atom state lists into a (Σc, Σr) table, with back-pointers. */
function combineAtoms(lists: AtomState[][]): { table: Table; pick: (c: number, r: number) => AtomState[] } {
  const layers: Table[] = [];
  let t = emptyTable();
  t[tIndex(0, 0)] = 0;
  layers.push(t);
  for (const states of lists) {
    const nt = emptyTable();
    for (let c = CMIN; c <= CMAX; c++)
      for (let r = 0; r <= RMAX; r++) {
        const v = t[tIndex(c, r)];
        if (v === Infinity) continue;
        for (const s of states) {
          const c2 = c + s.c, r2 = r + s.r;
          if (c2 < CMIN || c2 > CMAX || r2 > RMAX) continue;
          const k = tIndex(c2, r2);
          if (v + s.cost < nt[k]) nt[k] = v + s.cost;
        }
      }
    t = nt;
    layers.push(t);
  }
  const pick = (c: number, r: number): AtomState[] => {
    const res: AtomState[] = [];
    for (let k = lists.length - 1; k >= 0; k--) {
      const prev = layers[k];
      const want = layers[k + 1][tIndex(c, r)];
      const s = lists[k].find((st) => {
        const c0 = c - st.c, r0 = r - st.r;
        if (c0 < CMIN || c0 > CMAX || r0 < 0) return false;
        return Math.abs(prev[tIndex(c0, r0)] + st.cost - want) < 1e-9;
      })!;
      res.unshift(s);
      c -= s.c;
      r -= s.r;
    }
    return res;
  };
  return { table: t, pick };
}

interface BlockSolution { cost: number; orders: number[]; states: AtomState[] }

export function perceive(inp: PerceiveInput): Perceived {
  const n = inp.symbols.length;
  const el = inp.symbols;
  // 1. connectivity: drop the weakest bonds of atoms with more partners than any valence allows
  const sorted = inp.bonds.map(([i, j, w]) => [Math.min(i, j), Math.max(i, j), w] as [number, number, number]).sort((a, b) => b[2] - a[2]);
  const degree = new Int32Array(n);
  const kept: [number, number, number][] = [];
  const dropped: [number, number][] = [];
  for (const b of sorted) {
    if (degree[b[0]] >= maxValence(el[b[0]]) || degree[b[1]] >= maxValence(el[b[1]])) { dropped.push([b[0], b[1]]); continue; }
    degree[b[0]]++;
    degree[b[1]]++;
    kept.push(b);
  }
  // 2. bonds that can be multiple: both atoms have room above single bonds
  const room = Int32Array.from({ length: n }, (_, i) => maxValence(el[i]) - degree[i]);
  const variable = kept.map((b) => room[b[0]] > 0 && room[b[1]] > 0 && el[b[0]] !== 'H' && el[b[1]] !== 'H');
  // blocks: connected components of the variable bonds; every other atom is a block of its own
  const parent = Int32Array.from({ length: n }, (_, i) => i);
  const find = (i: number): number => { while (parent[i] !== i) i = parent[i] = parent[parent[i]]; return i; };
  kept.forEach((b, k) => { if (variable[k]) parent[find(b[0])] = find(b[1]); });
  const blockAtoms = new Map<number, number[]>();
  for (let i = 0; i < n; i++) {
    const r = find(i);
    if (!blockAtoms.has(r)) blockAtoms.set(r, []);
    blockAtoms.get(r)!.push(i);
  }
  const blockBonds = new Map<number, number[]>();
  kept.forEach((b, k) => {
    if (!variable[k]) return;
    const r = find(b[0]);
    if (!blockBonds.has(r)) blockBonds.set(r, []);
    blockBonds.get(r)!.push(k);
  });
  const orders = kept.map(() => 1);
  const baseB = new Float64Array(n);
  for (const b of kept) { baseB[b[0]] += 1; baseB[b[1]] += 1; }
  const maxV = Float64Array.from({ length: n }, (_, i) => maxValence(el[i]));

  // 3. per block: enumerate bond orders, keep the best assignment for each (Σc, Σr)
  const blocks: { atoms: number[]; bonds: number[]; best: Map<number, BlockSolution> }[] = [];
  for (const [root, atoms] of blockAtoms) {
    const bonds = blockBonds.get(root) ?? [];
    const best = new Map<number, BlockSolution>();
    const B = new Float64Array(n);
    for (const a of atoms) B[a] = baseB[a];
    const cur = bonds.map(() => 1);
    let leaves = 0;
    const evaluate = () => {
      leaves++;
      let bondCost = 0;
      bonds.forEach((k, t) => (bondCost += (cur[t] - kept[k][2]) ** 2));
      const lists = atoms.map((a) => atomStates(el[a], B[a], inp.charges[a] ?? 0));
      const { table, pick } = combineAtoms(lists);
      for (let c = CMIN; c <= CMAX; c++)
        for (let r = 0; r <= RMAX; r++) {
          const v = table[tIndex(c, r)];
          if (v === Infinity) continue;
          const key = tIndex(c, r);
          const prev = best.get(key);
          if (!prev || v + bondCost < prev.cost) best.set(key, { cost: v + bondCost, orders: cur.slice(), states: pick(c, r) });
        }
    };
    // try orders nearest the Wiberg order first, so the leaf cap cuts the unlikely ones
    const choices = bonds.map((k) => [1, 2, 3].sort((p, q) => Math.abs(p - kept[k][2]) - Math.abs(q - kept[k][2])));
    const dfs = (t: number) => {
      if (leaves >= MAX_LEAVES) return;
      if (t === bonds.length) { evaluate(); return; }
      const [i, j] = kept[bonds[t]];
      for (const o of choices[t]) {
        const extra = o - 1;
        if (B[i] + extra > maxV[i] || B[j] + extra > maxV[j]) continue;
        B[i] += extra; B[j] += extra; cur[t] = o;
        dfs(t + 1);
        B[i] -= extra; B[j] -= extra; cur[t] = 1;
      }
    };
    dfs(0);
    blocks.push({ atoms, bonds, best });
  }

  // 4. combine blocks to meet the total charge and spin (extra radical pairs allowed at a cost)
  let table = emptyTable();
  table[tIndex(0, 0)] = 0;
  const back: { table: Table; choice: Map<number, [number, number]> }[] = [];
  for (const blk of blocks) {
    const nt = emptyTable();
    const choice = new Map<number, [number, number]>();
    for (let c = CMIN; c <= CMAX; c++)
      for (let r = 0; r <= RMAX; r++) {
        const v = table[tIndex(c, r)];
        if (v === Infinity) continue;
        for (const [key, sol] of blk.best) {
          const bc = Math.floor(key / NR) + CMIN, br = key % NR;
          const c2 = c + bc, r2 = r + br;
          if (c2 < CMIN || c2 > CMAX || r2 > RMAX) continue;
          const k2 = tIndex(c2, r2);
          if (v + sol.cost < nt[k2]) { nt[k2] = v + sol.cost; choice.set(k2, [tIndex(c, r), key]); }
        }
      }
    back.push({ table: nt, choice });
    table = nt;
  }
  const target = Math.max(CMIN, Math.min(CMAX, inp.charge));
  let endKey = -1, endCost = Infinity, exact = true;
  for (let r = inp.uhf; r <= RMAX; r += 2) {
    const v = table[tIndex(target, r)] + 0.5 * ((r - inp.uhf) / 2); // a broken-symmetry radical pair beats an invented ion pair
    if (v < endCost) { endCost = v; endKey = tIndex(target, r); }
  }
  if (endKey < 0 || endCost === Infinity) {
    // nothing meets the constraints: take the cheapest assignment overall
    exact = false;
    for (let k = 0; k < table.length; k++) if (table[k] < endCost) { endCost = table[k]; endKey = k; }
  }
  const charge = new Int32Array(n), radical = new Int32Array(n);
  let key = endKey;
  for (let b = blocks.length - 1; b >= 0; b--) {
    const [prevKey, blkKey] = back[b].choice.get(key)!;
    const sol = blocks[b].best.get(blkKey)!;
    blocks[b].bonds.forEach((k, t) => (orders[k] = sol.orders[t]));
    blocks[b].atoms.forEach((a, t) => { charge[a] = sol.states[t].c; radical[a] = sol.states[t].r; });
    key = prevKey;
  }

  const mol = new Mol();
  for (let i = 0; i < n; i++) {
    // id = atom index, so the heavy-atom copy can be mapped back
    const a: Parameters<Mol['addAtom']>[0] = { id: i, el: el[i], x: inp.x[3 * i], y: inp.x[3 * i + 1], z: inp.x[3 * i + 2], charge: charge[i], hCount: 0 };
    if (radical[i]) a.radical = radical[i];
    mol.addAtom(a);
  }
  kept.forEach((b, k) => mol.addBond(b[0], b[1], orders[k]));
  return {
    mol,
    charge: charge.reduce((s, c) => s + c, 0),
    radicals: radical.reduce((s, r) => s + r, 0),
    exact,
    dropped,
  };
}

/** Hydrogen-suppressed copy (heavy atoms carry their H counts), ready for SMILES or drawing. Atom ids stay the perceived atom indices. */
export function heavyAtomMol(mol: Mol): Mol {
  // every atom was built with hCount 0, so suppressing the explicit H leaves exactly the H that were bonded
  return suppressHydrogens(mol);
}

/** Canonical SMILES of a perceived structure (dot-separated components). */
export function perceivedSmiles(mol: Mol): string {
  return writeSmiles(heavyAtomMol(mol));
}

export interface FrameProduct {
  /** Perceived structure of everything except intact explicit waters (H explicit, 3D coordinates). */
  mol: Mol;
  /** System atom index of each atom of `mol`. */
  index: number[];
  smiles: string;
  /** Explicit waters still intact (left out of the product). */
  spectatorWaters: number;
  exact: boolean;
}

/**
 * The structure in one frame: atoms bonded by `bonds` (the live solid bonds), with charges and radicals
 * assigned under the run's total charge and spin. Explicit waters that are still plain H₂O are left out.
 */
export function frameProduct(
  sys: { symbols: string[]; fragments: number[][]; hostOf: number[]; charge: number },
  x: Float64Array, bonds: [number, number, number][], charges: Float64Array, uhf: number,
): FrameProduct {
  const n = sys.symbols.length;
  const nbrs: number[][] = Array.from({ length: n }, () => []);
  for (const [i, j] of bonds) { nbrs[i].push(j); nbrs[j].push(i); }
  const skip = new Set<number>();
  sys.fragments.forEach((f, k) => {
    if (sys.hostOf[k] < 0 || f.length !== 3) return;
    const o = f.find((i) => sys.symbols[i] === 'O');
    if (o === undefined) return;
    const intact = f.every((i) => (i === o ? nbrs[i].length === 2 && nbrs[i].every((j) => f.includes(j)) : nbrs[i].length === 1 && nbrs[i][0] === o));
    if (intact) f.forEach((i) => skip.add(i));
  });
  const index: number[] = [];
  const pos = new Int32Array(n).fill(-1);
  for (let i = 0; i < n; i++) if (!skip.has(i)) { pos[i] = index.length; index.push(i); }
  const sx = new Float64Array(3 * index.length);
  index.forEach((i, k) => { for (let d = 0; d < 3; d++) sx[3 * k + d] = x[3 * i + d]; });
  const p = perceive({
    symbols: index.map((i) => sys.symbols[i]),
    x: sx,
    bonds: bonds.filter(([i, j]) => pos[i] >= 0 && pos[j] >= 0).map(([i, j, w]) => [pos[i], pos[j], w]),
    charges: Float64Array.from(index, (i) => charges[i] ?? 0),
    charge: sys.charge,
    uhf,
  });
  return { mol: p.mol, index, smiles: perceivedSmiles(p.mol), spectatorWaters: skip.size / 3, exact: p.exact };
}

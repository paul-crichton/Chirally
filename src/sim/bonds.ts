// Live bonds and charges from the engine's Wiberg bond orders and partial charges.
// A bond is drawn only when the electrons (bond order) and the geometry (distance) agree; hysteresis
// keeps bonds from flickering when an order hovers near a threshold.

export type BondStyle = 'single' | 'aromatic' | 'double' | 'triple' | 'partial';

export interface LiveBond {
  i: number;
  j: number;
  order: number;
  style: BondStyle;
}

export interface Perception {
  bonds: LiveBond[];
  /** Fragment index per atom, from solid (non-partial) bonds. */
  fragmentOf: Int32Array;
  /** Net partial charge of each fragment. */
  fragmentCharge: number[];
}

/** Thresholds (bond order; distance as a multiple of the sum of covalent radii). */
export const BOND_RULES = {
  // dative bonds (B–N in BH₃·NH₃) have Wiberg orders near 0.6, so "solid" starts at 0.55;
  // bonds caught mid-reaction sit around 0.3–0.5 and are drawn dashed
  solidOn: 0.55,
  solidOff: 0.45,
  partialOn: 0.25,
  partialOff: 0.18,
  aromatic: 1.3,
  double: 1.55,
  triple: 2.5,
  solidDist: 1.3,
  partialDist: 1.55,
};

export class BondPerceiver {
  private solid = new Set<number>();
  private partial = new Set<number>();

  constructor(private n: number, private covRadius: Float64Array) {}

  private key(i: number, j: number): number {
    return i * this.n + j;
  }

  update(x: Float64Array, wbo: [number, number, number][], charges: Float64Array): Perception {
    const R = BOND_RULES;
    const bonds: LiveBond[] = [];
    const nextSolid = new Set<number>(), nextPartial = new Set<number>();
    for (const [i, j, order] of wbo) {
      const k = this.key(i, j);
      const d = Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
      const rs = this.covRadius[i] + this.covRadius[j];
      const wasSolid = this.solid.has(k), wasPartial = this.partial.has(k);
      const solidOk = order >= (wasSolid ? R.solidOff : R.solidOn) && d < R.solidDist * rs * (wasSolid ? 1.1 : 1);
      if (solidOk) {
        nextSolid.add(k);
        const style: BondStyle = order >= R.triple ? 'triple' : order >= R.double ? 'double' : order >= R.aromatic ? 'aromatic' : 'single';
        bonds.push({ i, j, order, style });
        continue;
      }
      const partialOk = order >= (wasPartial || wasSolid ? R.partialOff : R.partialOn) && d < R.partialDist * rs;
      if (partialOk) {
        nextPartial.add(k);
        bonds.push({ i, j, order, style: 'partial' });
      }
    }
    this.solid = nextSolid;
    this.partial = nextPartial;

    const parent = Int32Array.from({ length: this.n }, (_, i) => i);
    const find = (i: number): number => {
      while (parent[i] !== i) i = parent[i] = parent[parent[i]];
      return i;
    };
    for (const b of bonds) if (b.style !== 'partial') parent[find(b.i)] = find(b.j);
    const fragmentOf = new Int32Array(this.n);
    const ids = new Map<number, number>();
    const fragmentCharge: number[] = [];
    for (let i = 0; i < this.n; i++) {
      const root = find(i);
      if (!ids.has(root)) { ids.set(root, ids.size); fragmentCharge.push(0); }
      const f = ids.get(root)!;
      fragmentOf[i] = f;
      fragmentCharge[f] += charges[i] ?? 0;
    }
    return { bonds, fragmentOf, fragmentCharge };
  }
}

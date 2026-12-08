// End points for an energy profile (NEB): the product in the same atom order as the reactant, rigidly
// aligned onto it (Kabsch), with equivalent hydrogens on each atom renumbered to sit nearest their
// reactant counterparts. Without this a methyl group that turned by 120° during the run would make the
// path swap hydrogens through each other.
import { PlaygroundSystem } from './scene';

/** Rigidly moves `mobile` onto `ref` (flat xyz arrays, same atom order), minimising the weighted RMSD. No reflection. */
export function kabsch(mobile: Float64Array, ref: Float64Array, weights?: ArrayLike<number>): Float64Array {
  const n = ref.length / 3;
  const w = Array.from({ length: n }, (_, i) => (weights ? weights[i] : 1));
  const wt = w.reduce((a, b) => a + b, 0);
  const cm = [0, 0, 0], cr = [0, 0, 0];
  for (let i = 0; i < n; i++) for (let d = 0; d < 3; d++) { cm[d] += (w[i] * mobile[3 * i + d]) / wt; cr[d] += (w[i] * ref[3 * i + d]) / wt; }
  // covariance H = Σ w (m - cm)(r - cr)ᵀ
  const H = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < n; i++) for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) {
    H[a][b] += w[i] * (mobile[3 * i + a] - cm[a]) * (ref[3 * i + b] - cr[b]);
  }
  const R = optimalRotation(H);
  const out = new Float64Array(mobile.length);
  for (let i = 0; i < n; i++) {
    const p = [mobile[3 * i] - cm[0], mobile[3 * i + 1] - cm[1], mobile[3 * i + 2] - cm[2]];
    for (let a = 0; a < 3; a++) out[3 * i + a] = R[a][0] * p[0] + R[a][1] * p[1] + R[a][2] * p[2] + cr[a];
  }
  return out;
}

/**
 * Rotation maximising tr(R H) via Horn's quaternion method: the eigenvector of the largest eigenvalue of the
 * symmetric 4×4 matrix built from H (Jacobi iterations; always a proper rotation).
 */
function optimalRotation(H: number[][]): number[][] {
  const [[Sxx, Sxy, Sxz], [Syx, Syy, Syz], [Szx, Szy, Szz]] = H;
  const N = [
    [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
    [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
    [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
    [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
  ];
  const { values, vectors } = jacobi4(N);
  let k = 0;
  for (let i = 1; i < 4; i++) if (values[i] > values[k]) k = i;
  const [q0, q1, q2, q3] = vectors.map((row) => row[k]);
  return [
    [q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
    [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
    [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3],
  ];
}

function jacobi4(A0: number[][]): { values: number[]; vectors: number[][] } {
  const A = A0.map((r) => r.slice());
  const V = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 50; sweep++) {
    let off = 0;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) off += A[p][q] * A[p][q];
    if (off < 1e-22) break;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) {
      if (Math.abs(A[p][q]) < 1e-300) continue;
      const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
      const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 4; k++) {
        const akp = A[k][p], akq = A[k][q];
        A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq;
      }
      for (let k = 0; k < 4; k++) {
        const apk = A[p][k], aqk = A[q][k];
        A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk;
      }
      for (let k = 0; k < 4; k++) {
        const vkp = V[k][p], vkq = V[k][q];
        V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq;
      }
    }
  }
  return { values: [A[0][0], A[1][1], A[2][2], A[3][3]], vectors: V };
}

function dist(x: Float64Array, i: number, y: Float64Array, j: number): number {
  return Math.hypot(x[3 * i] - y[3 * j], x[3 * i + 1] - y[3 * j + 1], x[3 * i + 2] - y[3 * j + 2]);
}

/** Hydrogens bonded to each heavy atom (by distance) in geometry x. */
function hydrogensOf(sys: PlaygroundSystem, x: Float64Array): Map<number, number[]> {
  const out = new Map<number, number[]>();
  const n = sys.symbols.length;
  for (let h = 0; h < n; h++) {
    if (sys.symbols[h] !== 'H') continue;
    let best = -1, bd = Infinity;
    for (let a = 0; a < n; a++) {
      if (a === h || sys.symbols[a] === 'H') continue;
      const d = dist(x, h, x, a);
      if (d < 1.3 * (sys.covRadius[h] + sys.covRadius[a]) && d < bd) { bd = d; best = a; }
    }
    if (best >= 0) out.set(best, [...(out.get(best) ?? []), h]);
  }
  return out;
}

function permutations(a: number[]): number[][] {
  if (a.length <= 1) return [a.slice()];
  return a.flatMap((v, i) => permutations([...a.slice(0, i), ...a.slice(i + 1)]).map((p) => [v, ...p]));
}

/**
 * Product geometry ready for a path from `reactant`: aligned onto it and, for every heavy atom carrying the
 * same hydrogens in both structures, those hydrogens renumbered to match the reactant as closely as
 * possible. Hydrogens that moved to another atom (a real transfer) are left alone.
 * Returns the new product coordinates and how many hydrogens were renumbered.
 */
export function pathEndpoints(sys: PlaygroundSystem, reactant: Float64Array, product: Float64Array): { product: Float64Array; swapped: number } {
  const mass = sys.mass;
  let P = kabsch(product, reactant, mass);
  let swapped = 0;
  for (let pass = 0; pass < 2; pass++) {
    const hR = hydrogensOf(sys, reactant), hP = hydrogensOf(sys, P);
    const next = Float64Array.from(P);
    let changed = 0;
    for (const [atom, hs] of hR) {
      const hp = hP.get(atom);
      if (!hp || hs.length < 2 || hp.length !== hs.length || !hs.every((h) => hp.includes(h))) continue;
      // positions in P assigned to the reactant's hydrogens hs[k] → best permutation
      let best = hs, bestCost = Infinity;
      for (const perm of permutations(hs)) {
        let c = 0;
        perm.forEach((src, k) => { c += dist(P, src, reactant, hs[k]) ** 2; });
        if (c < bestCost - 1e-9) { bestCost = c; best = perm; }
      }
      best.forEach((src, k) => {
        if (src !== hs[k]) changed++;
        for (let d = 0; d < 3; d++) next[3 * hs[k] + d] = P[3 * src + d];
      });
    }
    if (!changed) break;
    swapped += changed;
    P = kabsch(next, reactant, mass);
  }
  return { product: P, swapped };
}

/** Largest distance any atom travels between the two (aligned) end points, in Å. */
export function maxDisplacement(a: Float64Array, b: Float64Array): number {
  let m = 0;
  for (let i = 0; i < a.length / 3; i++) m = Math.max(m, dist(a, i, b, i));
  return m;
}

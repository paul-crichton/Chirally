// Throwaway demo: shows that the Chirally TS UFF has a fixed topology (no bond breaking/forming)
// and a non-bonded pair list frozen at construction. Imports repository sources read-only.
import { parseSmiles } from '/home/user/Chemwrite/src/chem/smiles';
import { embed3D, UFF, coordsOf, optimizeGeometry } from '/home/user/Chemwrite/src/chem/3d/index';
import { element } from '/home/user/Chemwrite/src/chem/elements';
import { writeFileSync } from 'node:fs';

const OUT = process.argv[2] ?? '.';
const CONV = 4.184e-4; // kcal/mol/Å/amu -> Å/fs²
const out: any = {};

// 1) Ethane C–C stretch: UFF harmonic energy vs separation (all other coordinates frozen)
{
  const m = embed3D(parseSmiles('CC'), { seed: 1 });
  optimizeGeometry(m);
  const ff = new UFF(m);
  const x0 = coordsOf(m);
  const c1 = 0, c2 = 1; // heavy atoms first
  const hOn2 = m.bonds.filter((b) => (b.a === c2 || b.b === c2) && (b.a !== c1 && b.b !== c1)).map((b) => (b.a === c2 ? b.b : b.a));
  const d = [x0[3] - x0[0], x0[4] - x0[1], x0[5] - x0[2]];
  const r0 = Math.hypot(...d);
  const u = d.map((v) => v / r0);
  const e0 = ff.energy(x0);
  const scan: { r: number; dE_kcal: number }[] = [];
  for (const r of [r0, 1.8, 2.0, 2.5, 3.0, 4.0, 5.0]) {
    const x = Float64Array.from(x0);
    const shift = r - r0;
    for (const a of [c2, ...hOn2]) for (let k = 0; k < 3; k++) x[3 * a + k] += shift * u[k];
    scan.push({ r: +r.toFixed(3), dE_kcal: +(ff.energy(x) - e0).toFixed(1) });
  }
  out.ethane_CC_stretch = { note: 'rigid CH3 pulled along C-C axis; experimental ethane C-C BDE is ~90 kcal/mol (a Morse/reactive potential would plateau there)', scan };
}

// helper: MD of butadiene + ethylene with ethylene launched at the diene
function collide(startGap: number, ekinRel: number, label: string, steps = 4000, dt = 0.25) {
  const m = embed3D(parseSmiles('C=CC=C.C=C'), { seed: 1 });
  optimizeGeometry(m);
  const comps = m.components().sort((a, b) => b.length - a.length);
  const [diene, ene] = comps;
  const n = m.atoms.length;
  // move ethylene so that its centroid is `startGap` Å from the diene centroid along +y
  const cen = (idx: number[]) => [0, 1, 2].map((k) => idx.reduce((s, i) => s + [m.atoms[i].x, m.atoms[i].y, m.atoms[i].z!][k], 0) / idx.length);
  const cd = cen(diene), ce = cen(ene);
  for (const i of ene) { m.atoms[i].x += cd[0] - ce[0]; m.atoms[i].y += cd[1] - ce[1] + startGap; m.atoms[i].z! += cd[2] - ce[2]; }
  const ff = new UFF(m); // non-bonded list built HERE from current distances (12 Å cutoff)
  const enes = new Set(ene);
  const nInter = (ff as any).vI ? Array.from((ff as any).vI as Int32Array).filter((a, t) => enes.has(a) !== enes.has((ff as any).vJ[t])).length : -1;
  const x = coordsOf(m);
  const mass = m.atoms.map((a) => element(a.el)!.mass);
  const v = new Float64Array(3 * n);
  const Mene = ene.reduce((s, i) => s + mass[i], 0), Mdi = diene.reduce((s, i) => s + mass[i], 0);
  const mu = (Mene * Mdi) / (Mene + Mdi);
  const vrel = Math.sqrt((2 * ekinRel * CONV) / mu); // Å/fs, ekin in kcal/mol
  for (const i of ene) v[3 * i + 1] = (-vrel * Mdi) / (Mene + Mdi);
  for (const i of diene) v[3 * i + 1] = (vrel * Mene) / (Mene + Mdi);
  const g = new Float64Array(3 * n);
  let e = ff.energy(x, g);
  let minCC = Infinity, maxE = -Infinity;
  const frames: string[] = [];
  const bondsBefore = m.bonds.length;
  for (let s = 0; s <= steps; s++) {
    if (s > 0) {
      for (let j = 0; j < 3 * n; j++) { v[j] -= (0.5 * dt * g[j] * CONV) / mass[(j / 3) | 0]; x[j] += dt * v[j]; }
      e = ff.energy(x, g);
      for (let j = 0; j < 3 * n; j++) v[j] -= (0.5 * dt * g[j] * CONV) / mass[(j / 3) | 0];
    }
    maxE = Math.max(maxE, e);
    for (const i of diene) for (const j of ene) {
      if (m.atoms[i].el !== 'C' || m.atoms[j].el !== 'C') continue;
      const r = Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
      if (r < minCC) minCC = r;
    }
    if (s % 20 === 0) {
      const lines = [String(n), `${label} t=${(s * dt).toFixed(1)} fs E_UFF=${e.toFixed(2)} kcal/mol`];
      for (let i = 0; i < n; i++) lines.push(`${m.atoms[i].el} ${x[3 * i].toFixed(4)} ${x[3 * i + 1].toFixed(4)} ${x[3 * i + 2].toFixed(4)}`);
      frames.push(lines.join('\n'));
    }
  }
  writeFileSync(`${OUT}/uff_collision_${label}.xyz`, frames.join('\n') + '\n');
  return { label, startGap_A: startGap, collisionEnergy_kcal: ekinRel, intermolecular_nonbonded_pairs_in_list: nInter,
    min_intermolecular_CC_A: +minCC.toFixed(3), max_UFF_energy_kcal: +maxE.toFixed(1), bonds_before: bondsBefore,
    bonds_after: m.bonds.length, simulated_fs: steps * dt };
}

out.collisions = [
  collide(6.0, 30, 'gap6A_30kcal'),
  collide(6.0, 100, 'gap6A_100kcal'),
  collide(14.0, 30, 'gap14A_30kcal', 8000),
];
writeFileSync(`${OUT}/uff_topology_demo.json`, JSON.stringify(out, null, 1));
console.log(JSON.stringify(out, null, 1));

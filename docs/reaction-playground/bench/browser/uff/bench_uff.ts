// Throwaway benchmark: times the Chirally TypeScript UFF (energy+gradient, velocity-Verlet MD step,
// L-BFGS "play button" optimisation) in node. Imports the repository sources read-only.
// Build: esbuild bench_uff.ts --bundle --platform=node --format=esm --outfile=bench_uff.mjs
import { parseSmiles } from '/home/user/Chemwrite/src/chem/smiles';
import { embed3D, UFF, coordsOf, setCoords } from '/home/user/Chemwrite/src/chem/3d/index';
import { optimizeGeometry, toXYZ } from '/home/user/Chemwrite/src/chem/3d/index';
import { element } from '/home/user/Chemwrite/src/chem/elements';
import { writeFileSync } from 'node:fs';

const OUT = process.argv[2] ?? '.';
const KCAL_AMU_TO_A_FS2 = 4.184e-4; // 1 kcal/mol/Å/amu = 4.184e-4 Å/fs²
const KB_KCAL = 0.0019872043; // kcal/mol/K

const SYSTEMS: { name: string; smiles: string; note: string }[] = [
  { name: 'sn2_complex', smiles: '[OH-].CCl', note: 'OH- + CH3Cl (same composition as xtb/MLIP sn2_complex)' },
  { name: 'DA_pair', smiles: 'C=CC=C.C=C', note: 'butadiene + ethylene' },
  { name: 'michael_w5', smiles: 'C=CC(=O)OC.C[S-]' + '.O'.repeat(5), note: 'methyl acrylate + MeS- + 5 H2O' },
  { name: 'michael_w14', smiles: 'C=CC(=O)OC.C[S-]' + '.O'.repeat(14), note: 'methyl acrylate + MeS- + 14 H2O' },
  { name: 'michael_w28', smiles: 'C=CC(=O)OC.C[S-]' + '.O'.repeat(28), note: 'methyl acrylate + MeS- + 28 H2O' },
  ...(process.env.BIG ? [
    { name: 'water_100', smiles: Array(100).fill('O').join('.'), note: '100 H2O cluster (300 atoms), scaling check' },
    { name: 'water_333', smiles: Array(333).fill('O').join('.'), note: '333 H2O cluster (999 atoms), scaling check' },
  ] : []),
];

function median(a: number[]): number {
  const s = [...a].sort((p, q) => p - q);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : 0.5 * (s[m - 1] + s[m]);
}

function timeIt(fn: () => void, minMs = 300, reps = 7): { medianMs: number; minMs: number; perCallUs: number[] } {
  // calibrate inner count so each rep takes >= minMs/reps
  let inner = 1;
  for (;;) {
    const t0 = performance.now();
    for (let i = 0; i < inner; i++) fn();
    const dt = performance.now() - t0;
    if (dt > minMs / reps) break;
    inner *= 2;
  }
  const per: number[] = [];
  for (let r = 0; r < reps; r++) {
    const t0 = performance.now();
    for (let i = 0; i < inner; i++) fn();
    per.push((performance.now() - t0) / inner);
  }
  return { medianMs: median(per), minMs: Math.min(...per), perCallUs: per.map((v) => v * 1e3) };
}

/** Packs the separately embedded components into a compact random cluster (~liquid density), so that
 *  the non-bonded pair count is realistic (embed3D lays components out in a row along x). */
function packCompact(m: any, seed = 7): void {
  let st = seed;
  const rnd = () => { st = (st * 1103515245 + 12345) & 0x7fffffff; return st / 0x7fffffff; };
  const comps: number[][] = m.components().sort((a: number[], b: number[]) => b.length - a.length);
  const n = m.atoms.length;
  let R = Math.cbrt((3 * n * 10.5) / (4 * Math.PI)); // ~10.5 Å^3 per atom ≈ liquid water
  const placed: number[] = [];
  for (const comp of comps) {
    const c = [0, 0, 0];
    for (const i of comp) { c[0] += m.atoms[i].x; c[1] += m.atoms[i].y; c[2] += m.atoms[i].z; }
    for (let d = 0; d < 3; d++) c[d] /= comp.length;
    const local = comp.map((i: number) => [m.atoms[i].x - c[0], m.atoms[i].y - c[1], m.atoms[i].z - c[2]]);
    let ok = false;
    for (let tries = 0; !ok; tries++) {
      if (tries > 0 && tries % 500 === 0) R *= 1.05;
      // random rotation (axis-angle) and position inside sphere R
      const u = rnd() * 2 - 1, phi = rnd() * 2 * Math.PI, ang = rnd() * 2 * Math.PI;
      const ax = [Math.sqrt(1 - u * u) * Math.cos(phi), Math.sqrt(1 - u * u) * Math.sin(phi), u];
      const cs = Math.cos(ang), sn = Math.sin(ang);
      let p: number[];
      do { p = [rnd() * 2 - 1, rnd() * 2 - 1, rnd() * 2 - 1]; } while (p[0] ** 2 + p[1] ** 2 + p[2] ** 2 > 1);
      const pos = local.map((v: number[]) => {
        const dot = ax[0] * v[0] + ax[1] * v[1] + ax[2] * v[2];
        const cr = [ax[1] * v[2] - ax[2] * v[1], ax[2] * v[0] - ax[0] * v[2], ax[0] * v[1] - ax[1] * v[0]];
        return [0, 1, 2].map((d) => v[d] * cs + cr[d] * sn + ax[d] * dot * (1 - cs) + p[d] * R * (comps.length > 1 ? 1 : 0));
      });
      ok = true;
      for (let a = 0; a < comp.length && ok; a++) {
        for (const j of placed) {
          const dx = pos[a][0] - m.atoms[j].x, dy = pos[a][1] - m.atoms[j].y, dz = pos[a][2] - m.atoms[j].z;
          const heavy = m.atoms[j].el !== 'H' && m.atoms[comp[a]].el !== 'H';
          if (dx * dx + dy * dy + dz * dz < (heavy ? 2.7 * 2.7 : 1.9 * 1.9)) { ok = false; break; }
        }
      }
      if (ok) comp.forEach((i: number, k: number) => { m.atoms[i].x = pos[k][0]; m.atoms[i].y = pos[k][1]; m.atoms[i].z = pos[k][2]; });
    }
    placed.push(...comp);
  }
}

const rows: any[] = [];
for (const sys of SYSTEMS) {
  const mol = parseSmiles(sys.smiles);
  const t0 = performance.now();
  const m3 = embed3D(mol, { seed: 1 });
  const tEmbed = performance.now() - t0;
  packCompact(m3);
  const t1 = performance.now();
  const opt = optimizeGeometry(m3);
  const tOpt = performance.now() - t1;
  const n = m3.atoms.length;
  writeFileSync(`${OUT}/uff_${sys.name}_opt.xyz`, toXYZ(m3, `${sys.name} UFF-optimised by Chirally TS UFF E=${opt.energy.toFixed(3)} kcal/mol`));

  for (const elec of [false, true]) {
    const ff = new UFF(m3, { electrostatics: elec });
    const x = coordsOf(m3);
    const g = new Float64Array(3 * n);
    // warm-up (JIT)
    for (let i = 0; i < 2000; i++) ff.energy(x, g);
    const tg = timeIt(() => ff.energy(x, g));

    // velocity Verlet MD at ~300 K initial temperature, dt = 0.5 fs (H atoms present)
    const masses = m3.atoms.map((a) => element(a.el)!.mass);
    const invm = new Float64Array(3 * n);
    for (let i = 0; i < n; i++) invm[3 * i] = invm[3 * i + 1] = invm[3 * i + 2] = KCAL_AMU_TO_A_FS2 / masses[i];
    const v = new Float64Array(3 * n);
    let seed = 12345;
    const rnd = () => { seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; };
    const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
    for (let i = 0; i < n; i++) {
      // σ_v (Å/fs) = sqrt(kT/m) ; kT in kcal/mol -> convert with 4.184e-4
      const s = Math.sqrt(KB_KCAL * 300 * KCAL_AMU_TO_A_FS2 / masses[i]);
      for (let d = 0; d < 3; d++) v[3 * i + d] = s * gauss();
    }
    const dt = 0.5;
    const xm = Float64Array.from(x);
    let e = ff.energy(xm, g);
    const kin = () => { let k = 0; for (let i = 0; i < n; i++) { const m = masses[i]; for (let d = 0; d < 3; d++) k += 0.5 * m * v[3 * i + d] ** 2; } return k / KCAL_AMU_TO_A_FS2; };
    const etot0 = e + kin();
    const step = () => {
      for (let j = 0; j < 3 * n; j++) { v[j] -= 0.5 * dt * g[j] * invm[j]; xm[j] += dt * v[j]; }
      e = ff.energy(xm, g);
      for (let j = 0; j < 3 * n; j++) v[j] -= 0.5 * dt * g[j] * invm[j];
    };
    for (let i = 0; i < 2000; i++) step();
    const ts = timeIt(step);
    const etot1 = e + kin();
    // total MD steps actually done ~ 2000 + calibration + reps*inner; drift reported per ps of simulated time is approximate
    const row = {
      engine: 'UFF/TS node' + (elec ? ' (+Coulomb, Gasteiger q)' : ''),
      system: sys.name, note: sys.note, atoms: n, counts: ff.counts,
      ms_per_gradient: +tg.medianMs.toFixed(5), ms_per_md_step: +ts.medianMs.toFixed(5),
      steps_per_s: Math.round(1000 / ts.medianMs),
      fs_per_wall_s_dt0p5: Math.round((1000 / ts.medianMs) * 0.5),
      steps_per_60fps_frame: Math.floor(16.667 / ts.medianMs),
      etot_start: +etot0.toFixed(3), etot_end: +etot1.toFixed(3),
      embed_ms: elec ? undefined : +tEmbed.toFixed(1), lbfgs_opt_ms: elec ? undefined : +tOpt.toFixed(1),
      lbfgs_iters: elec ? undefined : opt.iterations, lbfgs_converged: elec ? undefined : opt.converged,
      OMP_NUM_THREADS: process.env.OMP_NUM_THREADS ?? 'unset', js_threads: 1,
    };
    rows.push(row);
    console.log(JSON.stringify(row));
  }
}
writeFileSync(`${OUT}/uff_timings.json`, JSON.stringify(rows, null, 1));

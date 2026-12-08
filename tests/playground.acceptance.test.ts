// Per-preset acceptance runs against the live local engine, using the panel's own setup path
// (buildPreset → relaxFragments → placeFacing → startCollision). Slow (minutes); runs only when asked:
//   CHIRALLY_ENGINE_URL=ws://127.0.0.1:8766 CHIRALLY_ACCEPT=1 npx vitest run --silent=false tests/playground.acceptance.test.ts
import { describe, it, expect } from 'vitest';
import { RemoteEngine } from '../src/sim/engine';
import { Simulation } from '../src/sim/core';
import { PRESETS, buildPreset, presetSteering } from '../src/sim/presets';
import { BondPerceiver } from '../src/sim/bonds';
import { frameProduct } from '../src/sim/perceive';
import { plainSmiles } from '../src/sim/steer';
import { parseSmiles } from '../src/chem/smiles';
import { placeFacing, spinChoices, solvate, groupOf } from '../src/sim/scene';
import { relaxFragments, startCollision } from '../src/sim/run';
import { pathEndpoints } from '../src/sim/path';
import { groupAtoms } from '../src/sim/scene';

const env = (globalThis as { process?: { env: Record<string, string | undefined> } }).process?.env ?? {};
const URL = env.CHIRALLY_ENGINE_URL;
const RUNS = Number(env.CHIRALLY_ACCEPT_RUNS) || 5;
const MAX_FS = 2000;
const HOLD_FS = 400;

/** `bonded`: every pair must be bonded, unless `anyOf` is set, then at least one of those pairs. */
type Check = { bonded: [number, number][]; anyOf?: boolean; broken?: [number, number][] };
/** What counts as "it reacted" for each preset, and how many of RUNS runs must react: [min, max]. */
/** `product`: SMILES every reacted run must perceive at the end; `bias`: the honesty label every run must carry. */
const CASES: { id: string; uhf?: number; label?: string; expect: [number, number]; check: (t: [number, number]) => Check; product?: string; bias?: string }[] = [
  { id: 'bh3-nh3', expect: [RUNS, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'thiol-acrylate', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  // Phase 4: the adduct comes back as the enolate, charge −1 on oxygen
  { id: 'thiol-acrylate-water', expect: [1, RUNS], check: (t) => ({ bonded: [t] }), product: 'CSCC=C([O-])OC' },
  { id: 'sn2-push', expect: [RUNS, RUNS], check: (t) => ({ bonded: [t], broken: [[1, 2]] }) },
  { id: 'methyl-radicals', expect: [RUNS, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'methyl-radicals', uhf: 2, label: 'methyl-radicals (triplet)', expect: [0, 0], check: (t) => ({ bonded: [t] }) },
  // CH₃OO• through either oxygen of O₂ (atoms 1 and 2)
  { id: 'methyl-o2', expect: [RUNS, RUNS], check: () => ({ bonded: [[0, 1], [0, 2]], anyOf: true }) },
  { id: 'methyl-o2', uhf: 3, label: 'methyl-o2 (quartet)', expect: [0, 0], check: () => ({ bonded: [[0, 1], [0, 2]], anyOf: true }) },
  { id: 'hoo-pentadiene', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'ester-hydroxide-water', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'ester-hydroxide-3w', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'sn2-water', expect: [0, 1], check: (t) => ({ bonded: [t] }) },
  // Phase 4: arrow-steered Diels–Alder gives cyclohexene, labelled forced
  { id: 'diels-alder-steered', expect: [RUNS, RUNS], check: () => ({ bonded: [[0, 4], [3, 5]] }), product: 'C1=CCCCC1', bias: 'forced' },
];

const order = (sim: Simulation, i: number, j: number) =>
  sim.result!.bonds.find((b) => (b[0] === i && b[1] === j) || (b[0] === j && b[1] === i))?.[2] ?? 0;

describe.skipIf(!URL || !env.CHIRALLY_ACCEPT)('Playground presets: acceptance against the live engine', () => {
  const table: string[] = [];
  for (const c of CASES) {
    it(c.label ?? c.id, async () => {
      const p = PRESETS.find((q) => q.id === c.id)!;
      const eng = await RemoteEngine.connect(URL!);
      const built = buildPreset(p);
      const sys = { ...solvate(built, p.waters ?? 0, built.target)!, target: built.target };
      await relaxFragments(eng, sys, p.solvent);
      placeFacing(sys, sys.fragmentOf[sys.target[0]], sys.target[0], sys.fragmentOf[sys.target[1]], sys.target[1], p.distance);
      const x0 = Float64Array.from(sys.x);
      const chk = c.check(sys.target);
      const ok = (s: Simulation) => (chk.anyOf ? chk.bonded.some(([i, j]) => order(s, i, j) >= 0.5) : chk.bonded.every(([i, j]) => order(s, i, j) >= 0.5)) && (chk.broken ?? []).every(([i, j]) => order(s, i, j) < 0.3);
      let reacted = 0, transient = 0, fails = 0, tPeak = 0, msStep = 0, peakBias = 0, labels = new Set<string>();
      const products = new Set<string>();
      const times: number[] = [];
      for (let r = 0; r < RUNS; r++) {
        const sim = new Simulation(eng, {
          numbers: sys.numbers, charge: sys.charge, uhf: c.uhf ?? p.uhf ?? spinChoices(sys)[0][0], solvent: p.solvent, etemp: p.etemp, method: 'GFN2-xTB',
        }, Float64Array.from(x0), sys.mass, sys.covRadius, groupOf(sys), { temperature: 300, thermostat: 'staged', seed: 101 + r });
        await sim.init();
        let held = -1, hit = false, ever = false;
        const t0 = performance.now();
        if (p.mode === 'relax') {
          let info = await sim.stepRelax();
          for (let k = 0; k < 600 && info.maxForce > 0.5; k++) info = await sim.stepRelax();
          hit = ok(sim);
        } else {
          const used = startCollision(sim, sys, { temperature: 300, energy: p.energy, target: sys.target, push: p.push, steer: presetSteering(p) });
          const perceiver = new BondPerceiver(sys.symbols.length, sys.covRadius);
          while (sim.time < MAX_FS) {
            const info = await sim.stepMD();
            const per = perceiver.update(sim.x, sim.result!.bonds, sim.result!.charges);
            if (c.product && sim.time - held >= HOLD_FS - 1 && held >= 0) {
              const solid = per.bonds.filter((b) => b.style !== 'partial').map((b) => [b.i, b.j, b.order] as [number, number, number]);
              products.add(frameProduct(sys, sim.x, solid, sim.result!.charges, sim.spec.uhf).smiles);
            }
            tPeak = Math.max(tPeak, info.temperature);
            if (ok(sim)) { ever = true; if (held < 0) held = sim.time; if (sim.time - held >= HOLD_FS) break; } else held = -1;
          }
          hit = held >= 0 && sim.time - held >= Math.min(HOLD_FS, MAX_FS - held) - 1e-9;
          if (hit) times.push(held);
          labels.add(sim.biasLabel(used));
          peakBias = Math.max(peakBias, sim.peakBias);
        }
        msStep += (performance.now() - t0) / Math.max(1, sim.steps);
        fails += sim.scfFailures;
        if (hit) reacted++;
        else if (ever) transient++;
      }
      eng.close();
      const line = `${(c.label ?? c.id).padEnd(28)} ${reacted}/${RUNS} reacted` + (transient ? ` (+${transient} formed then broke)` : '') +
        (times.length ? `, first at ${times.map((t) => Math.round(t)).join('/')} fs` : '') +
        `; ${[...labels].join(', ') || 'relax'}` + (peakBias > 0.05 ? ` (peak restraint ${peakBias.toFixed(1)} kcal/mol)` : '') +
        (products.size ? `; product ${[...products].join(' | ')}` : '') + `; peak ${Math.round(tPeak)} K; ${(msStep / RUNS).toFixed(1)} ms/step; SCF failures ${fails}`;
      table.push(line);
      console.log(line);
      expect(fails).toBe(0);
      expect(reacted).toBeGreaterThanOrEqual(c.expect[0]);
      expect(reacted).toBeLessThanOrEqual(c.expect[1]);
      if (c.product && reacted) expect([...products]).toEqual([plainSmiles(parseSmiles(c.product))]);
      if (c.bias) expect([...labels]).toEqual([c.bias]);
    }, 900000);
  }

  it('OH⁻ + CH₃Cl in ALPB water: 2 ps NVE with no SCF failures and energy drift under 0.05 eV', async () => {
    const p = PRESETS.find((q) => q.id === 'sn2-water')!;
    const eng = await RemoteEngine.connect(URL!);
    const sys = buildPreset(p);
    await relaxFragments(eng, sys, p.solvent);
    placeFacing(sys, sys.fragmentOf[sys.target[0]], sys.target[0], sys.fragmentOf[sys.target[1]], sys.target[1], p.distance);
    const sim = new Simulation(eng, { numbers: sys.numbers, charge: sys.charge, uhf: 0, solvent: 'water', etemp: p.etemp, method: 'GFN2-xTB' },
      Float64Array.from(sys.x), sys.mass, sys.covRadius, sys.fragmentOf, { temperature: 300, thermostat: 'off', wallRadius: 0, seed: 11 });
    await sim.init();
    startCollision(sim, sys, { temperature: 300, energy: p.energy, target: sys.target });
    const e0 = sim.potential + sim.kinetic();
    let worst = 0;
    const tail: number[] = [];
    while (sim.time < 2000) {
      await sim.stepMD();
      const e = sim.potential + sim.kinetic();
      worst = Math.max(worst, Math.abs(e - e0));
      if (sim.time > 1900) tail.push(e);
    }
    eng.close();
    const drift = Math.abs(tail.reduce((a, b) => a + b, 0) / tail.length - e0) / 23.0605; // kcal/mol → eV
    console.log(`sn2-water NVE 2 ps: drift ${(drift * 1000).toFixed(1)} meV, worst excursion ${(worst / 23.0605 * 1000).toFixed(1)} meV, SCF failures ${sim.scfFailures}`);
    expect(sim.scfFailures).toBe(0);
    expect(drift).toBeLessThan(0.05);
  }, 900000);
});

describe.skipIf(!URL || !env.CHIRALLY_ACCEPT)('Phase 5: energy profile (NEB) against the live engine', () => {
  // GFN2-xTB relaxed synchronous scan maximum, vs separated reactants (decision.md 2d: 5.2; engine/test_path.py
  // re-measures 5.19 at the same settings). A synchronous scan is an upper bound on the engine's own barrier,
  // so the saddle must not exceed it; 0.1 kcal/mol allows for the looser relaxation of the separated molecules here.
  const SCAN_MAX = 5.2, TOL = 0.1;
  const EXPERIMENT = 25.8;

  it('arrow-steered Diels–Alder: the path from the start to the simulated cyclohexene has its saddle at or below the GFN2 scan maximum', async () => {
    const p = PRESETS.find((q) => q.id === 'diels-alder-steered')!;
    const eng = await RemoteEngine.connect(URL!);
    const built = buildPreset(p);
    const sys = { ...built };
    await relaxFragments(eng, sys, p.solvent);
    placeFacing(sys, sys.fragmentOf[sys.target[0]], sys.target[0], sys.fragmentOf[sys.target[1]], sys.target[1], p.distance);
    const x0 = Float64Array.from(sys.x);
    // separated reactants: each relaxed molecule on its own
    let eSep = 0;
    for (let f = 0; f < sys.fragments.length; f++) {
      const idx = groupAtoms(sys, f);
      const e = await RemoteEngine.connect(URL!);
      const r = await e.setup({ numbers: idx.map((i) => sys.numbers[i]), charge: 0, uhf: 0, solvent: null, etemp: p.etemp, method: 'GFN2-xTB' },
        Float64Array.from(idx.flatMap((i) => [sys.x[3 * i], sys.x[3 * i + 1], sys.x[3 * i + 2]])));
      eSep += r.energy;
      e.close();
    }
    // the steered run's product, exactly as the panel would take it
    const spec = { numbers: sys.numbers, charge: 0, uhf: 0, solvent: null, etemp: p.etemp, method: 'GFN2-xTB' as const };
    const sim = new Simulation(eng, spec, Float64Array.from(x0), sys.mass, sys.covRadius, groupOf(sys), { temperature: 300, thermostat: 'staged', seed: 101 });
    await sim.init();
    startCollision(sim, sys, { temperature: 300, energy: p.energy, target: sys.target, steer: presetSteering(p) });
    let held = -1;
    while (sim.time < MAX_FS) {
      await sim.stepMD();
      if (order(sim, 0, 4) >= 0.5 && order(sim, 3, 5) >= 0.5) { if (held < 0) held = sim.time; if (sim.time - held >= HOLD_FS) break; } else held = -1;
    }
    expect(held).toBeGreaterThanOrEqual(0);
    const { product, swapped } = pathEndpoints(sys, x0, sim.x);
    // CHIRALLY_PATH_DUMP=file.json writes the end points (how engine/fixtures/diels_alder_endpoints.json was made)
    if (env.CHIRALLY_PATH_DUMP) {
      const fs = await import('node:fs' as string);
      fs.writeFileSync(env.CHIRALLY_PATH_DUMP, JSON.stringify({ numbers: sys.numbers, reactant: Array.from(x0), product: Array.from(product), eSep }));
    }
    let steps = 0;
    const job = eng.path(spec, x0, product, { images: 21 }, (pr) => { if (pr.iter) steps = pr.iter; });
    const res = await job.result;
    eng.close();
    const E = res.energies, top = E.indexOf(Math.max(...E));
    const vsSep = E[top] - eSep, vsComplex = E[top] - E[0], reaction = E[E.length - 1] - eSep;
    console.log(`diels-alder path (GFN2-xTB, gas): ${res.converged ? 'converged' : 'NOT converged'} in ${res.iterations} steps (last progress ${steps}), ${(res.ms / 1000).toFixed(0)} s, ` +
      `${swapped} H renumbered, SCF retries ${res.scfFailures}; highest image ${top}/${E.length - 1}; ` +
      `barrier ${vsSep.toFixed(2)} vs separated (scan max ${SCAN_MAX}), ${vsComplex.toFixed(2)} vs the complex; reaction energy ${reaction.toFixed(1)}; ` +
      `experiment ΔH‡ ≈ ${EXPERIMENT} (for information: ZPE and thermal corrections not included)`);
    console.log('  profile vs separated: ' + E.map((e) => (e - eSep).toFixed(1)).join(' '));
    const dd = (x: Float64Array, i: number, j: number) => Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
    console.log('  forming C···C (Å): ' + res.images.map((x) => `${dd(x, 0, 4).toFixed(2)}/${dd(x, 3, 5).toFixed(2)}`).join(' '));
    expect(res.converged).toBe(true);
    expect(res.scfFailures).toBe(0);
    expect(top).toBeGreaterThan(0);
    expect(top).toBeLessThan(E.length - 1);
    expect(vsSep).toBeLessThanOrEqual(SCAN_MAX + TOL);
    expect(reaction).toBeLessThan(-20); // cyclohexene is far below the reactants
  }, 900000);
});

// Per-preset acceptance runs against the live local engine, using the panel's own setup path
// (buildPreset → relaxFragments → placeFacing → startCollision). Slow (minutes); runs only when asked:
//   CHIRALLY_ENGINE_URL=ws://127.0.0.1:8766 CHIRALLY_ACCEPT=1 npx vitest run --silent=false tests/playground.acceptance.test.ts
import { describe, it, expect } from 'vitest';
import { RemoteEngine } from '../src/sim/engine';
import { Simulation } from '../src/sim/core';
import { PRESETS, buildPreset } from '../src/sim/presets';
import { placeFacing, spinChoices } from '../src/sim/scene';
import { relaxFragments, startCollision } from '../src/sim/run';

const env = (globalThis as { process?: { env: Record<string, string | undefined> } }).process?.env ?? {};
const URL = env.CHIRALLY_ENGINE_URL;
const RUNS = Number(env.CHIRALLY_ACCEPT_RUNS) || 5;
const MAX_FS = 2000;
const HOLD_FS = 400;

type Check = { bonded: [number, number][]; broken?: [number, number][] };
/** What counts as "it reacted" for each preset, and how many of RUNS runs must react: [min, max]. */
const CASES: { id: string; uhf?: number; label?: string; expect: [number, number]; check: (t: [number, number]) => Check }[] = [
  { id: 'bh3-nh3', expect: [RUNS, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'thiol-acrylate', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'thiol-acrylate-water', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'sn2-push', expect: [RUNS, RUNS], check: (t) => ({ bonded: [t], broken: [[1, 2]] }) },
  { id: 'methyl-radicals', expect: [RUNS, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'methyl-radicals', uhf: 2, label: 'methyl-radicals (triplet)', expect: [0, 0], check: (t) => ({ bonded: [t] }) },
  { id: 'hoo-pentadiene', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'ester-hydroxide-water', expect: [0, RUNS], check: (t) => ({ bonded: [t] }) },
  { id: 'sn2-water', expect: [0, 1], check: (t) => ({ bonded: [t] }) },
];

const order = (sim: Simulation, i: number, j: number) =>
  sim.result!.bonds.find((b) => (b[0] === i && b[1] === j) || (b[0] === j && b[1] === i))?.[2] ?? 0;

describe.skipIf(!URL || !env.CHIRALLY_ACCEPT)('Playground presets: acceptance against the live engine', () => {
  const table: string[] = [];
  for (const c of CASES) {
    it(c.label ?? c.id, async () => {
      const p = PRESETS.find((q) => q.id === c.id)!;
      const eng = await RemoteEngine.connect(URL!);
      const sys = buildPreset(p);
      await relaxFragments(eng, sys, p.solvent);
      placeFacing(sys, sys.fragmentOf[sys.target[0]], sys.target[0], sys.fragmentOf[sys.target[1]], sys.target[1], p.distance);
      const x0 = Float64Array.from(sys.x);
      const chk = c.check(sys.target);
      const ok = (s: Simulation) => chk.bonded.every(([i, j]) => order(s, i, j) >= 0.5) && (chk.broken ?? []).every(([i, j]) => order(s, i, j) < 0.3);
      let reacted = 0, fails = 0, tPeak = 0, msStep = 0, labels = new Set<string>();
      const times: number[] = [];
      for (let r = 0; r < RUNS; r++) {
        const sim = new Simulation(eng, {
          numbers: sys.numbers, charge: sys.charge, uhf: c.uhf ?? p.uhf ?? spinChoices(sys)[0][0], solvent: p.solvent, etemp: p.etemp, method: 'GFN2-xTB',
        }, Float64Array.from(x0), sys.mass, sys.covRadius, sys.fragmentOf, { temperature: 300, thermostat: 'staged', seed: 101 + r });
        await sim.init();
        let held = -1, hit = false;
        const t0 = performance.now();
        if (p.mode === 'relax') {
          let info = await sim.stepRelax();
          for (let k = 0; k < 600 && info.maxForce > 0.5; k++) info = await sim.stepRelax();
          hit = ok(sim);
        } else {
          const used = startCollision(sim, sys, { temperature: 300, energy: p.energy, target: sys.target, push: p.push });
          while (sim.time < MAX_FS) {
            const info = await sim.stepMD();
            tPeak = Math.max(tPeak, info.temperature);
            if (ok(sim)) { if (held < 0) held = sim.time; if (sim.time - held >= HOLD_FS) break; } else held = -1;
          }
          hit = held >= 0 && sim.time - held >= Math.min(HOLD_FS, MAX_FS - held) - 1e-9;
          if (hit) times.push(held);
          labels.add(sim.biasLabel(used));
        }
        msStep += (performance.now() - t0) / Math.max(1, sim.steps);
        fails += sim.scfFailures;
        if (hit) reacted++;
      }
      eng.close();
      const line = `${(c.label ?? c.id).padEnd(28)} ${reacted}/${RUNS} reacted` +
        (times.length ? `, first at ${times.map((t) => Math.round(t)).join('/')} fs` : '') +
        `; ${[...labels].join(', ') || 'relax'}; peak ${Math.round(tPeak)} K; ${(msStep / RUNS).toFixed(1)} ms/step; SCF failures ${fails}`;
      table.push(line);
      console.log(line);
      expect(fails).toBe(0);
      expect(reacted).toBeGreaterThanOrEqual(c.expect[0]);
      expect(reacted).toBeLessThanOrEqual(c.expect[1]);
    }, 900000);
  }
});

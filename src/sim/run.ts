// Shared run setup for the Playground panel and the headless acceptance runner, so both follow the same path:
// relax each molecule alone, place the reactive atoms facing, then thermalise, launch and (optionally) push.
import { Engine, Solvent } from './engine';
import { Simulation } from './core';
import { PlaygroundSystem, fragmentSpec } from './scene';

/** Electronic temperature for a molecule or system: 1000 K for gas-phase anions (poor SCF at 300 K), else 300 K. */
export function defaultEtemp(solvent: Solvent, charge: number): number {
  return solvent === null && charge < 0 ? 1000 : 300;
}

/**
 * Relaxes each molecule on its own with GFN2-xTB (own charge and spin, given medium), keeping each centre of
 * mass in place. Without this, strain left from the UFF starting geometry turns into hundreds of kelvin of heat
 * in the first femtoseconds.
 */
export async function relaxFragments(eng: Engine, sys: PlaygroundSystem, solvent: Solvent, maxSteps = 500): Promise<void> {
  for (let f = 0; f < sys.fragments.length; f++) {
    const idx = sys.fragments[f];
    if (idx.length < 2) continue;
    const fs = fragmentSpec(sys, f);
    const x = new Float64Array(3 * idx.length);
    idx.forEach((i, k) => { for (let d = 0; d < 3; d++) x[3 * k + d] = sys.x[3 * i + d]; });
    const sub = new Simulation(eng, {
      numbers: idx.map((i) => sys.numbers[i]), charge: fs.charge, uhf: fs.uhf,
      solvent, etemp: defaultEtemp(solvent, fs.charge), method: 'GFN2-xTB',
    }, x, Float64Array.from(idx, (i) => sys.mass[i]), Float64Array.from(idx, (i) => sys.covRadius[i]), new Int32Array(idx.length));
    await sub.init();
    let info = await sub.stepRelax();
    for (let k = 0; k < maxSteps && info.maxForce > 0.5; k++) info = await sub.stepRelax();
    const mt = idx.reduce((s, i) => s + sys.mass[i], 0);
    const c0 = [0, 1, 2].map((d) => idx.reduce((s, i, k) => s + sys.mass[i] * x[3 * k + d], 0) / mt);
    const c1 = [0, 1, 2].map((d) => idx.reduce((s, i, k) => s + sys.mass[i] * sub.x[3 * k + d], 0) / mt);
    idx.forEach((i, k) => { for (let d = 0; d < 3; d++) sys.x[3 * i + d] = sub.x[3 * k + d] + c0[d] - c1[d]; });
  }
}

export interface CollideOptions {
  temperature: number;
  /** Centre-of-mass launch energy (kcal/mol); 0 = no launch. */
  energy: number;
  impact?: number;
  /** Reactive pair [atom in the first molecule, atom in the others]: aims the shot and anchors the push. */
  target?: [number, number] | null;
  /** Constant attraction (kcal/mol/Å) between the target pair, released at bond order 0.5. */
  push?: number;
}

/** Thermalises, fires every other molecule at the first and adds the optional push. Returns the launch energy used. */
export function startCollision(sim: Simulation, sys: PlaygroundSystem, o: CollideOptions): number {
  sim.thermalize(o.temperature);
  let used = 0;
  const A = sys.fragments[0], B = sys.fragments.slice(1).flat();
  if (B.length && o.energy > 0) {
    sim.launch(A, B, o.energy, { impact: o.impact || undefined, aim: o.target ?? undefined });
    used = o.energy;
  }
  if (o.push && o.target) sim.addRestraint({ i: o.target[0], j: o.target[1], kind: 'push', force: o.push, releaseAtOrder: 0.5 });
  return used;
}

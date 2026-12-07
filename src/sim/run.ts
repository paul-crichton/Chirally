// Shared run setup for the Playground panel and the headless acceptance runner, so both follow the same path:
// relax each molecule alone, place the reactive atoms facing, then thermalise, launch and (optionally) push.
import { Engine, Solvent } from './engine';
import { Simulation } from './core';
import { PlaygroundSystem, fragmentSpec, groupAtoms, hostFragments } from './scene';
import { Steering, addSteering } from './steer';

/**
 * Electronic temperature (K), fixed for a whole run. 1000 K where the SCF fails at 300 K: gas-phase anions,
 * and low-spin couplings of three or more unpaired electrons (e.g. CH₃• + O₂ as a doublet).
 */
export function defaultEtemp(solvent: Solvent, charge: number, uhf = 0, unpaired = 0): number {
  if (solvent === null && charge < 0) return 1000;
  if (unpaired >= 3 && uhf < unpaired) return 1000;
  return 300;
}

/**
 * Relaxes each molecule on its own (with any explicit waters attached to it) with GFN2-xTB, using its own
 * charge and spin and the given medium, and keeps each centre of mass in place. Without this, strain left from the UFF starting geometry turns into hundreds of kelvin of heat
 * in the first femtoseconds.
 */
export async function relaxFragments(eng: Engine, sys: PlaygroundSystem, solvent: Solvent, maxSteps = 500): Promise<void> {
  // each molecule with its explicit waters relaxes as one cluster
  for (const f of hostFragments(sys)) {
    const idx = groupAtoms(sys, f);
    if (idx.length < 2) continue;
    const members = sys.fragments.map((_, k) => k).filter((k) => k === f || sys.hostOf[k] === f);
    const fs = members.map((k) => fragmentSpec(sys, k)).reduce((a, b) => ({ charge: a.charge + b.charge, uhf: a.uhf + b.uhf }));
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
  /** Arrow steering: pull the bonds the arrows make (and break, if `breaks`). */
  steer?: Steering | null;
  breaks?: boolean;
}

/** Thermalises, fires every other molecule at the first and adds the optional push and arrow steering. Returns the launch energy used. */
export function startCollision(sim: Simulation, sys: PlaygroundSystem, o: CollideOptions): number {
  sim.thermalize(o.temperature);
  let used = 0;
  const [first, ...rest] = hostFragments(sys);
  const A = groupAtoms(sys, first), B = rest.flatMap((f) => groupAtoms(sys, f));
  if (B.length && o.energy > 0) {
    sim.launch(A, B, o.energy, { impact: o.impact || undefined, aim: o.target ?? undefined });
    used = o.energy;
  }
  if (o.push && o.target) sim.addRestraint({ i: o.target[0], j: o.target[1], kind: 'push', force: o.push, releaseAtOrder: 0.5 });
  if (o.steer) addSteering(sim, sys, o.steer, o.breaks);
  return used;
}

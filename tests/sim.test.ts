import { describe, it, expect } from 'vitest';
import { Simulation, ACC, KB } from '../src/sim/core';
import { BondPerceiver } from '../src/sim/bonds';
import { Engine, EngineError, EngineResult, SimSpec } from '../src/sim/engine';

/** Reactive test engine: Morse between all pairs; bond order = exp(−(r − re)/0.3), capped at 1. */
class MorseEngine implements Engine {
  label = 'Morse test engine';
  calls = 0;
  failAt = new Set<number>();
  constructor(private D = 60, private a = 2.0, private re = 1.5) {}
  async setup(_s: SimSpec, x: Float64Array): Promise<EngineResult> {
    return this.compute(x);
  }
  async compute(x: Float64Array): Promise<EngineResult> {
    this.calls++;
    if (this.failAt.has(this.calls)) throw new EngineError('scf_failed', 'test failure');
    const n = x.length / 3, g = new Float64Array(x.length), bonds: [number, number, number][] = [];
    let e = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
      const dx = x[3 * i] - x[3 * j], dy = x[3 * i + 1] - x[3 * j + 1], dz = x[3 * i + 2] - x[3 * j + 2];
      const r = Math.hypot(dx, dy, dz);
      const ex = Math.exp(-this.a * (r - this.re));
      e += this.D * ((1 - ex) ** 2 - 1);
      const dEdr = 2 * this.D * this.a * ex * (1 - ex);
      g[3 * i] += (dEdr * dx) / r; g[3 * i + 1] += (dEdr * dy) / r; g[3 * i + 2] += (dEdr * dz) / r;
      g[3 * j] -= (dEdr * dx) / r; g[3 * j + 1] -= (dEdr * dy) / r; g[3 * j + 2] -= (dEdr * dz) / r;
      const bo = Math.min(1, Math.exp(-(r - this.re) / 0.3));
      if (bo >= 0.1) bonds.push([i, j, bo]);
    }
    return { energy: e, gradient: g, bonds, charges: new Float64Array(n), scfRetried: false, ms: 0 };
  }
  close(): void {}
}

const SPEC: SimSpec = { numbers: [], charge: 0, uhf: 0, solvent: null, etemp: 300, method: 'GFN2-xTB' };

function sim(x: number[], frag: number[], opts = {}, engine = new MorseEngine()) {
  const n = x.length / 3;
  return {
    engine,
    s: new Simulation(engine, { ...SPEC, numbers: new Array(n).fill(6) }, Float64Array.from(x), new Float64Array(n).fill(12), new Float64Array(n).fill(0.76), Int32Array.from(frag), opts),
  };
}

/** Two diatomics (bonded pairs 0–1 and 2–3) `gap` Å apart along x. */
const twoDimers = (gap: number) => [0, 0, 0, 1.5, 0, 0, gap, 0.3, 0, gap + 1.5, 0.3, 0];

describe('simulation core', () => {
  it('conserves total energy in NVE (velocity Verlet, 0.5 fs)', async () => {
    const { s } = sim(twoDimers(6), [0, 0, 1, 1], { thermostat: 'off', seed: 3 });
    await s.init();
    s.thermalize(600);
    const e0 = s.potential + s.kinetic();
    let worst = 0;
    const tail: number[] = [];
    for (let k = 0; k < 2000; k++) {
      await s.stepMD();
      const e = s.potential + s.kinetic();
      worst = Math.max(worst, Math.abs(e - e0));
      if (k >= 1900) tail.push(e);
    }
    // the dimers fall into a 60 kcal/mol well and collide hard: allow short-lived Verlet fluctuations, but no drift
    expect(worst).toBeLessThan(0.5);
    expect(Math.abs(tail.reduce((a, b) => a + b, 0) / tail.length - e0)).toBeLessThan(0.1);
    expect(s.time).toBeCloseTo(1000, 6);
  });

  it('launches with the requested centre-of-mass energy, zero total momentum and impact parameter', async () => {
    const { s } = sim([0, 0, 0, 0, 1.5, 0, 8, 0, 0, 8, 1.5, 0], [0, 0, 1, 1], { thermostat: 'off' }); // centres level, so the shot is along x
    await s.init();
    s.launch([0, 1], [2, 3], 15, { impact: 1.2 });
    const cA = s.centreOfMass([0, 1]), cB = s.centreOfMass([2, 3]);
    const dir = [cA[0] - cB[0], 0, 0];
    const perp = Math.hypot(cB[1] - cA[1], cB[2] - cA[2]);
    expect(perp).toBeCloseTo(1.2, 6);
    expect(Math.sign(dir[0])).toBe(-1);
    let px = 0, py = 0, pz = 0;
    for (let i = 0; i < 4; i++) { px += 12 * s.v[3 * i]; py += 12 * s.v[3 * i + 1]; pz += 12 * s.v[3 * i + 2]; }
    expect(Math.hypot(px, py, pz)).toBeLessThan(1e-12);
    expect(s.kinetic()).toBeCloseTo(15, 6); // no thermal motion, so all kinetic energy is the relative motion
  });

  it('an aimed shot measures the impact parameter between the reactive atoms, so 0 keeps them facing', async () => {
    // reactive atoms 1 (in A) and 2 (in B) face along x, but the centres of mass are offset in y
    const x = [0, -1.5, 0, 0, 0, 0, 4, 0, 0, 4, 1.5, 0];
    for (const b of [0, 2]) {
      const { s } = sim(x.slice(), [0, 0, 1, 1], { thermostat: 'off' });
      await s.init();
      s.launch([0, 1], [2, 3], 5, { impact: b, aim: [1, 2] });
      expect(Math.hypot(s.x[7] - s.x[4], s.x[8] - s.x[5])).toBeCloseTo(b, 6);
      expect(s.x[6] - s.x[3]).toBeCloseTo(4, 6); // separation along the shot unchanged
      expect(s.v[1]).toBe(0); // velocities stay along the atom-atom line
    }
  });

  it('rebind moves a run to a new engine and carries on from the same state', async () => {
    const { s } = sim(twoDimers(4), [0, 0, 1, 1], { thermostat: 'off' });
    await s.init();
    s.launch([0, 1], [2, 3], 5);
    for (let k = 0; k < 200; k++) await s.stepMD();
    const x = Float64Array.from(s.x), v = Float64Array.from(s.v), t = s.time, e = s.potential + s.kinetic();
    const fresh = new MorseEngine();
    await s.rebind(fresh);
    expect(Array.from(s.x)).toEqual(Array.from(x));
    expect(Array.from(s.v)).toEqual(Array.from(v));
    expect(s.time).toBe(t);
    for (let k = 0; k < 200; k++) await s.stepMD();
    expect(fresh.calls).toBeGreaterThan(200);
    expect(Math.abs(s.potential + s.kinetic() - e)).toBeLessThan(0.5);
  });

  it('gives up with a clear error after 20 SCF failures in a row instead of looping', async () => {
    const eng = new MorseEngine();
    for (let c = 2; c < 100; c++) eng.failAt.add(c);
    const { s } = sim(twoDimers(4), [0, 0, 1, 1], { thermostat: 'off' }, eng);
    await s.init();
    let err: unknown = null;
    try { for (let k = 0; k < 100; k++) await s.stepMD(); } catch (e) { err = e; }
    expect(err).toBeInstanceOf(EngineError);
    expect((err as EngineError).code).toBe('scf_failed');
    expect(s.scfFailures).toBe(20);
  });

  it('staged thermostat stays off until contact, then holds the target temperature', async () => {
    const x: number[] = [];
    for (let k = 0; k < 4; k++) x.push(0, 1.5 * k, 0); // chain fragment A
    for (let k = 0; k < 4; k++) x.push(9, 1.5 * k, 0); // chain fragment B
    const { s } = sim(x, [0, 0, 0, 0, 1, 1, 1, 1], { thermostat: 'staged', temperature: 300, tau: 20, seed: 5 });
    await s.init();
    s.thermalize(300);
    s.launch([0, 1, 2, 3], [4, 5, 6, 7], 20);
    expect(s.thermostatActive).toBe(false);
    let contactStep = -1, sumT = 0, nT = 0;
    for (let k = 0; k < 6000; k++) {
      await s.stepMD();
      if (s.thermostatActive && contactStep < 0) contactStep = k;
      if (contactStep >= 0 && k > contactStep + 2000) { sumT += s.instantaneousTemperature(); nT++; }
    }
    expect(contactStep).toBeGreaterThan(10);
    expect(sumT / nT).toBeGreaterThan(200);
    expect(sumT / nT).toBeLessThan(420);
  });

  it('FIRE relax brings a stretched dimer to its bond length', async () => {
    const { s } = sim([0, 0, 0, 2.6, 0.1, 0], [0, 0]);
    await s.init();
    let info = await s.stepRelax();
    for (let k = 0; k < 300 && info.maxForce > 0.05; k++) info = await s.stepRelax();
    expect(info.maxForce).toBeLessThan(0.05);
    expect(s.distance(0, 1)).toBeCloseTo(1.5, 2);
  });

  it('a pull restraint forms the bond, releases at the bond-order threshold and labels the outcome forced', async () => {
    const eng = new MorseEngine(60, 2.0, 1.5);
    const { s } = sim([0, 0, 0, 7, 0, 0], [0, 1], { thermostat: 'off' }, eng);
    await s.init();
    const r = s.addRestraint({ i: 0, j: 1, kind: 'pull', target: 1.5, rampFs: 400, k: 161, releaseAtOrder: 0.5 });
    for (let k = 0; k < 1200 && !r.released; k++) await s.stepMD();
    expect(r.released).toBe(true);
    expect(r.formedWhilePulled).toBe(true);
    expect(s.biasLabel()).toBe('forced');
    // work can be negative: once the Morse attraction takes over, the spring brakes the atoms
    expect(Number.isFinite(s.work)).toBe(true);
    expect(s.peakBias).toBeGreaterThan(0);
  });

  it('the drag spring never pushes harder than the force cap', async () => {
    const { s } = sim([0, 0, 0, 1.5, 0, 0], [0, 0], { thermostat: 'off', forceCap: 20 });
    await s.init();
    s.setDrag({ atom: 1, target: [50, 0, 0], k: 50 });
    await s.stepMD();
    // one step later: the velocity gained by atom 1 from the drag can be at most cap·ACC/m per fs
    const vx = s.v[3];
    const morsePull = 0; // dimer starts at equilibrium
    expect(vx).toBeLessThanOrEqual(((20 + morsePull) * ACC * 0.5) / 12 + 1e-9);
    s.setDrag(null);
    expect(s.drag).toBeNull();
  });

  it('an SCF failure undoes the step, halves velocities and lets the run continue', async () => {
    const eng = new MorseEngine();
    const { s } = sim(twoDimers(6), [0, 0, 1, 1], { thermostat: 'off', seed: 2 }, eng);
    await s.init();
    s.thermalize(300);
    for (let k = 0; k < 3; k++) await s.stepMD();
    const x = Float64Array.from(s.x), v = Float64Array.from(s.v), t = s.time;
    eng.failAt.add(eng.calls + 1);
    const info = await s.stepMD();
    expect(info.scfFailed).toBe(true);
    expect(Array.from(s.x)).toEqual(Array.from(x));
    expect(s.v[0]).toBeCloseTo(0.5 * v[0], 12);
    expect(s.time).toBe(t);
    await s.stepMD();
    expect(s.time).toBeGreaterThan(t);
    expect(s.scfFailures).toBe(1);
  });

  it('labels an unaided gentle collision spontaneous and a hard one a high-energy shot', async () => {
    const { s } = sim(twoDimers(6), [0, 0, 1, 1]);
    await s.init();
    expect(s.biasLabel(3)).toBe('spontaneous');
    expect(s.biasLabel(30)).toBe('high-energy');
  });

  it('thermalize gives the right temperature on average', async () => {
    const x: number[] = [];
    for (let k = 0; k < 40; k++) x.push(3 * (k % 4), 3 * Math.floor(k / 4) % 12, 3 * Math.floor(k / 16));
    const { s } = sim(x, new Array(40).fill(0), { seed: 11 });
    let sum = 0;
    for (let k = 0; k < 50; k++) { s.thermalize(300); sum += s.instantaneousTemperature(); }
    expect(sum / 50).toBeGreaterThan(270);
    expect(sum / 50).toBeLessThan(330);
    expect(KB).toBeCloseTo(0.0019872, 6);
  });
});

describe('bond perception', () => {
  const R = new Float64Array([0.76, 0.76, 0.31]);
  it('styles bonds by order and requires the geometry to agree', () => {
    const p = new BondPerceiver(3, R);
    const x = new Float64Array([0, 0, 0, 1.34, 0, 0, 1.0, 0.9, 0]);
    const out = p.update(x, [[0, 1, 1.95], [0, 2, 0.95], [1, 2, 0.4]], new Float64Array([-0.1, 0.05, 0.05]));
    const style = (i: number, j: number) => out.bonds.find((b) => b.i === i && b.j === j)?.style;
    expect(style(0, 1)).toBe('double');
    expect(style(0, 2)).toBe('single');
    expect(style(1, 2)).toBe('partial');
    expect(out.fragmentCharge.length).toBe(1);
    // a high bond order at a long distance is not drawn as a solid bond
    const far = new BondPerceiver(3, R).update(new Float64Array([0, 0, 0, 3.4, 0, 0, 0, 1.09, 0]), [[0, 1, 1.0]], new Float64Array(3));
    expect(far.bonds.find((b) => b.i === 0 && b.j === 1)?.style).not.toBe('single');
  });

  it('hysteresis keeps a bond that dips just below the drawing threshold', () => {
    const p = new BondPerceiver(2, new Float64Array([0.76, 0.76]));
    const x = new Float64Array([0, 0, 0, 1.6, 0, 0]);
    expect(p.update(x, [[0, 1, 0.6]], new Float64Array(2)).bonds[0].style).toBe('single');
    expect(p.update(x, [[0, 1, 0.5]], new Float64Array(2)).bonds[0].style).toBe('single');
    expect(p.update(x, [[0, 1, 0.4]], new Float64Array(2)).bonds[0].style).toBe('partial');
    // a fresh perceiver does not draw 0.5 as solid
    expect(new BondPerceiver(2, new Float64Array([0.76, 0.76])).update(x, [[0, 1, 0.5]], new Float64Array(2)).bonds[0].style).toBe('partial');
  });

  it('splits fragments and sums their charges', () => {
    const p = new BondPerceiver(4, new Float64Array([0.66, 0.31, 0.66, 0.31]));
    const x = new Float64Array([0, 0, 0, 0.97, 0, 0, 5, 0, 0, 5.97, 0, 0]);
    const out = p.update(x, [[0, 1, 0.95], [2, 3, 0.95]], new Float64Array([-0.9, -0.1, -0.4, 0.4]));
    expect(out.fragmentOf[0]).toBe(out.fragmentOf[1]);
    expect(out.fragmentOf[0]).not.toBe(out.fragmentOf[2]);
    expect(out.fragmentCharge[out.fragmentOf[0]]).toBeCloseTo(-1, 9);
    expect(out.fragmentCharge[out.fragmentOf[2]]).toBeCloseTo(0, 9);
  });
});

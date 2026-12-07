// Reaction Playground simulation core: integrators, thermostat, user forces and bookkeeping.
// Engine-agnostic: every step asks the engine for energy and gradient at the new positions.
// Units: Å, fs, amu, kcal/mol; velocities in Å/fs.
import { Engine, EngineError, EngineResult, SimSpec } from './engine';
import { Rng, makeRng, gaussian } from '../chem/3d/rng';

/** 1 kcal/mol/Å/amu in Å/fs². */
export const ACC = 4.184e-4;
/** Boltzmann constant in kcal/mol/K. */
export const KB = 0.0019872043;

export type ThermostatMode = 'off' | 'staged' | 'on';

export interface SimOptions {
  /** Time step (fs); 0.5 fs keeps hydrogen motion and bond breaking stable. */
  dt?: number;
  /** Target temperature (K) for the thermostat and thermal velocities. */
  temperature?: number;
  /**
   * 'staged' (default): NVE until the first close contact between fragments or the first bond change,
   * then a strong thermostat soaks up reaction heat. A thermostat that is on from the start would
   * damp a launched collision before the molecules meet.
   */
  thermostat?: ThermostatMode;
  /** Bussi thermostat time constant (fs). */
  tau?: number;
  /** Soft spherical wall radius (Å) around the starting centre of mass; 0 = no wall. */
  wallRadius?: number;
  wallK?: number;
  /** Largest force (kcal/mol/Å) any user force may apply to one atom. */
  forceCap?: number;
  seed?: number;
}

export interface PairRestraint {
  i: number;
  j: number;
  /** 'pull': harmonic spring whose rest length ramps from the start distance to `target` over `rampFs`. 'push': constant attraction of `force`. */
  kind: 'pull' | 'push';
  target?: number;
  rampFs?: number;
  /** Spring constant (kcal/mol/Å²) for 'pull'. */
  k?: number;
  /** Constant force (kcal/mol/Å) for 'push'. */
  force?: number;
  /** Released (inactive) once the engine's bond order between i and j reaches this (a bond to form). */
  releaseAtOrder?: number;
  /** Released once the bond order falls to this (a bond to break). */
  releaseBelowOrder?: number;
  /** Filled in when added: the distance at the moment the restraint was created and the time. */
  r0?: number;
  t0?: number;
  released?: boolean;
  /** True when the bond formed (or, for a break restraint, broke) while this restraint was still active. */
  formedWhilePulled?: boolean;
}

export interface DragSpring {
  atom: number;
  target: [number, number, number];
  k: number;
}

export interface StepInfo {
  time: number;
  potential: number;
  kinetic: number;
  temperature: number;
  biasEnergy: number;
  scfRetried: boolean;
  scfFailed: boolean;
  ms: number;
}

export class Simulation {
  readonly n: number;
  readonly x: Float64Array;
  readonly v: Float64Array;
  readonly mass: Float64Array;
  readonly opts: Required<SimOptions>;
  /** Fragment membership from the starting structure (index per atom), used for contact detection and the launcher. */
  fragmentOf: Int32Array;
  time = 0;
  steps = 0;
  result: EngineResult | null = null;
  potential = 0;
  restraints: PairRestraint[] = [];
  drag: DragSpring | null = null;
  /** Energy delivered to the atoms by user forces and restraints (kcal/mol), ∑ ½(F_old + F_new)·Δx. */
  work = 0;
  /** Largest restraint/drag energy seen (kcal/mol). */
  peakBias = 0;
  thermostatActive: boolean;
  scfFailures = 0;
  /** SCF failures in a row; after `maxScfFailuresInARow` the step throws instead of retrying forever. */
  private scfFailRun = 0;
  maxScfFailuresInARow = 20;
  /** Contact distance test: pair (i, j) on different fragments counts as in contact below this factor × (rᵢ + rⱼ). */
  contactFactor = 1.5;
  private covRadius: Float64Array;
  private rng: Rng;
  private fBias: Float64Array;
  private wallCentre: [number, number, number];
  private fireV: Float64Array | null = null;
  private fireDt = 0.1;
  private fireAlpha = 0.1;
  private fireGood = 0;

  constructor(
    private engine: Engine,
    readonly spec: SimSpec,
    x: Float64Array,
    mass: Float64Array,
    covRadius: Float64Array,
    fragmentOf: Int32Array,
    opts: SimOptions = {},
  ) {
    this.n = mass.length;
    this.x = Float64Array.from(x);
    this.v = new Float64Array(3 * this.n);
    this.mass = Float64Array.from(mass);
    this.covRadius = covRadius;
    this.fragmentOf = fragmentOf;
    this.opts = {
      dt: opts.dt ?? 0.5,
      temperature: opts.temperature ?? 300,
      thermostat: opts.thermostat ?? 'staged',
      tau: opts.tau ?? 50,
      wallRadius: opts.wallRadius ?? 0,
      wallK: opts.wallK ?? 10,
      forceCap: opts.forceCap ?? 50,
      seed: opts.seed ?? 1,
    };
    this.thermostatActive = this.opts.thermostat === 'on';
    this.rng = makeRng(this.opts.seed);
    this.fBias = new Float64Array(3 * this.n);
    this.wallCentre = this.centreOfMass();
  }

  /** Sends the system to the engine and computes the first gradient. */
  async init(): Promise<EngineResult> {
    this.result = await this.engine.setup(this.spec, this.x);
    this.potential = this.result.energy;
    this.biasForces(this.x, this.fBias);
    return this.result;
  }

  /**
   * Moves the run to another engine connection (after the engine restarted, or a fallback engine) and keeps
   * positions, velocities, time, restraints and work. The new engine starts without the old wavefunction.
   */
  async rebind(engine: Engine): Promise<void> {
    this.engine = engine;
    await this.init();
  }

  // ── geometry helpers

  centreOfMass(atoms?: number[]): [number, number, number] {
    const idx = atoms ?? [...Array(this.n).keys()];
    let mx = 0, my = 0, mz = 0, mt = 0;
    for (const i of idx) {
      const m = this.mass[i];
      mx += m * this.x[3 * i]; my += m * this.x[3 * i + 1]; mz += m * this.x[3 * i + 2]; mt += m;
    }
    return [mx / mt, my / mt, mz / mt];
  }

  distance(i: number, j: number, x: Float64Array = this.x): number {
    return Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
  }

  kinetic(): number {
    let k = 0;
    for (let i = 0; i < this.n; i++) {
      const m = this.mass[i];
      k += m * (this.v[3 * i] ** 2 + this.v[3 * i + 1] ** 2 + this.v[3 * i + 2] ** 2);
    }
    return (0.5 * k) / ACC;
  }

  /** Degrees of freedom with the centre-of-mass motion removed. */
  get dof(): number {
    return Math.max(1, 3 * this.n - 3);
  }

  instantaneousTemperature(): number {
    return (2 * this.kinetic()) / (this.dof * KB);
  }

  /** Smallest distance between atoms of different fragments, relative to the contact threshold (< 1 = in contact). */
  contactRatio(): number {
    let best = Infinity;
    for (let i = 0; i < this.n; i++) {
      for (let j = i + 1; j < this.n; j++) {
        if (this.fragmentOf[i] === this.fragmentOf[j]) continue;
        const r = this.distance(i, j) / (this.contactFactor * (this.covRadius[i] + this.covRadius[j]));
        if (r < best) best = r;
      }
    }
    return best;
  }

  // ── velocities

  /** Maxwell–Boltzmann velocities at temperature T for the given atoms (all by default), with each fragment's net momentum removed. */
  thermalize(T = this.opts.temperature, atoms?: number[]): void {
    const idx = atoms ?? [...Array(this.n).keys()];
    for (const i of idx) {
      const s = Math.sqrt((KB * T * ACC) / this.mass[i]);
      for (let d = 0; d < 3; d++) this.v[3 * i + d] = s * gaussian(this.rng);
    }
    for (const f of new Set(idx.map((i) => this.fragmentOf[i]))) this.removeMomentum(idx.filter((i) => this.fragmentOf[i] === f));
  }

  /** Removes the net linear momentum of the given atoms (all by default). */
  removeMomentum(atoms?: number[]): void {
    const idx = atoms ?? [...Array(this.n).keys()];
    let px = 0, py = 0, pz = 0, mt = 0;
    for (const i of idx) {
      const m = this.mass[i];
      px += m * this.v[3 * i]; py += m * this.v[3 * i + 1]; pz += m * this.v[3 * i + 2]; mt += m;
    }
    for (const i of idx) {
      this.v[3 * i] -= px / mt; this.v[3 * i + 1] -= py / mt; this.v[3 * i + 2] -= pz / mt;
    }
  }

  /**
   * Fires fragment B at fragment A. `energy` is the relative kinetic energy in the centre-of-mass frame
   * (kcal/mol). The shot travels along `direction` (default: from B's centre of mass toward A's, or from
   * B's aim atom toward A's aim atom), and B is first moved sideways so that its line of flight misses
   * A's centre by the impact parameter `impact` (Å). Total momentum stays zero.
   */
  launch(A: number[], B: number[], energy: number, o: { impact?: number; aim?: [number, number]; perp?: [number, number, number] } = {}): { vrel: number } {
    const cA = this.centreOfMass(A), cB = this.centreOfMass(B);
    let dir: number[];
    if (o.aim) {
      const [a, b] = o.aim;
      dir = [0, 1, 2].map((d) => this.x[3 * a + d] - this.x[3 * b + d]);
    } else dir = [0, 1, 2].map((d) => cA[d] - cB[d]);
    const L = Math.hypot(dir[0], dir[1], dir[2]) || 1;
    dir = dir.map((c) => c / L);
    if (o.impact !== undefined) {
      // Shift B sideways so the perpendicular miss distance equals `impact`. With `aim` the miss is measured
      // between the reactive atoms (so 0 keeps them facing); without it, between the centres of mass.
      const pA = o.aim ? [0, 1, 2].map((d) => this.x[3 * o.aim![0] + d]) : cA;
      const pB = o.aim ? [0, 1, 2].map((d) => this.x[3 * o.aim![1] + d]) : cB;
      const rel = [0, 1, 2].map((d) => pB[d] - pA[d]);
      const along = rel[0] * dir[0] + rel[1] * dir[1] + rel[2] * dir[2];
      let perp = o.perp ?? orthogonal(dir);
      const pd = perp[0] * dir[0] + perp[1] * dir[1] + perp[2] * dir[2];
      perp = perp.map((c, d) => c - pd * dir[d]) as [number, number, number];
      const pl = Math.hypot(perp[0], perp[1], perp[2]) || 1;
      const shift = [0, 1, 2].map((d) => along * dir[d] + (o.impact! * perp[d]) / pl - rel[d]);
      for (const i of B) for (let d = 0; d < 3; d++) this.x[3 * i + d] += shift[d];
    }
    const mA = A.reduce((s, i) => s + this.mass[i], 0), mB = B.reduce((s, i) => s + this.mass[i], 0);
    const mu = (mA * mB) / (mA + mB);
    const vrel = Math.sqrt((2 * energy * ACC) / mu);
    for (const i of A) for (let d = 0; d < 3; d++) this.v[3 * i + d] -= (vrel * mB * dir[d]) / (mA + mB);
    for (const i of B) for (let d = 0; d < 3; d++) this.v[3 * i + d] += (vrel * mA * dir[d]) / (mA + mB);
    return { vrel };
  }

  // ── user forces

  addRestraint(r: PairRestraint): PairRestraint {
    r.r0 = this.distance(r.i, r.j);
    r.t0 = this.time;
    r.released = false;
    this.restraints.push(r);
    return r;
  }

  /** Starts, moves or (with null) ends the drag spring. Releasing resets the grabbed atom's velocity to 0.5 T. */
  setDrag(d: DragSpring | null): void {
    if (!d && this.drag) {
      const a = this.drag.atom;
      this.drag = null;
      this.thermalize(0.5 * this.opts.temperature, [a]);
      return;
    }
    this.drag = d;
  }

  /** User and restraint forces into f (overwritten); returns the spring energy of pulls and drags (push and wall excluded). */
  private biasForces(x: Float64Array, f: Float64Array): number {
    f.fill(0);
    let e = 0;
    const cap = this.opts.forceCap;
    for (const r of this.restraints) {
      if (r.released) continue;
      const i = r.i, j = r.j;
      const dx = x[3 * i] - x[3 * j], dy = x[3 * i + 1] - x[3 * j + 1], dz = x[3 * i + 2] - x[3 * j + 2];
      const d = Math.max(Math.hypot(dx, dy, dz), 1e-6);
      let mag: number; // force pulling i toward j (positive = attract)
      if (r.kind === 'push') {
        // a constant pull has no meaningful "spring energy"; what it delivers shows up in `work`
        mag = Math.min(r.force ?? 11.5, cap);
      } else {
        const lam = r.rampFs ? Math.min(1, (this.time - (r.t0 ?? 0)) / r.rampFs) : 1;
        const rest = (r.r0 ?? d) + ((r.target ?? d) - (r.r0 ?? d)) * lam;
        const k = r.k ?? 161;
        mag = k * (d - rest);
        if (Math.abs(mag) > cap) {
          const d0 = cap / k;
          e += 0.5 * k * d0 * d0 + cap * (Math.abs(d - rest) - d0);
          mag = Math.sign(mag) * cap;
        } else e += 0.5 * k * (d - rest) ** 2;
      }
      const s = mag / d;
      f[3 * i] -= s * dx; f[3 * i + 1] -= s * dy; f[3 * i + 2] -= s * dz;
      f[3 * j] += s * dx; f[3 * j + 1] += s * dy; f[3 * j + 2] += s * dz;
    }
    if (this.drag) {
      const a = this.drag.atom, t = this.drag.target, k = this.drag.k;
      const dx = t[0] - x[3 * a], dy = t[1] - x[3 * a + 1], dz = t[2] - x[3 * a + 2];
      const d = Math.hypot(dx, dy, dz);
      let mag = k * d;
      if (mag > cap) {
        const d0 = cap / k;
        e += 0.5 * k * d0 * d0 + cap * (d - d0);
        mag = cap;
      } else e += 0.5 * k * d * d;
      if (d > 1e-9) {
        f[3 * a] += (mag * dx) / d; f[3 * a + 1] += (mag * dy) / d; f[3 * a + 2] += (mag * dz) / d;
      }
    }
    return e;
  }

  private wallForces(x: Float64Array, f: Float64Array): number {
    const R = this.opts.wallRadius;
    if (!R) return 0;
    let e = 0;
    const c = this.wallCentre, k = this.opts.wallK;
    for (let i = 0; i < this.n; i++) {
      const dx = x[3 * i] - c[0], dy = x[3 * i + 1] - c[1], dz = x[3 * i + 2] - c[2];
      const r = Math.hypot(dx, dy, dz);
      if (r <= R) continue;
      e += 0.5 * k * (r - R) ** 2;
      const s = (-k * (r - R)) / r;
      f[3 * i] += s * dx; f[3 * i + 1] += s * dy; f[3 * i + 2] += s * dz;
    }
    return e;
  }

  // ── integrators

  /**
   * One velocity-Verlet MD step (dt fs). On an SCF failure the step is undone and velocities are halved
   * ("freeze and damp"), so the run can continue.
   */
  async stepMD(): Promise<StepInfo> {
    if (!this.result) await this.init();
    const dt = this.opts.dt, n3 = 3 * this.n;
    const g = this.result!.gradient;
    const fOld = Float64Array.from(this.fBias);
    const wall = new Float64Array(n3);
    this.wallForces(this.x, wall);
    const x0 = Float64Array.from(this.x), v0 = Float64Array.from(this.v);
    for (let k = 0; k < n3; k++) {
      const a = (ACC * (-g[k] + fOld[k] + wall[k])) / this.mass[(k / 3) | 0];
      this.v[k] += 0.5 * dt * a;
      this.x[k] += dt * this.v[k];
    }
    let res: EngineResult;
    try {
      res = await this.engine.compute(this.x);
    } catch (e) {
      if (!(e instanceof EngineError) || e.code !== 'scf_failed') throw e;
      this.x.set(x0);
      for (let k = 0; k < n3; k++) this.v[k] = 0.5 * v0[k];
      this.scfFailures++;
      if (++this.scfFailRun >= this.maxScfFailuresInARow) {
        throw new EngineError('scf_failed', `the SCF failed ${this.scfFailRun} times in a row; try another spin state, medium or electronic temperature`);
      }
      return this.info(true, false, 0);
    }
    this.scfFailRun = 0;
    this.time += dt;
    this.steps++;
    const bias = this.biasForces(this.x, this.fBias);
    wall.fill(0);
    this.wallForces(this.x, wall);
    for (let k = 0; k < n3; k++) {
      const a = (ACC * (-res.gradient[k] + this.fBias[k] + wall[k])) / this.mass[(k / 3) | 0];
      this.v[k] += 0.5 * dt * a;
      this.work += 0.5 * (fOld[k] + this.fBias[k]) * (this.x[k] - x0[k]);
    }
    this.result = res;
    this.potential = res.energy;
    this.peakBias = Math.max(this.peakBias, bias);
    this.updateRestraints(res);
    if (this.opts.thermostat === 'staged' && !this.thermostatActive && this.contactRatio() < 1) this.thermostatActive = true;
    if (this.thermostatActive) this.bussi(dt);
    this.removeMomentum();
    return this.info(false, res.scfRetried, res.ms, bias);
  }

  /** Releases restraints whose bond has formed according to the engine's bond orders. */
  private updateRestraints(res: EngineResult): void {
    for (const r of this.restraints) {
      if (r.released || (r.releaseAtOrder === undefined && r.releaseBelowOrder === undefined)) continue;
      const a = Math.min(r.i, r.j), b = Math.max(r.i, r.j);
      const bo = res.bonds.find((t) => t[0] === a && t[1] === b)?.[2] ?? 0;
      if ((r.releaseAtOrder !== undefined && bo >= r.releaseAtOrder) || (r.releaseBelowOrder !== undefined && bo <= r.releaseBelowOrder)) {
        r.released = true;
        r.formedWhilePulled = true;
      }
    }
  }

  /** Bussi–Donadio–Parrinello stochastic velocity rescaling toward the target temperature. */
  private bussi(dt: number): void {
    const K = this.kinetic();
    if (K <= 0) return;
    const nf = this.dof;
    const Kt = 0.5 * nf * KB * this.opts.temperature;
    const c = Math.exp(-dt / this.opts.tau);
    const r1 = gaussian(this.rng);
    let s = 0;
    for (let i = 1; i < nf; i++) s += gaussian(this.rng) ** 2;
    const Knew = c * K + ((1 - c) * Kt * (r1 * r1 + s)) / nf + 2 * r1 * Math.sqrt((c * (1 - c) * K * Kt) / nf);
    const scale = Math.sqrt(Math.max(Knew, 0) / K);
    for (let k = 0; k < this.v.length; k++) this.v[k] *= scale;
  }

  /**
   * One FIRE minimisation step ("Relax" mode). Positions move downhill on the engine surface plus user
   * forces; each atom moves at most 0.1 Å per step. Returns the largest remaining force (kcal/mol/Å).
   */
  async stepRelax(): Promise<StepInfo & { maxForce: number }> {
    if (!this.result) await this.init();
    const n3 = 3 * this.n;
    if (!this.fireV) this.fireV = new Float64Array(n3);
    const F = new Float64Array(n3);
    const wall = new Float64Array(n3);
    this.wallForces(this.x, wall);
    for (let k = 0; k < n3; k++) F[k] = -this.result!.gradient[k] + this.fBias[k] + wall[k];
    const V = this.fireV;
    let P = 0, vn = 0, fn = 0;
    for (let k = 0; k < n3; k++) { P += F[k] * V[k]; vn += V[k] * V[k]; fn += F[k] * F[k]; }
    vn = Math.sqrt(vn); fn = Math.sqrt(fn) || 1e-12;
    if (P > 0) {
      for (let k = 0; k < n3; k++) V[k] = (1 - this.fireAlpha) * V[k] + (this.fireAlpha * vn * F[k]) / fn;
      if (++this.fireGood > 5) { this.fireDt = Math.min(this.fireDt * 1.1, 1.0); this.fireAlpha *= 0.99; }
    } else {
      V.fill(0);
      this.fireDt *= 0.5;
      this.fireAlpha = 0.1;
      this.fireGood = 0;
    }
    const dt = this.fireDt;
    for (let k = 0; k < n3; k++) V[k] += dt * F[k];
    const step = new Float64Array(n3);
    for (let i = 0; i < this.n; i++) {
      let sx = dt * V[3 * i], sy = dt * V[3 * i + 1], sz = dt * V[3 * i + 2];
      const L = Math.hypot(sx, sy, sz);
      if (L > 0.1) { sx *= 0.1 / L; sy *= 0.1 / L; sz *= 0.1 / L; }
      step[3 * i] = sx; step[3 * i + 1] = sy; step[3 * i + 2] = sz;
    }
    const x0 = Float64Array.from(this.x);
    const fOld = Float64Array.from(this.fBias);
    for (let k = 0; k < n3; k++) this.x[k] += step[k];
    let res: EngineResult;
    try {
      res = await this.engine.compute(this.x);
    } catch (e) {
      if (!(e instanceof EngineError) || e.code !== 'scf_failed') throw e;
      this.x.set(x0);
      V.fill(0);
      this.fireDt *= 0.5;
      this.scfFailures++;
      if (++this.scfFailRun >= this.maxScfFailuresInARow) {
        throw new EngineError('scf_failed', `the SCF failed ${this.scfFailRun} times in a row; try another spin state, medium or electronic temperature`);
      }
      return { ...this.info(true, false, 0), maxForce: NaN };
    }
    this.scfFailRun = 0;
    this.steps++;
    const bias = this.biasForces(this.x, this.fBias);
    for (let k = 0; k < n3; k++) this.work += 0.5 * (fOld[k] + this.fBias[k]) * (this.x[k] - x0[k]);
    this.result = res;
    this.potential = res.energy;
    this.peakBias = Math.max(this.peakBias, bias);
    this.updateRestraints(res);
    wall.fill(0);
    this.wallForces(this.x, wall);
    let maxForce = 0;
    for (let i = 0; i < this.n; i++) {
      const fx = -res.gradient[3 * i] + this.fBias[3 * i] + wall[3 * i];
      const fy = -res.gradient[3 * i + 1] + this.fBias[3 * i + 1] + wall[3 * i + 1];
      const fz = -res.gradient[3 * i + 2] + this.fBias[3 * i + 2] + wall[3 * i + 2];
      maxForce = Math.max(maxForce, Math.hypot(fx, fy, fz));
    }
    return { ...this.info(false, res.scfRetried, res.ms, bias), maxForce };
  }

  private info(scfFailed: boolean, scfRetried: boolean, ms: number, biasEnergy = 0): StepInfo {
    return {
      time: this.time,
      potential: this.potential,
      kinetic: this.kinetic(),
      temperature: this.instantaneousTemperature(),
      biasEnergy,
      scfRetried,
      scfFailed,
      ms,
    };
  }

  /**
   * How the current outcome came about, for the honesty label:
   * 'forced' if any bond formed while its restraint was still pulling, 'assisted' if user forces did
   * work but released before bonds formed, 'high-energy' for an unaided shot above 10 kcal/mol, else 'spontaneous'.
   */
  biasLabel(launchEnergy = 0): 'spontaneous' | 'assisted' | 'forced' | 'high-energy' {
    if (this.restraints.some((r) => r.formedWhilePulled)) return 'forced';
    if (this.restraints.length || Math.abs(this.work) > 0.5 || this.peakBias > 0.5) return 'assisted';
    if (launchEnergy > 10) return 'high-energy';
    return 'spontaneous';
  }
}

function orthogonal(d: number[]): [number, number, number] {
  const a = Math.abs(d[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  return [d[1] * a[2] - d[2] * a[1], d[2] * a[0] - d[0] * a[2], d[0] * a[1] - d[1] * a[0]];
}

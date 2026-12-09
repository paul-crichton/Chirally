// Engines answer one question for the simulation core: energy, gradient, bond orders and charges at
// given positions. RemoteEngine talks to the local Python service (engine/chirally_engine.py).
// Units: Å, kcal/mol, kcal/mol/Å.

export type Solvent = 'water' | null;
export type Method = 'GFN2-xTB' | 'GFN1-xTB';

export interface SimSpec {
  numbers: number[];
  charge: number;
  /** Number of unpaired electrons (0 singlet, 1 doublet, 2 triplet). */
  uhf: number;
  solvent: Solvent;
  /** Electronic temperature (K), fixed for the whole trajectory. */
  etemp: number;
  method: Method;
}

export interface EngineResult {
  energy: number;
  gradient: Float64Array;
  /** Wiberg bond orders ≥ 0.1 as [i, j, order] with i < j. */
  bonds: [number, number, number][];
  charges: Float64Array;
  scfRetried: boolean;
  /** Time spent in the engine (ms). */
  ms: number;
}

export interface Engine {
  /** Short human-readable description, e.g. "GFN2-xTB (tblite 0.8.0) on this Mac". */
  readonly label: string;
  setup(spec: SimSpec, x: Float64Array): Promise<EngineResult>;
  compute(x: Float64Array): Promise<EngineResult>;
  close(): void;
}

export interface PathOptions {
  /** Points on the path including both ends (5–41; default 21). */
  images?: number;
  /** Relax both ends before building the path (they should be minima). */
  relaxEnds?: boolean;
  /** Convergence: largest force perpendicular to the path, kcal/mol/Å. */
  fmax?: number;
  maxIter?: number;
}

export interface PathProgress {
  /** relax the ends → scan along the bonds that change (or idpp without any) → neb band → climb to the saddle. */
  stage: 'relax' | 'scan' | 'idpp' | 'neb' | 'climb';
  iter?: number;
  /** Scan points planned (stage "scan"). */
  of?: number;
  /** Absolute energies (kcal/mol) of every image so far. */
  energies?: number[];
  fmax?: number;
  climbing?: number | null;
}

/** A minimum-energy path (climbing-image NEB) between two structures with the same atom order. */
export interface PathResult {
  /** Absolute energies (kcal/mol), one per image. */
  energies: number[];
  images: Float64Array[];
  bonds: [number, number, number][][];
  charges: Float64Array[];
  converged: boolean;
  iterations: number;
  fmax: number;
  /** The image refined to a saddle point (the path's highest point). */
  climbing: number | null;
  /** Bonds that drive the path, [i, j, +1 forming | −1 breaking]; empty when none change. */
  drive: [number, number, number][];
  /** How the path was built: a relaxed scan along the bonds that change, or (none change) an elastic band. */
  kind: 'scan' | 'neb';
  scfFailures: number;
  ms: number;
}

export interface RefineProgress {
  /** relax the ends at the new level → climb to its saddle → energies of the path points at that level. */
  stage: 'relax' | 'scan' | 'climb' | 'profile';
  iter?: number;
  of?: number;
  fmax?: number;
}

/** A barrier recomputed at a better level than GFN2-xTB, starting from a GFN2 path. */
export interface RefineResult {
  level: string;
  /** Long label for the level of theory, e.g. "Egret-1t (machine-learned, trained on transition states)". */
  label: string;
  /** E(saddle) − E(reactant end), kcal/mol: potential energy, no zero-point or thermal correction. */
  barrier: number;
  /** E(product end) − E(reactant end), kcal/mol. */
  reaction: number;
  converged: boolean;
  /** saddle: a converged saddle point; scan: no climb converged, so the barrier is the scan maximum. */
  method: 'saddle' | 'scan' | 'climb';
  fmax: number;
  saddle: Float64Array;
  reactant: Float64Array;
  product: Float64Array;
  /** Energy of each GFN2 path point at the new level, relative to the relaxed reactant (kcal/mol). */
  profile: number[];
  ms: number;
}

export interface BdeProgress {
  /** relax the molecule → GFN2 screen of each X–H → recompute the weakest at the refinement level. */
  stage: 'molecule' | 'screen' | 'refine';
  iter?: number;
  of?: number;
}

/** One X–H bond: the heavy atom, the hydrogen removed, and E(radical) + E(H) − E(molecule) in kcal/mol. */
export interface BdeSite {
  atom: number;
  hydrogen: number;
  /** GFN2-xTB screen: rough, for picking candidates only. */
  gfn2: number;
  /** At the refinement level (electronic energy, no zero-point correction); null when not refined. */
  refined: number | null;
  /** A hydrogen moved onto the radical centre while it relaxed, so this is not that bond's radical: left out. */
  rearranged: boolean;
}

export interface BdeResult {
  /** Weakest first by the GFN2 screen. */
  sites: BdeSite[];
  level: string | null;
  label: string | null;
  ms: number;
}

export class EngineError extends Error {
  constructor(public code: string, message: string) {
    super(message);
    this.name = 'EngineError';
  }
}

interface WireResult {
  op: 'result' | 'error' | 'hello' | 'progress' | 'path' | 'refined' | 'bde';
  id?: number;
  energy?: number;
  gradient?: number[];
  bonds?: [number, number, number][];
  charges?: number[];
  scf?: { retried: boolean };
  ms?: number;
  code?: string;
  message?: string;
  engineVersion?: string;
  maxAtoms?: number;
  methods?: string[];
  jobs?: string[];
  // path jobs
  stage?: PathProgress['stage'] | RefineProgress['stage'] | BdeProgress['stage'];
  iter?: number;
  energies?: number[];
  fmax?: number;
  climbing?: number | null;
  images?: number[][];
  converged?: boolean;
  iterations?: number;
  scfFailures?: number;
  of?: number;
  drive?: [number, number, number][];
  kind?: 'scan' | 'neb';
  refine?: string[];
  // refinement
  level?: string;
  label?: string;
  barrier?: number;
  reaction?: number;
  saddle?: number[];
  reactant?: number[];
  product?: number[];
  profile?: number[];
  method?: string;
  sites?: BdeSite[];
}

function toResult(m: WireResult): EngineResult {
  return {
    energy: m.energy ?? NaN,
    gradient: Float64Array.from(m.gradient ?? []),
    bonds: m.bonds ?? [],
    charges: Float64Array.from(m.charges ?? []),
    scfRetried: !!m.scf?.retried,
    ms: m.ms ?? 0,
  };
}

/** Default engine address: same-origin /engine (proxied by Vite in development). */
export function defaultEngineUrl(loc: Location = window.location): string {
  return `${loc.protocol === 'https:' ? 'wss' : 'ws'}://${loc.host}/engine`;
}

export class RemoteEngine implements Engine {
  label = 'GFN2-xTB (local engine)';
  maxAtoms = 200;
  /** Methods the engine offers (e.g. GFN2-xTB, and g-xTB on a server built with it). */
  methods: string[] = ['GFN2-xTB'];
  /** Background jobs the engine runs (e.g. "neb"); empty on engines from before Phase 5. */
  jobs: string[] = [];
  /** Levels the engine can refine a path's barrier at (e.g. "Egret-1t"); empty when none is installed. */
  refineLevels: string[] = [];
  private id = 0;
  private pending = new Map<number, { resolve: (m: WireResult) => void; reject: (e: Error) => void; progress?: (m: WireResult) => void }>();
  private closed = false;

  private constructor(private ws: WebSocket) {
    ws.onmessage = (ev) => {
      let m: WireResult;
      try {
        m = JSON.parse(String(ev.data));
      } catch {
        return;
      }
      const p = m.id !== undefined ? this.pending.get(m.id) : undefined;
      if (!p) return;
      if (m.op === 'progress') { p.progress?.(m); return; }
      this.pending.delete(m.id!);
      if (m.op === 'error') p.reject(new EngineError(m.code ?? 'error', m.message ?? 'engine error'));
      else p.resolve(m);
    };
    ws.onclose = () => {
      this.closed = true;
      for (const p of this.pending.values()) p.reject(new EngineError('closed', 'the engine connection closed'));
      this.pending.clear();
    };
  }

  /** Opens a connection and performs the hello handshake; rejects within `timeoutMs` if nothing answers. */
  static connect(url: string, token?: string, timeoutMs = 3000): Promise<RemoteEngine> {
    return new Promise((resolve, reject) => {
      let ws: WebSocket;
      try {
        ws = new WebSocket(url);
      } catch (e) {
        reject(new EngineError('unreachable', String(e)));
        return;
      }
      const timer = setTimeout(() => {
        ws.close();
        reject(new EngineError('unreachable', 'no engine answered at ' + url));
      }, timeoutMs);
      ws.onerror = () => {
        clearTimeout(timer);
        reject(new EngineError('unreachable', 'no engine answered at ' + url));
      };
      ws.onopen = () => ws.send(JSON.stringify({ op: 'hello', token }));
      ws.onmessage = (ev) => {
        clearTimeout(timer);
        const m = JSON.parse(String(ev.data)) as WireResult;
        if (m.op !== 'hello') {
          ws.close();
          reject(new EngineError(m.code ?? 'handshake', m.message ?? 'unexpected engine reply'));
          return;
        }
        const eng = new RemoteEngine(ws);
        eng.label = `GFN2-xTB (tblite ${m.engineVersion ?? '?'}, local engine)`;
        eng.maxAtoms = m.maxAtoms ?? 200;
        eng.methods = m.methods ?? ['GFN2-xTB'];
        eng.jobs = m.jobs ?? [];
        eng.refineLevels = m.refine ?? [];
        resolve(eng);
      };
    });
  }

  private send(msg: Record<string, unknown>, progress?: (m: WireResult) => void): { id: number; done: Promise<WireResult> } {
    const id = ++this.id;
    if (this.closed) return { id, done: Promise.reject(new EngineError('closed', 'the engine connection is closed')) };
    const done = new Promise<WireResult>((resolve, reject) => {
      this.pending.set(id, { resolve, reject, progress });
      this.ws.send(JSON.stringify({ ...msg, id }));
    });
    return { id, done };
  }

  private request(msg: Record<string, unknown>): Promise<EngineResult> {
    return this.send(msg).done.then(toResult);
  }

  setup(spec: SimSpec, x: Float64Array): Promise<EngineResult> {
    return this.request({ op: 'setup', ...spec, positions: Array.from(x) });
  }

  compute(x: Float64Array): Promise<EngineResult> {
    return this.request({ op: 'compute', positions: Array.from(x) });
  }

  /**
   * Finds a minimum-energy path on the engine's path queue (it does not block this connection's dynamics):
   * a relaxed scan along the bonds that change with its top refined to a saddle point, or an elastic band
   * when no bond changes. `reactant` and `product` must have the same atom order; see `pathEndpoints`.
   */
  path(spec: SimSpec, reactant: Float64Array, product: Float64Array, opts: PathOptions = {},
    onProgress?: (p: PathProgress) => void): { result: Promise<PathResult>; cancel: () => void } {
    const { id, done } = this.send({ op: 'neb', ...spec, reactant: Array.from(reactant), product: Array.from(product), ...opts },
      (m) => onProgress?.({ stage: (m.stage as PathProgress['stage']) ?? 'neb', iter: m.iter, of: m.of, energies: m.energies, fmax: m.fmax, climbing: m.climbing }));
    const result = done.then((m): PathResult => ({
      energies: m.energies ?? [],
      images: (m.images ?? []).map((x) => Float64Array.from(x)),
      bonds: (m.bonds as unknown as [number, number, number][][]) ?? [],
      charges: ((m.charges as unknown as number[][]) ?? []).map((q) => Float64Array.from(q)),
      converged: !!m.converged,
      iterations: m.iterations ?? 0,
      fmax: m.fmax ?? NaN,
      climbing: m.climbing ?? null,
      drive: m.drive ?? [],
      kind: m.kind ?? 'neb',
      scfFailures: m.scfFailures ?? 0,
      ms: m.ms ?? 0,
    }));
    return { result, cancel: () => { if (!this.closed) this.ws.send(JSON.stringify({ op: 'cancel', job: id })); } };
  }

  /**
   * Recomputes a path's barrier at `level` (from `refineLevels`): relaxes both ends and climbs from the GFN2
   * saddle to that level's saddle, on the engine's path queue. Neutral closed-shell molecules only for Egret-1t.
   */
  refine(level: string, spec: Pick<SimSpec, 'numbers' | 'charge' | 'uhf'>, path: PathResult,
    onProgress?: (p: RefineProgress) => void): { result: Promise<RefineResult>; cancel: () => void } {
    const { id, done } = this.send({
      op: 'refine', level, numbers: spec.numbers, charge: spec.charge, uhf: spec.uhf,
      images: path.images.map((x) => Array.from(x)), climbing: path.climbing, drive: path.drive,
    }, (m) => onProgress?.({ stage: (m.stage as RefineProgress['stage']) ?? 'climb', iter: m.iter, of: m.of, fmax: m.fmax }));
    const result = done.then((m): RefineResult => ({
      level: m.level ?? level,
      label: m.label ?? level,
      barrier: m.barrier ?? NaN,
      reaction: m.reaction ?? NaN,
      converged: !!m.converged,
      method: (m.method as RefineResult['method']) ?? 'saddle',
      fmax: m.fmax ?? NaN,
      saddle: Float64Array.from(m.saddle ?? []),
      reactant: Float64Array.from(m.reactant ?? []),
      product: Float64Array.from(m.product ?? []),
      profile: m.profile ?? [],
      ms: m.ms ?? 0,
    }));
    return { result, cancel: () => { if (!this.closed) this.ws.send(JSON.stringify({ op: 'cancel', job: id })); } };
  }

  /**
   * X–H bond strengths of one neutral closed-shell molecule (numbers and 3D positions): a GFN2-xTB screen of
   * every atom carrying hydrogens, then the `top` weakest recomputed at `level` (e.g. "OrbMol-v2"), if given.
   */
  bde(numbers: number[], x: Float64Array, level: string | null, top = 3,
    onProgress?: (p: BdeProgress) => void): { result: Promise<BdeResult>; cancel: () => void } {
    const { id, done } = this.send({ op: 'bde', numbers, positions: Array.from(x), charge: 0, uhf: 0, level, top },
      (m) => onProgress?.({ stage: (m.stage as BdeProgress['stage']) ?? 'screen', iter: m.iter, of: m.of }));
    const result = done.then((m): BdeResult => ({ sites: m.sites ?? [], level: m.level ?? null, label: m.label ?? null, ms: m.ms ?? 0 }));
    return { result, cancel: () => { if (!this.closed) this.ws.send(JSON.stringify({ op: 'cancel', job: id })); } };
  }

  close(): void {
    this.closed = true;
    this.ws.close();
  }
}

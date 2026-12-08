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

export class EngineError extends Error {
  constructor(public code: string, message: string) {
    super(message);
    this.name = 'EngineError';
  }
}

interface WireResult {
  op: 'result' | 'error' | 'hello' | 'progress' | 'path';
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
  stage?: PathProgress['stage'];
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
      (m) => onProgress?.({ stage: m.stage ?? 'neb', iter: m.iter, of: m.of, energies: m.energies, fmax: m.fmax, climbing: m.climbing }));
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

  close(): void {
    this.closed = true;
    this.ws.close();
  }
}

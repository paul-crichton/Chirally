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

export class EngineError extends Error {
  constructor(public code: string, message: string) {
    super(message);
    this.name = 'EngineError';
  }
}

interface WireResult {
  op: 'result' | 'error' | 'hello';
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
  private id = 0;
  private pending = new Map<number, { resolve: (r: EngineResult) => void; reject: (e: Error) => void }>();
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
      this.pending.delete(m.id!);
      if (m.op === 'error') p.reject(new EngineError(m.code ?? 'error', m.message ?? 'engine error'));
      else p.resolve(toResult(m));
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
        resolve(eng);
      };
    });
  }

  private request(msg: Record<string, unknown>): Promise<EngineResult> {
    if (this.closed) return Promise.reject(new EngineError('closed', 'the engine connection is closed'));
    const id = ++this.id;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.ws.send(JSON.stringify({ ...msg, id }));
    });
  }

  setup(spec: SimSpec, x: Float64Array): Promise<EngineResult> {
    return this.request({ op: 'setup', ...spec, positions: Array.from(x) });
  }

  compute(x: Float64Array): Promise<EngineResult> {
    return this.request({ op: 'compute', positions: Array.from(x) });
  }

  close(): void {
    this.closed = true;
    this.ws.close();
  }
}

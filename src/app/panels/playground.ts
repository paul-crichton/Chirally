// Reaction Playground panel: draw or pick molecules, relax or collide them with live GFN2-xTB from the
// local engine, and watch bonds form and break. Results carry honesty labels (engine, medium, bias).
import type { App } from '../app';
import { h, svgEl, toast } from '../dom';
import { ICONS } from '../icons';
import { embed3D } from '../../chem/3d/index';
import { RemoteEngine, EngineError, defaultEngineUrl, Solvent, PathResult, PathProgress, RefineProgress, RefineResult } from '../../sim/engine';
import { pathEndpoints } from '../../sim/path';
import { Simulation, KB } from '../../sim/core';
import { BondPerceiver, Perception } from '../../sim/bonds';
import { PlaygroundSystem, systemFromMol, spinChoices, placeFacing, solvate, cloneSystem, groupOf } from '../../sim/scene';
import { relaxFragments, startCollision, defaultEtemp } from '../../sim/run';
import { PRESETS, Preset, buildPreset, presetSteering } from '../../sim/presets';
import { Steering, arrowSteering, steerTarget } from '../../sim/steer';
import { frameProduct, heavyAtomMol, FrameProduct } from '../../sim/perceive';
import { arrowGroups, placeStep, MechanismResult } from '../../doc/mechanism';
import { insertMol } from '../../doc/document';
import { Mol } from '../../chem/mol';
import { PlaygroundView } from '../../sim/view';
import { BondStrengthsBox } from './bondStrengths';

const ENGINE_COMMAND = 'uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/chirally_engine.py';
const MAX_SIM_FS = 5000;
const ENGINE_URL_KEY = 'chirally.playground.engineUrl';
const ENGINE_TOKEN_KEY = 'chirally.playground.engineToken';

/** Saved engine address (e.g. wss://server.local/engine), or '' for this page's own /engine. */
function savedEngineUrl(): string {
  try { return localStorage.getItem(ENGINE_URL_KEY) ?? ''; } catch { return ''; }
}
/** Token the saved engine expects (CHIRALLY_ENGINE_TOKEN on the server), or ''. */
function savedEngineToken(): string {
  try { return localStorage.getItem(ENGINE_TOKEN_KEY) ?? ''; } catch { return ''; }
}
function saveEngine(url: string, token: string): void {
  try {
    if (url) localStorage.setItem(ENGINE_URL_KEY, url); else localStorage.removeItem(ENGINE_URL_KEY);
    if (url && token) localStorage.setItem(ENGINE_TOKEN_KEY, token); else localStorage.removeItem(ENGINE_TOKEN_KEY);
  } catch { /* storage blocked: the setting lasts until reload */ }
}
const STEP_BUDGET_MS = 14;

type Mode = 'idle' | 'relax' | 'collide';
/** `base` is the system as drawn or built; `sys` is base plus any explicit waters, and is what runs. */
type Scene = {
  base: PlaygroundSystem; sys: PlaygroundSystem; preset: Preset | null; target: [number, number] | null;
  /** Distance (Å) the reactive atoms are placed apart (presets and arrow-steered drawings). */
  distance?: number;
  /** Bonds the curved arrows (or the preset) pull together. */
  steer?: Steering | null;
  /** Drawing atom id of each system atom (-1 for hydrogens and added waters), for sending products back. */
  docIds?: Int32Array;
  /** Reactant SMILES for presets (the left side of the scheme sent to the canvas). */
  reactants?: string;
  relaxedFor?: string; startX?: Float64Array;
};
/** The structure the simulation currently shows, and since when (fs). */
type Product = { key: string; fp: FrameProduct; since: number; label: string };
/** One step of a multistep reaction profile. */
type ChainStep = { from: string; to: string; res: PathResult; refined: RefineResult | null };
/** An energy profile being computed or shown: the path, the image on screen and its bonds. */
type PathState = {
  job: { cancel: () => void } | null;
  res: PathResult | null;
  /** Live energies while the NEB runs. */
  live: number[] | null;
  k: number;
  status: string;
  medium: string;
  /** Barrier refinement at a better level, once asked for. */
  ref: { job: { cancel: () => void } | null; res: RefineResult | null; status: string } | null;
  /** Measured barrier for this reaction, shown beside a refined one for information. */
  reference?: Preset['reference'];
  /** This profile's entry in the multistep chain, once computed. */
  step?: ChainStep;
};

export class PlaygroundPanel {
  el: HTMLElement;
  private engine: RemoteEngine | null = null;
  private connecting: Promise<RemoteEngine | null> | null = null;
  private view: PlaygroundView | null = null;
  private canvas: HTMLCanvasElement;
  private plot: HTMLCanvasElement;
  private statusEl: HTMLElement;
  private stripEl: HTMLElement;
  private noteEl: HTMLElement;
  private engineEl: HTMLElement;
  private presetSel: HTMLSelectElement;
  private mediumSel: HTMLSelectElement;
  private spinSel: HTMLSelectElement;
  private watersSel: HTMLSelectElement;
  private tempIn: HTMLInputElement;
  private energyIn: HTMLInputElement;
  private energyOut: HTMLElement;
  private impactIn: HTMLInputElement;
  private impactOut: HTMLElement;
  private pushCb: HTMLInputElement;
  private steerCb: HTMLInputElement;
  private breakCb: HTMLInputElement;
  private steerRow: HTMLElement;
  private resultEl: HTMLElement;
  private product: Product | null = null;
  /** First structure perceived in this run: a profile is offered once the simulation shows something else. */
  private startSmiles: string | null = null;
  /** Energy profiles joined into a multistep reaction: each step starts where the previous one ended (same SMILES). */
  private chain: ChainStep[] = [];
  private path: PathState | null = null;
  private pathEl: HTMLElement;
  private pathPlot: HTMLCanvasElement;
  private pathSlider: HTMLInputElement;
  private pathInfo: HTMLElement;
  private pathPlayBtn: HTMLButtonElement;
  private pathTimer = 0;
  private runBtn: HTMLButtonElement;
  private scene: Scene | null = null;
  private sim: Simulation | null = null;
  private perceiver: BondPerceiver | null = null;
  private perception: Perception | null = null;
  private mode: Mode = 'idle';
  private running = false;
  private launchEnergy = 0;
  private trace: { t: number; e: number; b: number }[] = [];
  private e0 = 0;
  private rate = 0;
  private relaxConverged = false;
  /** The engine connection closed under the current run; Resume moves the run to a new connection. */
  private engineLost = false;

  constructor(private app: App) {
    this.canvas = h('canvas', { class: 'pg-canvas', 'aria-label': 'Reaction Playground — drag empty space to rotate, drag an atom to pull it, scroll to zoom' }) as HTMLCanvasElement;
    this.plot = h('canvas', { class: 'pg-plot', 'aria-hidden': 'true' }) as HTMLCanvasElement;
    this.engineEl = h('div', { class: 'pg-engine small' }, 'Engine: not connected');
    this.statusEl = h('div', { class: 'pg-hud small' });
    this.stripEl = h('div', { class: 'pg-strip small' });
    this.noteEl = h('p', { class: 'pg-note small muted' });

    this.presetSel = h('select', { class: 'input input-small', 'aria-label': 'Experiment' },
      ...PRESETS.map((p) => h('option', { value: p.id }, p.title))) as HTMLSelectElement;
    this.presetSel.addEventListener('change', () => this.loadPreset(this.presetSel.value));
    this.mediumSel = h('select', { class: 'input input-small', 'aria-label': 'Medium' },
      h('option', { value: 'gas' }, 'Gas phase'), h('option', { value: 'water' }, 'Implicit water (ALPB)')) as HTMLSelectElement;
    this.spinSel = h('select', { class: 'input input-small', 'aria-label': 'Spin state' }) as HTMLSelectElement;
    this.watersSel = h('select', { class: 'input input-small', 'aria-label': 'Explicit waters', title: 'Water molecules hydrogen-bonded to the anion (or the first reactive atom). Implicit water cannot strip an ion\'s first solvation shell; these can.' },
      ...[0, 3, 6].map((k) => h('option', { value: String(k) }, k ? `${k} waters` : 'None'))) as HTMLSelectElement;
    this.watersSel.addEventListener('change', () => this.scene && this.setScene(this.solvate({ ...this.scene, relaxedFor: undefined, startX: undefined })));
    this.tempIn = h('input', { class: 'input input-small pg-num', type: 'number', min: '50', max: '2000', step: '50', value: '300', 'aria-label': 'Temperature (K)' }) as HTMLInputElement;
    this.energyIn = h('input', { type: 'range', min: '0', max: '60', step: '0.5', value: '1', 'aria-label': 'Collision energy (kcal/mol)' }) as HTMLInputElement;
    this.energyOut = h('span', { class: 'pg-val small' });
    this.impactIn = h('input', { type: 'range', min: '0', max: '3', step: '0.1', value: '0', 'aria-label': 'Impact parameter (Å)' }) as HTMLInputElement;
    this.impactOut = h('span', { class: 'pg-val small' });
    this.pushCb = h('input', { type: 'checkbox' }) as HTMLInputElement;
    this.steerCb = h('input', { type: 'checkbox', checked: true }) as HTMLInputElement;
    this.breakCb = h('input', { type: 'checkbox' }) as HTMLInputElement;
    this.steerRow = h('div', { class: 'row-actions wrap pg-steer', hidden: true },
      h('label', { class: 'check', title: 'Bonds your curved arrows make are pulled together by a weak spring that ramps up over 0.5 ps and lets go as soon as the bond forms. The result is labelled forced if a bond formed while pulled.' }, this.steerCb, 'Steer with my arrows'),
      h('label', { class: 'check', title: 'Off by default: pulling bonds apart forces the outcome even more.' }, this.breakCb, 'Also pull breaking bonds apart'));
    this.resultEl = h('div', { class: 'pg-result small', 'aria-live': 'polite' });
    this.pathPlot = h('canvas', { class: 'pg-plot pg-path-plot', 'aria-hidden': 'true' }) as HTMLCanvasElement;
    this.pathSlider = h('input', { type: 'range', min: '0', max: '10', step: '1', value: '0', 'aria-label': 'Position along the path' }) as HTMLInputElement;
    this.pathSlider.addEventListener('input', () => { this.stopPathPlay(); this.showImage(Number(this.pathSlider.value)); });
    this.pathInfo = h('div', { class: 'small', 'aria-live': 'polite' });
    this.pathPlayBtn = h('button', { class: 'btn btn-small', onclick: () => this.togglePathPlay() }, 'Play') as HTMLButtonElement;
    this.pathEl = h('div', { class: 'pg-path small', hidden: true },
      h('div', { class: 'pg-path-head' }, h('strong', null, 'Energy profile'),
        h('button', { class: 'btn btn-small', onclick: () => this.closePath(), title: 'Back to the simulation' }, 'Close')),
      this.pathPlot,
      h('div', { class: 'row-actions pg-path-controls' }, this.pathPlayBtn, this.pathSlider),
      this.pathInfo);
    for (const el of [this.energyIn, this.impactIn]) el.addEventListener('input', () => this.updateLabels());
    for (const el of [this.mediumSel, this.spinSel, this.tempIn]) el.addEventListener('change', () => this.stop());
    for (const el of [this.steerCb, this.breakCb]) el.addEventListener('change', () => this.updateResult());

    this.runBtn = h('button', { class: 'btn', onclick: () => this.toggleRun() }, 'Pause') as HTMLButtonElement;
    const check = (label: string, on: boolean, fn: (v: boolean) => void) => {
      const cb = h('input', { type: 'checkbox', checked: on }) as HTMLInputElement;
      cb.addEventListener('change', () => fn(cb.checked));
      return h('label', { class: 'check' }, cb, label);
    };
    const opt = (k: 'clouds' | 'fragmentCharges' | 'atomCharges') => (v: boolean) => {
      if (this.view) { this.view.opts[k] = v; this.redraw(); }
    };

    this.el = h('section', { class: 'panel panel-playground', 'aria-label': 'Reaction Playground' },
      h('div', { class: 'panel-body' },
        this.engineEl,
        h('div', { class: 'row-actions wrap' },
          this.presetSel,
          h('button', { class: 'btn btn-small', onclick: () => this.loadDrawing(), title: 'Use the selection (or the whole drawing); separate molecules become the colliding partners' }, 'Use drawing'),
        ),
        this.noteEl,
        h('div', { class: 'pg-stage' }, this.canvas, this.statusEl),
        this.plot,
        this.stripEl,
        this.resultEl,
        this.pathEl,
        this.steerRow,
        h('div', { class: 'row-actions wrap' },
          h('button', { class: 'btn btn-primary', onclick: () => this.start('collide'), title: 'Fire the second molecule at the first and run dynamics' }, svgEl(ICONS.flask), 'Collide'),
          h('button', { class: 'btn', onclick: () => this.start('relax'), title: 'Minimise continuously; drag atoms to pull them' }, 'Relax'),
          this.runBtn,
          h('button', { class: 'btn', onclick: () => this.reset(), title: 'Back to the starting positions' }, 'Reset'),
        ),
        h('div', { class: 'pg-grid' },
          h('label', { class: 'pg-field' }, h('span', null, 'Collision energy'), this.energyIn, this.energyOut),
          h('label', { class: 'pg-field' }, h('span', null, 'Impact parameter'), this.impactIn, this.impactOut),
          h('label', { class: 'pg-field' }, h('span', null, 'Medium'), this.mediumSel),
          h('label', { class: 'pg-field' }, h('span', null, 'Spin'), this.spinSel),
          h('label', { class: 'pg-field' }, h('span', null, 'Explicit waters'), this.watersSel),
          h('label', { class: 'pg-field' }, h('span', null, 'Temperature (K)'), this.tempIn),
          h('label', { class: 'check pg-field' }, this.pushCb, 'Push reactive atoms together'),
        ),
        h('div', { class: 'row-actions wrap' },
          check('Charge clouds', true, opt('clouds')),
          check('Molecule charges', true, opt('fragmentCharges')),
          check('Atom charges', false, opt('atomCharges')),
          h('button', { class: 'btn btn-small', onclick: () => this.view?.resetView() }, 'Reset view'),
        ),
        new BondStrengthsBox(app, () => this.connect()).el,
        h('p', { class: 'small muted' },
          'Live GFN2-xTB (semi-empirical quantum chemistry) from the local engine. It shows how molecules can meet and which bonds can form, but its barriers are often 10–16 kcal/mol too low, so a reaction that happens here instantly may be slow or absent in a real formulation. Not a safety, stability or sensitisation prediction.'),
      ),
    );
    this.updateLabels();
  }

  /** Called when the tab becomes visible. */
  activate(): void {
    if (!this.view) {
      this.view = new PlaygroundView(this.canvas);
      this.view.topInset = 44; // two HUD lines
      this.view.onGrab = (atom) => this.grab(atom);
      this.view.onDrag = (target) => {
        if (this.sim?.drag) { this.sim.drag.target = target; this.relaxConverged = false; }
      };
      this.view.onRelease = () => this.sim?.setDrag(null);
      new MutationObserver(() => this.view?.readColors()).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
      this.loadPreset(this.presetSel.value);
    }
    void this.connect();
  }

  // ── engine

  private connect(): Promise<RemoteEngine | null> {
    if (this.engine) return Promise.resolve(this.engine);
    if (this.connecting) return this.connecting;
    this.engineEl.textContent = 'Engine: connecting…';
    const custom = savedEngineUrl(), local = defaultEngineUrl();
    const tryUrls = async (): Promise<{ eng: RemoteEngine; url: string; fellBack: boolean; why?: string }> => {
      let why: string | undefined;
      if (custom && custom !== local) {
        try { return { eng: await RemoteEngine.connect(custom, savedEngineToken() || undefined), url: custom, fellBack: false }; } catch (e) { why = e instanceof Error ? e.message : String(e); }
      }
      return { eng: await RemoteEngine.connect(local), url: local, fellBack: !!why, why };
    };
    this.connecting = tryUrls().then(
      ({ eng, url, fellBack, why }) => {
        this.engine = eng;
        const where = url === local ? '' : ` at ${new URL(url).host}`;
        this.engineEl.replaceChildren(h('span', { class: 'pg-dot pg-ok' }), eng.label + where, this.addressButton());
        if (fellBack) toast(`Saved engine unavailable (${why}); using the local engine`, 'info', 5000);
        return eng;
      },
      (e) => {
        const busy = e instanceof EngineError && e.code === 'busy';
        const cmd = h('code', { class: 'pg-cmd' }, ENGINE_COMMAND);
        this.engineEl.replaceChildren(
          h('span', { class: 'pg-dot pg-off' }),
          busy ? `The engine is busy: ${e.message}` : custom ? `No engine answered at ${custom} or locally. Start the local engine in a terminal in the Chirally folder, then press Retry:` : 'No local engine found. Start it in a terminal in the Chirally folder, then press Retry:',
          ...(busy ? [] : [cmd, h('button', { class: 'btn btn-small', onclick: () => navigator.clipboard?.writeText(ENGINE_COMMAND).then(() => toast('Command copied'), () => undefined) }, 'Copy')]),
          h('button', { class: 'btn btn-small', onclick: () => void this.connect() }, 'Retry'),
          this.addressButton(),
        );
        return null;
      },
    ).finally(() => { this.connecting = null; });
    return this.connecting;
  }

  /** "Address…" button: edit the saved engine address (blank = this page's own /engine). */
  private addressButton(): HTMLElement {
    return h('button', {
      class: 'btn btn-small', title: 'Engine address, e.g. wss://server.local/engine (blank = this computer)',
      onclick: () => {
        const input = h('input', { class: 'input input-small', type: 'url', placeholder: defaultEngineUrl(), value: savedEngineUrl(), 'aria-label': 'Engine address' }) as HTMLInputElement;
        const tokenIn = h('input', { class: 'input input-small', type: 'password', placeholder: 'Token (if the server needs one)', value: savedEngineToken(), 'aria-label': 'Engine token', autocomplete: 'off' }) as HTMLInputElement;
        const apply = (url: string, token: string) => {
          url = url.trim();
          if (url && !/^wss?:\/\/[^\s]+$/.test(url)) { toast('Use a ws:// or wss:// address', 'error'); return; }
          saveEngine(url, token.trim());
          this.engine?.close();
          this.engine = null;
          if (this.sim) this.engineLost = true;
          this.stop();
          void this.connect();
        };
        for (const el of [input, tokenIn]) el.addEventListener('keydown', (ev) => { if (ev.key === 'Enter') apply(input.value, tokenIn.value); });
        this.engineEl.replaceChildren(input, tokenIn,
          h('button', { class: 'btn btn-small', onclick: () => apply(input.value, tokenIn.value) }, 'Save'),
          h('button', { class: 'btn btn-small', onclick: () => apply('', '') }, 'This computer'));
        input.focus();
      },
    }, 'Address…');
  }

  // ── scenes

  private setScene(scene: Scene): void {
    this.stop();
    this.closePath();
    this.scene = scene;
    this.sim = null;
    this.perception = null;
    this.product = null;
    this.trace = [];
    const sys = scene.sys;
    this.perceiver = new BondPerceiver(sys.symbols.length, sys.covRadius);
    this.spinSel.replaceChildren(...spinChoices(sys).map(([u, label]) => h('option', { value: String(u) }, label)));
    this.spinSel.value = String(sys.defaultUhf);
    const p = scene.preset;
    if (p) {
      this.mediumSel.value = p.solvent ?? 'gas';
      if (p.uhf !== undefined) this.spinSel.value = String(p.uhf);
      this.energyIn.value = String(p.energy);
      this.pushCb.checked = !!p.push;
      this.noteEl.textContent = p.note;
    } else {
      this.mediumSel.value = 'gas';
      this.pushCb.checked = false;
      this.noteEl.textContent = scene.steer
        ? `Your drawing with its curved arrows (${scene.steer.summary}). The arrows are pulled together as weak springs; charge comes from formal charges and spin from the electron count.`
        : 'Your drawing: the first molecule is the target, the others are fired at it. Charge comes from formal charges and spin from the electron count. Draw curved arrows to steer the reaction.';
    }
    this.steerRow.hidden = !scene.steer;
    this.steerCb.checked = !!scene.steer;
    this.breakCb.checked = false;
    this.breakCb.disabled = !scene.steer?.bonds.some((b) => b.kind === 'break');
    this.pushCb.disabled = !scene.target;
    this.impactIn.value = '0';
    this.updateLabels();
    this.view?.setSystem(sys.symbols, sys.x);
    this.view && (this.view.opts.radicals = Number(this.spinSel.value) > 0 || sys.radicalFragments > 0);
    this.redraw();
    this.updateStrip();
    this.updateResult();
  }

  private loadPreset(id: string): void {
    const p = PRESETS.find((q) => q.id === id)!;
    const sys = buildPreset(p);
    this.watersSel.value = String(p.waters ?? 0);
    this.setScene(this.solvate({ base: cloneSystem(sys), sys, preset: p, target: sys.target, distance: p.distance, steer: presetSteering(p), reactants: p.smiles }));
  }

  /** Rebuilds scene.sys from scene.base with the chosen number of explicit waters. */
  private solvate(scene: Scene): Scene {
    const n = Number(this.watersSel.value) || 0;
    const sys = cloneSystem(scene.base);
    if (!n) return { ...scene, sys };
    const solvated = solvate(sys, n, scene.target);
    if (!solvated) {
      toast('Explicit waters go on a negatively charged atom; this drawing has none', 'error', 4000);
      this.watersSel.value = '0';
      return { ...scene, sys };
    }
    if (solvated.symbols.length > (this.engine?.maxAtoms ?? 200)) {
      toast(`That makes ${solvated.symbols.length} atoms; the engine accepts up to ${this.engine?.maxAtoms ?? 200}.`, 'error', 4000);
      this.watersSel.value = '0';
      return { ...scene, sys };
    }
    return { ...scene, sys: solvated };
  }

  private loadDrawing(): void {
    const mol = this.app.chemMolForSelection();
    if (!mol) { toast('Draw or select at least one molecule first'); return; }
    try {
      const m3 = embed3D(mol, { seed: 7 });
      const sys = systemFromMol(m3);
      if (sys.symbols.length > (this.engine?.maxAtoms ?? 200)) throw new Error(`That is ${sys.symbols.length} atoms; the engine accepts up to ${this.engine?.maxAtoms ?? 200}.`);
      // drawing atom id → system atom (heavy atoms keep the drawing's ids through embedding)
      const docIds = new Int32Array(sys.symbols.length).fill(-1);
      const docIndex = new Map<number, number>();
      m3.atoms.forEach((a, i) => {
        if (a.el === 'H' || i >= mol.atoms.length || docIndex.has(a.id)) return;
        docIndex.set(a.id, i);
        docIds[i] = a.id;
      });
      const steer = this.drawingSteering(docIndex);
      const target = steer ? steerTarget(steer, sys) : null;
      const distance = 3.6;
      if (target) placeFacing(sys, sys.fragmentOf[target[0]], target[0], sys.fragmentOf[target[1]], target[1], distance);
      this.presetSel.value = '';
      this.setScene(this.solvate({ base: cloneSystem(sys), sys, preset: null, target, distance: target ? distance : undefined, steer, docIds }));
      if (steer?.invalid) toast('Your arrows give an invalid structure (see the Mechanism panel); they still steer, but check them', 'info', 5000);
    } catch (e) {
      toast(e instanceof Error ? e.message : String(e), 'error', 5000);
    }
  }

  /** Steering from the curved arrows on the analysed molecules: the first group not yet applied, else the first. */
  private drawingSteering(docIndex: Map<number, number>): Steering | null {
    const doc = this.app.editor.doc;
    const groups = arrowGroups(doc).filter((g) => g.atoms.length && g.atoms.every((id) => docIndex.has(id) || !doc.atoms.has(id) || doc.atoms.get(id)!.el === 'H'));
    const g = groups.find((x) => !x.applied) ?? groups[0];
    if (!g) return null;
    try {
      return arrowSteering(doc, g.arrows, docIndex);
    } catch {
      return null;
    }
  }

  // ── running

  private etemp(): number {
    const p = this.scene?.preset;
    if (p && (this.mediumSel.value === 'water') === (p.solvent === 'water')) return p.etemp;
    const sys = this.scene?.sys;
    return defaultEtemp(this.mediumSel.value === 'water' ? 'water' : null, sys?.charge ?? 0, Number(this.spinSel.value) || 0,
      sys ? sys.fragmentUnpaired.reduce((a, b) => a + b, 0) : 0);
  }

  /**
   * Relaxes each molecule on its own with GFN2-xTB (own charge and spin, chosen medium), then places the
   * reactive atoms facing again. Without this, strain left from the UFF starting geometry turns into
   * hundreds of kelvin of heat in the first femtoseconds.
   */
  private async prerelax(eng: RemoteEngine, scene: Scene): Promise<void> {
    const medium = this.mediumSel.value;
    if (scene.relaxedFor === medium) return;
    const sys = scene.sys;
    if (!scene.startX) scene.startX = Float64Array.from(sys.x);
    sys.x.set(scene.startX);
    this.statusEl.textContent = 'Relaxing each molecule with GFN2-xTB…';
    await relaxFragments(eng, sys, (medium === 'water' ? 'water' : null) as Solvent);
    if (scene.target && scene.distance) {
      const [a, b] = scene.target;
      placeFacing(sys, sys.fragmentOf[a], a, sys.fragmentOf[b], b, scene.distance);
    }
    scene.relaxedFor = medium;
  }

  private async start(mode: 'relax' | 'collide', keepPositions = false): Promise<void> {
    if (!this.scene) return;
    const eng = await this.connect();
    if (!eng) { toast('Start the local engine first (see the command above)', 'error'); return; }
    this.stop();
    const sys = this.scene.sys;
    if (mode === 'collide' && !keepPositions) {
      try {
        await this.prerelax(eng, this.scene);
      } catch (e) {
        toast(e instanceof EngineError ? `Engine: ${e.message}` : String(e), 'error', 5000);
        return;
      }
    }
    const x = keepPositions && this.sim ? Float64Array.from(this.sim.x) : sys.x;
    const temperature = Math.min(2000, Math.max(50, Number(this.tempIn.value) || 300));
    this.engineLost = false;
    this.sim = new Simulation(eng, {
      numbers: sys.numbers, charge: sys.charge, uhf: Number(this.spinSel.value) || 0,
      solvent: (this.mediumSel.value === 'water' ? 'water' : null) as Solvent, etemp: this.etemp(), method: 'GFN2-xTB',
    }, x, sys.mass, sys.covRadius, groupOf(sys), { temperature, thermostat: 'staged', seed: (Math.random() * 1e9) | 0 });
    this.perceiver = new BondPerceiver(sys.symbols.length, sys.covRadius);
    if (this.view) this.view.opts.radicals = this.sim.spec.uhf > 0;
    try {
      await this.sim.init();
    } catch (e) {
      toast(e instanceof EngineError ? `Engine: ${e.message}` : String(e), 'error', 5000);
      this.sim = null;
      return;
    }
    this.mode = mode;
    this.launchEnergy = 0;
    this.e0 = this.sim.potential;
    this.trace = [];
    this.relaxConverged = false;
    this.product = null;
    this.startSmiles = null;
    this.closePath();
    if (mode === 'collide') {
      this.launchEnergy = startCollision(this.sim, sys, {
        temperature, energy: Number(this.energyIn.value), impact: Number(this.impactIn.value), target: this.scene.target,
        push: this.pushCb.checked ? this.scene.preset?.push ?? 11.5 : 0,
        steer: this.steerCb.checked ? this.scene.steer : null, breaks: this.breakCb.checked,
      });
    }
    this.running = true;
    this.runBtn.textContent = 'Pause';
    void this.loop();
  }

  private stop(): void {
    this.running = false;
    this.runBtn.textContent = this.sim ? 'Resume' : 'Pause';
  }

  private toggleRun(): void {
    if (this.running) { this.stop(); return; }
    if (!this.sim) { void this.start('collide'); return; }
    if (this.engineLost) { void this.resumeOnNewEngine(); return; }
    this.closePath();
    this.running = true;
    this.runBtn.textContent = 'Pause';
    void this.loop();
  }

  /** Continues the current run on a fresh engine connection, keeping positions, velocities and time. */
  private async resumeOnNewEngine(): Promise<void> {
    const eng = await this.connect();
    if (!eng || !this.sim) { toast('Start the engine first (see above)', 'error'); return; }
    try {
      await this.sim.rebind(eng);
    } catch (e) {
      toast(e instanceof EngineError ? `Engine: ${e.message}` : String(e), 'error', 5000);
      return;
    }
    this.engineLost = false;
    this.running = true;
    this.runBtn.textContent = 'Pause';
    void this.loop();
  }

  private reset(): void {
    if (this.scene) this.setScene(this.scene);
  }

  private grab(atom: number): void {
    if (!this.sim || this.mode === 'idle') {
      // dragging a still scene starts Relax from the current positions
      void this.start('relax', true).then(() => this.sim?.setDrag({ atom, target: this.atomPos(atom), k: 20 }));
      return;
    }
    this.sim.setDrag({ atom, target: this.atomPos(atom), k: 20 });
    this.relaxConverged = false;
  }

  private atomPos(i: number): [number, number, number] {
    const x = this.sim?.x ?? this.scene!.sys.x;
    return [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
  }

  private async loop(): Promise<void> {
    const sim = this.sim;
    let fsStart = sim?.time ?? 0, wallStart = performance.now();
    while (this.running && sim && this.sim === sim) {
      const t0 = performance.now();
      try {
        while (performance.now() - t0 < STEP_BUDGET_MS && this.running) {
          if (this.mode === 'relax') {
            if (this.relaxConverged && !sim.drag) break;
            const info = await sim.stepRelax();
            if (info.maxForce < 0.3 && !sim.drag) this.relaxConverged = true;
          } else {
            await sim.stepMD();
            this.trace.push({ t: sim.time, e: sim.potential - this.e0, b: sim.peakBias });
            if (this.trace.length > 4000) this.trace.splice(0, this.trace.length - 4000);
            if (sim.time >= MAX_SIM_FS) { this.stop(); toast(`Stopped after ${MAX_SIM_FS / 1000} ps of simulated time`); break; }
          }
        }
      } catch (e) {
        this.stop();
        if (e instanceof EngineError && e.code === 'closed') {
          this.engine = null;
          this.engineLost = true;
          toast('The engine stopped. Your scene is kept: restart the engine and press Resume to carry on.', 'error', 7000);
          void this.connect();
        } else toast(e instanceof EngineError ? `Engine: ${e.message}` : String(e), 'error', 5000);
        break;
      }
      const now = performance.now();
      if (now - wallStart > 500) { this.rate = ((sim.time - fsStart) * 1000) / (now - wallStart); fsStart = sim.time; wallStart = now; }
      this.redraw();
      await new Promise((r) => requestAnimationFrame(() => r(null)));
    }
    this.redraw();
  }

  // ── display

  private redraw(): void {
    if (!this.view || !this.scene) return;
    if (this.path?.res) { this.showImage(this.path.k); return; }
    const sim = this.sim;
    if (sim?.result && this.perceiver) this.perception = this.perceiver.update(sim.x, sim.result.bonds, sim.result.charges);
    this.view.draw(sim?.x ?? this.scene.sys.x, sim?.result ? this.perception : null, sim?.result?.charges ?? null);
    this.drawPlot();
    this.updateStrip();
    this.trackProduct();
  }

  /** Re-perceives the structure whenever the set of solid bonds changes, and remembers since when it has held. */
  private trackProduct(): void {
    const sim = this.sim, per = this.perception, scene = this.scene;
    if (!sim?.result || !per || !scene) return;
    const solid = per.bonds.filter((b) => b.style !== 'partial');
    const key = solid.map((b) => `${b.i}-${b.j}`).join(',');
    const label = this.mode === 'collide' ? sim.biasLabel(this.launchEnergy) : 'relax';
    if (this.product?.key === key) {
      if (this.product.label !== label) { this.product.label = label; this.updateResult(); }
      else this.updateHeld();
      return;
    }
    try {
      const fp = frameProduct(scene.sys, sim.x, solid.map((b) => [b.i, b.j, b.order]), sim.result.charges, sim.spec.uhf);
      // a change of bonds that leaves the same structure (a hydrogen bond flickering) keeps its start time
      const since = this.product?.fp.smiles === fp.smiles ? this.product.since : sim.time;
      this.product = { key, fp, since, label };
      if (this.startSmiles === null) this.startSmiles = fp.smiles;
    } catch {
      this.product = null;
    }
    this.updateResult();
  }

  private updateHeld(): void {
    const held = this.resultEl.querySelector('.pg-held');
    if (held && this.product && this.sim) held.textContent = `held ${Math.max(0, this.sim.time - this.product.since).toFixed(0)} fs`;
  }

  /** "Your arrows predicted X; the simulation shows Y [label]" and the Send to canvas button. */
  private updateResult(): void {
    const scene = this.scene, p = this.product, sim = this.sim;
    const steer = scene?.steer;
    const rows: HTMLElement[] = [];
    if (steer?.predicted) rows.push(h('div', null, h('span', { class: 'muted' }, scene?.preset ? 'Expected: ' : 'Your arrows predict: '), h('code', null, steer.predicted)));
    if (p && sim) {
      const labelText = { spontaneous: 'spontaneous', assisted: 'assisted', forced: 'forced', 'high-energy': 'high-energy shot', relax: 'relaxed' }[p.label] ?? p.label;
      const extra = p.fp.spectatorWaters ? ` + ${p.fp.spectatorWaters} water${p.fp.spectatorWaters > 1 ? 's' : ''}` : '';
      rows.push(h('div', null, h('span', { class: 'muted' }, 'The simulation shows: '), h('code', null, p.fp.smiles), extra, ' · ',
        h('span', { class: 'pg-held' }, `held ${Math.max(0, sim.time - p.since).toFixed(0)} fs`), ' · ',
        h('span', { class: 'chip ' + (p.label === 'spontaneous' || p.label === 'relax' ? '' : 'chip-warn') }, labelText)));
      if (steer?.predicted) {
        const same = steer.predicted === p.fp.smiles;
        rows.push(h('div', { class: same ? 'pg-match' : 'pg-mismatch' }, same
          ? (p.label === 'forced' ? 'Matches, but forced: a match under restraint does not show the mechanism is right.' : 'Matches the arrows.')
          : 'Differs from the arrows (so far).'));
      }
      if (!p.fp.exact) rows.push(h('div', { class: 'muted' }, 'No charge and spin assignment fits exactly; the closest is shown.'));
      const actions: HTMLElement[] = [
        h('button', { class: 'btn btn-small', onclick: () => this.sendToCanvas(), title: 'Add this structure to the drawing, after the reactants, with the honesty label on the arrow' }, 'Send to canvas')];
      if (this.mode === 'collide' && this.startSmiles !== null && p.fp.smiles !== this.startSmiles && this.engine?.jobs.includes('neb')) {
        actions.push(h('button', { class: 'btn btn-small', onclick: () => void this.runPath(), title: 'Find the lowest-energy path from the starting molecules to this structure (nudged elastic band). Runs on the engine in the background, unbiased by your arrows or springs.' }, 'Energy profile'));
      }
      rows.push(h('div', { class: 'row-actions' }, ...actions));
    }
    this.resultEl.replaceChildren(...rows);
    this.resultEl.hidden = !rows.length;
  }

  /**
   * Adds the current structure to the drawing. Drawn reactants get the product beside them as a mechanism step
   * (same atoms, laid out from the drawing); presets and anything that cannot be mapped go in as a reaction scheme.
   */
  private sendToCanvas(): void {
    const p = this.product, scene = this.scene, sim = this.sim;
    if (!p || !scene || !sim) return;
    const labelText = { spontaneous: 'spontaneous', assisted: 'assisted', forced: 'forced', 'high-energy': 'high-energy shot', relax: 'relaxed' }[p.label] ?? p.label;
    // short lines: the step arrow is only a few bond lengths wide
    const above = 'GFN2-xTB', below = `${labelText} · ${(sim.time / 1000).toFixed(1)} ps`;
    const heavy = heavyAtomMol(p.fp.mol);
    const sysOfHeavy = heavy.atoms.map((a) => p.fp.index[a.id]); // ids are perceived-atom indices
    const ed = this.app.editor, doc = ed.doc;
    const ids = scene.docIds;
    const mapped = ids && sysOfHeavy.length === heavy.atoms.length && sysOfHeavy.every((i) => ids[i] >= 0 && doc.atoms.has(ids[i]));
    if (mapped) {
      const mol = heavy.clone();
      mol.atoms.forEach((a, k) => {
        const d = doc.atoms.get(ids![sysOfHeavy[k]])!;
        a.id = d.id; a.x = d.x; a.y = d.y; delete a.z;
      });
      const placement = placeStep(doc, { product: mol, reactantAtomIds: mol.atoms.map((a) => a.id), resonance: false } as unknown as MechanismResult);
      if (placement) {
        ed.begin();
        const aid = doc.nextId++;
        doc.arrows.set(aid, { id: aid, type: 'arrow', ...placement.arrow, above, below });
        insertMol(doc, placement.mol);
        const size = 1.4;
        for (const q of placement.plus) {
          const id = doc.nextId++;
          doc.texts.set(id, { id, type: 'text', x: q.x, y: q.y + doc.style.fontSize * size * 0.36, text: '+', size, align: 'center' });
        }
        ed.commit('Simulated product');
        ed.fitToContent(null, 60, this.app.canvasCoveredBottom());
        toast(`Simulated product added (${labelText})`, 'success');
        return;
      }
    }
    const left = scene.reactants ?? '';
    this.app.insertFromText(left ? `${left}>>${p.fp.smiles}` : p.fp.smiles, null, 'Simulated product');
    toast(`Simulated product added (GFN2-xTB, ${below})`, 'success', 4000);
  }

  // ── energy profile (NEB)

  /**
   * Minimum-energy path from the starting molecules to the structure on screen: the product keeps the
   * reactant's atom order, is aligned onto it and has equivalent hydrogens renumbered, then the engine
   * relaxes both ends, scans along the bonds that change and refines the top to a saddle point.
   * GFN2-xTB alone gives the pathway shape only.
   */
  private async runPath(): Promise<void> {
    const eng = this.engine, sim = this.sim, scene = this.scene;
    if (!eng || !sim || !scene) return;
    this.stop();
    this.closePath();
    const reactant = Float64Array.from(scene.sys.x);
    const { product } = pathEndpoints(scene.sys, reactant, sim.x);
    const medium = this.mediumSel.value === 'water' ? 'implicit water (ALPB)' : 'gas phase';
    const st: PathState = { job: null, res: null, live: null, k: 0, status: 'Relaxing the starting molecules…', medium, ref: null,
      reference: this.scene?.preset?.reference };
    this.path = st;
    this.pathEl.hidden = false;
    this.pathSlider.disabled = true;
    this.pathPlayBtn.disabled = true;
    this.renderPath();
    const job = eng.path(sim.spec, reactant, product, { images: 21 }, (pr: PathProgress) => {
      if (this.path !== st) return;
      st.status = {
        relax: pr.iter ? 'Relaxing the product…' : 'Relaxing the starting molecules…',
        scan: `Scanning along the bonds that change: point ${pr.iter ?? 0} of ${pr.of ?? '?'}…`,
        idpp: 'Building a starting path…',
        neb: `Relaxing the path (elastic band): step ${pr.iter ?? 0}…`,
        climb: `Refining the top of the path to a saddle point: step ${pr.iter ?? 0}${pr.fmax !== undefined ? `, largest force ${pr.fmax.toFixed(2)} kcal/mol/Å` : ''}…`,
      }[pr.stage];
      if (pr.energies) st.live = pr.energies;
      this.renderPath();
    });
    st.job = job;
    try {
      st.res = await job.result;
    } catch (e) {
      if (this.path !== st) return;
      st.job = null;
      st.status = e instanceof EngineError && e.code === 'cancelled' ? 'Cancelled.' : `The path failed: ${e instanceof Error ? e.message : String(e)}`;
      this.renderPath();
      return;
    }
    if (this.path !== st) return;
    st.job = null;
    const from = this.startSmiles ?? '', to = this.product?.fp.smiles ?? '';
    st.step = { from, to, res: st.res, refined: null };
    const last = this.chain[this.chain.length - 1];
    if (!last || last.to !== from || this.chain.length >= 8) this.chain = [];
    this.chain.push(st.step);
    const E = st.res.energies;
    st.k = st.res.climbing ?? E.indexOf(Math.max(...E));
    this.pathSlider.max = String(E.length - 1);
    this.pathSlider.value = String(st.k);
    this.pathSlider.disabled = false;
    this.pathPlayBtn.disabled = false;
    const r = st.res;
    st.status = (r.converged ? `Converged in ${r.iterations} steps` : `Not fully converged after ${r.iterations} steps (largest force ${r.fmax.toFixed(1)} kcal/mol/Å): the shape is approximate`)
      + ` · ${(r.ms / 1000).toFixed(0)} s` + (r.scfFailures ? ` · ${r.scfFailures} SCF retries` : '');
    this.renderPath();
    this.showImage(st.k);
  }

  /** The refinement level for this system: Egret-1t for neutral closed-shell molecules, else OrbMol-v2 (charge and spin aware). */
  private refineLevel(): string | null {
    const eng = this.engine, spec = this.sim?.spec;
    if (!eng?.jobs.includes('refine') || !spec) return null;
    if (spec.charge === 0 && spec.uhf === 0 && eng.refineLevels.includes('Egret-1t')) return 'Egret-1t';
    return eng.refineLevels.includes('OrbMol-v2') ? 'OrbMol-v2' : null;
  }

  /** Recomputes the barrier of the path on screen at a better level than GFN2-xTB (on the engine, ~2 min). */
  private async runRefine(level: string): Promise<void> {
    const st = this.path, eng = this.engine, spec = this.sim?.spec;
    if (!st?.res || !eng || !spec || st.ref?.job) return;
    const ref: NonNullable<PathState['ref']> = { job: null, res: null, status: `Relaxing the ends at ${level}…` };
    st.ref = ref;
    this.renderPath();
    const job = eng.refine(level, spec, st.res, (pr: RefineProgress) => {
      if (st.ref !== ref) return;
      ref.status = {
        relax: pr.iter ? `Relaxing the product at ${level}…` : `Relaxing the starting molecules at ${level}…`,
        scan: `Scanning across the top of the path at ${level}: point ${pr.iter ?? 0} of ${pr.of ?? '?'}…`,
        climb: `Climbing to the ${level} saddle point: step ${pr.iter ?? 0}${pr.fmax !== undefined ? `, largest force ${pr.fmax.toFixed(2)} kcal/mol/Å` : ''}…`,
        profile: `Energies along the path at ${level}: point ${(pr.iter ?? 0) + 1} of ${pr.of ?? '?'}…`,
      }[pr.stage];
      this.renderPath();
    });
    ref.job = job;
    try {
      ref.res = await job.result;
      if (st.step) st.step.refined = ref.res;
    } catch (e) {
      if (st.ref !== ref) return;
      ref.status = e instanceof EngineError && e.code === 'cancelled' ? 'Refinement cancelled.' : `The refinement failed: ${e instanceof Error ? e.message : String(e)}`;
    }
    ref.job = null;
    if (this.path === st) this.renderPath();
  }

  private closePath(): void {
    this.stopPathPlay();
    this.path?.ref?.job?.cancel();
    this.path?.job?.cancel();
    const had = this.path?.res;
    this.path = null;
    this.pathEl.hidden = true;
    if (had) this.redraw();
  }

  private showImage(k: number): void {
    const st = this.path, r = st?.res, scene = this.scene;
    if (!st || !r || !scene || !this.view) return;
    st.k = Math.max(0, Math.min(r.images.length - 1, k));
    this.pathSlider.value = String(st.k);
    const per = new BondPerceiver(scene.sys.symbols.length, scene.sys.covRadius).update(r.images[st.k], r.bonds[st.k], r.charges[st.k]);
    this.view.draw(r.images[st.k], per, r.charges[st.k]);
    this.renderPath();
  }

  private togglePathPlay(): void {
    if (this.pathTimer) { this.stopPathPlay(); return; }
    const r = this.path?.res;
    if (!r) return;
    let dir = 1;
    this.pathPlayBtn.textContent = 'Pause';
    this.pathTimer = window.setInterval(() => {
      const st = this.path;
      if (!st?.res) { this.stopPathPlay(); return; }
      let k = st.k + dir;
      if (k >= st.res.images.length || k < 0) { dir = -dir; k = st.k + dir; }
      this.showImage(k);
    }, 220);
  }

  private stopPathPlay(): void {
    if (this.pathTimer) window.clearInterval(this.pathTimer);
    this.pathTimer = 0;
    this.pathPlayBtn.textContent = 'Play';
  }

  /** Profile plot (shape only: no energy scale for GFN2-xTB) and the honesty text. */
  private renderPath(): void {
    const st = this.path;
    if (!st) return;
    const E = st.res?.energies ?? st.live;
    const c = this.pathPlot, w = c.clientWidth, hgt = c.clientHeight;
    if (w && hgt) {
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      if (c.width !== Math.round(w * dpr)) { c.width = Math.round(w * dpr); c.height = Math.round(hgt * dpr); }
      const ctx = c.getContext('2d')!;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, w, hgt);
      const cs = getComputedStyle(c);
      const muted = cs.getPropertyValue('--muted').trim() || '#888';
      ctx.fillStyle = muted;
      ctx.font = '11px ui-monospace, Menlo, monospace';
      ctx.fillText('energy along the path (shape only)', 4, 12);
      ctx.fillText('reactants', 4, hgt - 4);
      ctx.textAlign = 'right';
      ctx.fillText('product', w - 4, hgt - 4);
      ctx.textAlign = 'left';
      if (E && E.length > 1) {
        // x: distance travelled along the path when the images are known, else evenly spaced
        const imgs = st.res?.images;
        const s = [0];
        for (let m = 1; m < E.length; m++) {
          let d = 1;
          if (imgs) { d = 0; for (let q = 0; q < imgs[m].length; q++) d += (imgs[m][q] - imgs[m - 1][q]) ** 2; d = Math.sqrt(d); }
          s.push(s[m - 1] + d);
        }
        const lo = Math.min(...E), hi = Math.max(...E), span = Math.max(hi - lo, 1);
        const X = (m: number) => 8 + (s[m] / s[s.length - 1]) * (w - 16);
        const Y = (e: number) => hgt - 20 - ((e - lo) / span) * (hgt - 42);
        ctx.strokeStyle = cs.getPropertyValue('--accent').trim() || '#1971c2';
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        E.forEach((e, m) => (m ? ctx.lineTo(X(m), Y(e)) : ctx.moveTo(X(m), Y(e))));
        ctx.stroke();
        ctx.fillStyle = ctx.strokeStyle;
        E.forEach((e, m) => { ctx.beginPath(); ctx.arc(X(m), Y(e), st.res && m === st.k ? 4.5 : 2, 0, 2 * Math.PI); ctx.fill(); });
        if (st.res?.climbing != null) { ctx.fillStyle = muted; ctx.fillText('‡', X(st.res.climbing) + 5, Y(E[st.res.climbing]) + 4); }
      }
    }
    const lines: (string | HTMLElement)[] = [h('div', null, st.status)];
    if (st.res) {
      const how = st.res.kind === 'scan'
        ? `relaxed scan along the ${st.res.drive.length > 1 ? 'bonds' : 'bond'} that change${st.res.drive.length > 1 ? '' : 's'}`
        : 'nudged elastic band';
      lines.push(h('div', { class: 'muted' }, `Minimum-energy path (${how}, ${st.res.images.length} points, top refined to a saddle point ‡) · GFN2-xTB · ${st.medium} · no springs or arrows.`));
      const level = this.refineLevel(), ref = st.ref, rr = ref?.res;
      if (rr) {
        lines.push(h('div', { class: 'pg-barrier' },
          h('strong', null, `Barrier ${rr.method === 'saddle' ? '' : '≈ '}${rr.barrier.toFixed(1)} kcal/mol`), ` · reaction energy ${rr.reaction.toFixed(1)} kcal/mol`,
          rr.method === 'saddle' ? '' : rr.method === 'scan'
            ? ' · no saddle point converged: this is the highest point of a relaxed scan, approximate'
            : ` · not converged (largest force ${rr.fmax.toFixed(1)} kcal/mol/Å): approximate`));
        lines.push(h('div', { class: 'muted' }, `${rr.label}, gas phase, ${(rr.ms / 1000).toFixed(0)} s. Potential energy of the saddle point above the relaxed starting structure; no zero-point or thermal correction. The plot still shows the GFN2-xTB shape.`));
        if (st.reference) lines.push(h('div', { class: 'muted' }, `For comparison: ${st.reference.text}.`));
        if (st.medium !== 'gas phase') lines.push(h('div', { class: 'pg-mismatch' }, `${rr.level} has no solvent model: this barrier is for the gas phase, not ${st.medium}.`));
      } else {
        lines.push(h('div', { class: 'pg-mismatch' }, 'Pathway shape only. GFN2-xTB barriers are often 10–16 kcal/mol too low, so no barrier number is shown. '
          + (level ? `Refine the barrier at ${level} for a number.`
            : 'Barrier numbers need a better method (Egret-1t, OrbMol-v2 or g-xTB), which this engine does not have installed.')));
        if (ref) {
          lines.push(h('div', null, ref.status));
          if (ref.job) lines.push(h('div', { class: 'row-actions' }, h('button', { class: 'btn btn-small', onclick: () => ref.job?.cancel() }, 'Cancel')));
        }
        if (level && !ref?.job) {
          lines.push(h('div', { class: 'row-actions' }, h('button', {
            class: 'btn btn-small', onclick: () => void this.runRefine(level),
            title: `Relax both ends, scan across the top of this path and find the saddle point at ${level} (a machine-learned potential; gas phase). About 1–2 minutes for 16 atoms on an idle Mac; longer for bigger molecules.`,
          }, `Refine barrier (${level})`)));
        }
      }
    } else if (st.job) {
      lines.push(h('div', { class: 'row-actions' }, h('button', { class: 'btn btn-small', onclick: () => { st.job?.cancel(); } }, 'Cancel')));
    }
    if (st.res && this.chain.length > 1 && st.step && this.chain.includes(st.step)) lines.push(this.renderChain());
    this.pathInfo.replaceChildren(...lines);
  }

  /**
   * The multistep profile: the steps' GFN2-xTB paths joined end to start (shape only), and, when every step has
   * been refined at the same level, each step's barrier and the highest point relative to the first start.
   */
  private renderChain(): HTMLElement {
    const steps = this.chain;
    const c = h('canvas', { class: 'pg-plot pg-path-plot', 'aria-hidden': 'true' }) as HTMLCanvasElement;
    const pts: { x: number; e: number; ts: boolean }[] = [];
    let offset = 0;
    steps.forEach((st, k) => {
      const E = st.res.energies, e0 = E[0];
      E.forEach((e, m) => {
        if (k > 0 && m === 0) return;
        pts.push({ x: k + m / (E.length - 1), e: e - e0 + offset, ts: m === st.res.climbing });
      });
      offset += E[E.length - 1] - e0;
    });
    requestAnimationFrame(() => {
      const w = c.clientWidth, hgt = c.clientHeight;
      if (!w || !hgt) return;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      c.width = Math.round(w * dpr); c.height = Math.round(hgt * dpr);
      const ctx = c.getContext('2d')!;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      const cs = getComputedStyle(c), muted = cs.getPropertyValue('--muted').trim() || '#888';
      ctx.fillStyle = muted;
      ctx.font = '11px ui-monospace, Menlo, monospace';
      ctx.fillText(`all ${steps.length} steps (shape only)`, 4, 12);
      const lo = Math.min(...pts.map((p) => p.e)), hi = Math.max(...pts.map((p) => p.e)), span = Math.max(hi - lo, 1);
      const X = (x: number) => 8 + (x / steps.length) * (w - 16), Y = (e: number) => hgt - 20 - ((e - lo) / span) * (hgt - 42);
      ctx.strokeStyle = cs.getPropertyValue('--accent').trim() || '#1971c2';
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      pts.forEach((p, i) => (i ? ctx.lineTo(X(p.x), Y(p.e)) : ctx.moveTo(X(p.x), Y(p.e))));
      ctx.stroke();
      pts.forEach((p) => { if (p.ts) ctx.fillText('‡', X(p.x) + 4, Y(p.e) + 4); });
      for (let k = 1; k < steps.length; k++) { ctx.fillText(`${k}`, X(k) - 3, hgt - 4); }
    });
    const rows: (string | HTMLElement)[] = [h('strong', null, `Multistep profile: ${steps.length} steps`), c];
    const lv = steps[0].refined?.level;
    if (lv && steps.every((st) => st.refined?.level === lv)) {
      let base = 0, top = -Infinity;
      const items = steps.map((st, k) => {
        const r = st.refined!;
        top = Math.max(top, base + r.barrier);
        base += r.reaction;
        return h('li', null, `Step ${k + 1}: barrier ${r.method === 'saddle' ? '' : '≈ '}${r.barrier.toFixed(1)}, reaction ${r.reaction.toFixed(1)} kcal/mol`);
      });
      rows.push(h('ol', null, ...items));
      rows.push(h('div', null, `Highest saddle point ${top.toFixed(1)} kcal/mol above the first start; overall ${base.toFixed(1)} (${lv}, gas phase, potential energies). Steps are joined at matching structures; conformer differences between one step's end and the next step's start are not included.`));
    } else {
      rows.push(h('div', { class: 'muted' }, 'Refine every step at the same level to see numbers for the whole reaction.'));
    }
    rows.push(h('div', { class: 'row-actions' }, h('button', { class: 'btn btn-small', onclick: () => { this.chain = []; this.renderPath(); } }, 'Clear steps')));
    return h('div', { class: 'pg-chain' }, ...rows);
  }

  private updateLabels(): void {
    const e = Number(this.energyIn.value), T = Number(this.tempIn.value) || 300, thermal = KB * T * 1.5;
    const tag = e > 10 ? ' · high-energy shot' : e > 3 * thermal ? ' · above thermal' : '';
    this.energyOut.textContent = `${e.toFixed(1)} kcal/mol (thermal ≈ ${thermal.toFixed(1)})${tag}`;
    this.impactOut.textContent = `${Number(this.impactIn.value).toFixed(1)} Å`;
  }

  private updateStrip(): void {
    const sim = this.sim, sys = this.scene?.sys;
    if (!sys) return;
    const nw = sys.hostOf.filter((h) => h >= 0).length;
    const medium = (this.mediumSel.value === 'water' ? 'Implicit water (ALPB)' : 'Gas phase') + (nw ? ` + ${nw} explicit waters` : '');
    const spin = this.spinSel.selectedOptions[0]?.textContent ?? '';
    const chip = (text: string, cls = '') => h('span', { class: 'chip ' + cls }, text);
    const chips: HTMLElement[] = [
      chip('GFN2-xTB · semi-empirical'),
      chip(medium, this.mediumSel.value === 'gas' ? 'chip-warn' : ''),
      chip(`Charge ${sys.charge > 0 ? '+' : sys.charge < 0 ? '−' : ''}${Math.abs(sys.charge)} · ${spin}`),
      chip(`Electronic temperature ${sim?.spec.etemp ?? this.etemp()} K`),
    ];
    if (this.mediumSel.value === 'gas' && sys.charge < 0) chips.push(chip('Gas-phase anion: charge leaks between molecules', 'chip-warn'));
    if (sim && this.mode === 'collide') {
      const label = sim.biasLabel(this.launchEnergy);
      chips.push(chip({ spontaneous: 'Spontaneous', assisted: 'Assisted', forced: 'Forced (steered)', 'high-energy': `High-energy shot: ${this.launchEnergy} kcal/mol` }[label], label === 'spontaneous' ? '' : 'chip-warn'));
    }
    this.stripEl.replaceChildren(...chips);
    if (!sim) { this.statusEl.textContent = 'Press Collide or Relax to start.'; return; }
    const lines = [
      this.mode === 'relax' ? (this.relaxConverged ? 'Relaxed (drag an atom to pull it)' : 'Relaxing…') : `Simulated ${sim.time.toFixed(0)} fs (${(sim.time * 1e-15).toExponential(1)} s) · ${this.rate.toFixed(0)} fs per second`,
      `ΔE ${fmtSigned(sim.potential - this.e0)} kcal/mol · T ${sim.instantaneousTemperature().toFixed(0)} K${sim.thermostatActive ? ' (thermostat on)' : ''}`,
    ];
    if (sim.work || sim.peakBias) lines.push(`Energy you put in ${fmtSigned(sim.work)} kcal/mol` + (sim.peakBias > 0.05 ? ` · peak spring ${sim.peakBias.toFixed(1)}` : ''));
    if (sim.scfFailures) lines.push(`${sim.scfFailures} SCF failure(s): steps undone and damped`);
    this.statusEl.replaceChildren(...lines.map((l) => h('div', null, l)));
  }

  private drawPlot(): void {
    const c = this.plot, w = c.clientWidth, hgt = c.clientHeight;
    if (!w || !hgt) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (c.width !== Math.round(w * dpr)) { c.width = Math.round(w * dpr); c.height = Math.round(hgt * dpr); }
    const ctx = c.getContext('2d')!;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, hgt);
    const cs = getComputedStyle(c);
    ctx.fillStyle = cs.getPropertyValue('--muted').trim() || '#888';
    ctx.font = '11px ui-monospace, Menlo, monospace';
    ctx.fillText('ΔE (kcal/mol) vs time', 4, 12);
    const tr = this.trace;
    if (tr.length < 2) return;
    let lo = Math.min(0, ...tr.map((p) => p.e)), hi = Math.max(0, ...tr.map((p) => p.e));
    if (hi - lo < 1) { hi += 0.5; lo -= 0.5; }
    const t0 = tr[0].t, t1 = tr[tr.length - 1].t;
    const X = (t: number) => 4 + ((t - t0) / Math.max(t1 - t0, 1)) * (w - 8);
    const Y = (e: number) => hgt - 4 - ((e - lo) / (hi - lo)) * (hgt - 20);
    ctx.strokeStyle = cs.getPropertyValue('--border').trim() || '#ccc';
    ctx.beginPath(); ctx.moveTo(4, Y(0)); ctx.lineTo(w - 4, Y(0)); ctx.stroke();
    ctx.strokeStyle = cs.getPropertyValue('--accent').trim() || '#1971c2';
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    tr.forEach((p, k) => (k ? ctx.lineTo(X(p.t), Y(p.e)) : ctx.moveTo(X(p.t), Y(p.e))));
    ctx.stroke();
    ctx.fillText(`${hi.toFixed(0)} / ${lo.toFixed(0)}`, w - 70, 12);
  }
}

function fmtSigned(v: number): string {
  return (v < 0 ? '−' : '+') + Math.abs(v).toFixed(1);
}

// Reaction Playground panel: draw or pick molecules, relax or collide them with live GFN2-xTB from the
// local engine, and watch bonds form and break. Results carry honesty labels (engine, medium, bias).
import type { App } from '../app';
import { h, svgEl, toast } from '../dom';
import { ICONS } from '../icons';
import { embed3D } from '../../chem/3d/index';
import { RemoteEngine, EngineError, defaultEngineUrl, Solvent } from '../../sim/engine';
import { Simulation, KB } from '../../sim/core';
import { BondPerceiver, Perception } from '../../sim/bonds';
import { PlaygroundSystem, systemFromMol, spinChoices, fragmentSpec, placeFacing } from '../../sim/scene';
import { PRESETS, Preset, buildPreset } from '../../sim/presets';
import { PlaygroundView } from '../../sim/view';

const ENGINE_COMMAND = 'uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/chirally_engine.py';
const MAX_SIM_FS = 5000;
const STEP_BUDGET_MS = 14;

type Mode = 'idle' | 'relax' | 'collide';
type Scene = { sys: PlaygroundSystem; preset: Preset | null; target: [number, number] | null; relaxedFor?: string; startX?: Float64Array };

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
  private tempIn: HTMLInputElement;
  private energyIn: HTMLInputElement;
  private energyOut: HTMLElement;
  private impactIn: HTMLInputElement;
  private impactOut: HTMLElement;
  private pushCb: HTMLInputElement;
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
    this.tempIn = h('input', { class: 'input input-small pg-num', type: 'number', min: '50', max: '2000', step: '50', value: '300', 'aria-label': 'Temperature (K)' }) as HTMLInputElement;
    this.energyIn = h('input', { type: 'range', min: '0', max: '60', step: '0.5', value: '1', 'aria-label': 'Collision energy (kcal/mol)' }) as HTMLInputElement;
    this.energyOut = h('span', { class: 'pg-val small' });
    this.impactIn = h('input', { type: 'range', min: '0', max: '3', step: '0.1', value: '0', 'aria-label': 'Impact parameter (Å)' }) as HTMLInputElement;
    this.impactOut = h('span', { class: 'pg-val small' });
    this.pushCb = h('input', { type: 'checkbox' }) as HTMLInputElement;
    for (const el of [this.energyIn, this.impactIn]) el.addEventListener('input', () => this.updateLabels());
    for (const el of [this.mediumSel, this.spinSel, this.tempIn]) el.addEventListener('change', () => this.stop());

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
          h('label', { class: 'pg-field' }, h('span', null, 'Temperature (K)'), this.tempIn),
          h('label', { class: 'check pg-field' }, this.pushCb, 'Push reactive atoms together'),
        ),
        h('div', { class: 'row-actions wrap' },
          check('Charge clouds', true, opt('clouds')),
          check('Molecule charges', true, opt('fragmentCharges')),
          check('Atom charges', false, opt('atomCharges')),
          h('button', { class: 'btn btn-small', onclick: () => this.view?.resetView() }, 'Reset view'),
        ),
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
    this.connecting = RemoteEngine.connect(defaultEngineUrl()).then(
      (eng) => {
        this.engine = eng;
        this.engineEl.replaceChildren(h('span', { class: 'pg-dot pg-ok' }), eng.label);
        return eng;
      },
      () => {
        const cmd = h('code', { class: 'pg-cmd' }, ENGINE_COMMAND);
        this.engineEl.replaceChildren(
          h('span', { class: 'pg-dot pg-off' }),
          'No local engine found. Start it in a terminal in the Chirally folder, then press Retry:', cmd,
          h('button', { class: 'btn btn-small', onclick: () => navigator.clipboard?.writeText(ENGINE_COMMAND).then(() => toast('Command copied'), () => undefined) }, 'Copy'),
          h('button', { class: 'btn btn-small', onclick: () => void this.connect() }, 'Retry'),
        );
        return null;
      },
    ).finally(() => { this.connecting = null; });
    return this.connecting;
  }

  // ── scenes

  private setScene(scene: Scene): void {
    this.stop();
    this.scene = scene;
    this.sim = null;
    this.perception = null;
    this.trace = [];
    const sys = scene.sys;
    this.perceiver = new BondPerceiver(sys.symbols.length, sys.covRadius);
    this.spinSel.replaceChildren(...spinChoices(sys).map(([u, label]) => h('option', { value: String(u) }, label)));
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
      this.noteEl.textContent = 'Your drawing: the first molecule is the target, the others are fired at it. Charge comes from formal charges and spin from the electron count.';
    }
    this.pushCb.disabled = !scene.target;
    this.impactIn.value = '0';
    this.updateLabels();
    this.view?.setSystem(sys.symbols, sys.x);
    this.view && (this.view.opts.radicals = Number(this.spinSel.value) > 0 || sys.radicalFragments > 0);
    this.redraw();
    this.updateStrip();
  }

  private loadPreset(id: string): void {
    const p = PRESETS.find((q) => q.id === id)!;
    const sys = buildPreset(p);
    this.setScene({ sys, preset: p, target: sys.target });
  }

  private loadDrawing(): void {
    const mol = this.app.chemMolForSelection();
    if (!mol) { toast('Draw or select at least one molecule first'); return; }
    try {
      const m3 = embed3D(mol, { seed: 7 });
      const sys = systemFromMol(m3);
      if (sys.symbols.length > (this.engine?.maxAtoms ?? 200)) throw new Error(`That is ${sys.symbols.length} atoms; the engine accepts up to ${this.engine?.maxAtoms ?? 200}.`);
      this.presetSel.value = '';
      this.setScene({ sys, preset: null, target: null });
    } catch (e) {
      toast(e instanceof Error ? e.message : String(e), 'error', 5000);
    }
  }

  // ── running

  private etemp(): number {
    const p = this.scene?.preset;
    if (p && (this.mediumSel.value === 'water') === (p.solvent === 'water')) return p.etemp;
    // gas-phase small anions converge poorly at 300 K; one fixed value for the whole run
    return this.mediumSel.value === 'gas' && (this.scene?.sys.charge ?? 0) < 0 ? 1000 : 300;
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
    for (let f = 0; f < sys.fragments.length; f++) {
      const idx = sys.fragments[f];
      if (idx.length < 2) continue;
      const fs = fragmentSpec(sys, f);
      const x = new Float64Array(3 * idx.length);
      idx.forEach((i, k) => { for (let d = 0; d < 3; d++) x[3 * k + d] = sys.x[3 * i + d]; });
      const sub = new Simulation(eng, {
        numbers: idx.map((i) => sys.numbers[i]), charge: fs.charge, uhf: fs.uhf,
        solvent: (medium === 'water' ? 'water' : null) as Solvent,
        etemp: medium === 'gas' && fs.charge < 0 ? 1000 : 300, method: 'GFN2-xTB',
      }, x, Float64Array.from(idx, (i) => sys.mass[i]), Float64Array.from(idx, (i) => sys.covRadius[i]), new Int32Array(idx.length));
      await sub.init();
      let info = await sub.stepRelax();
      for (let k = 0; k < 500 && info.maxForce > 0.5; k++) info = await sub.stepRelax();
      // keep the fragment's centre where it was
      const c0 = [0, 1, 2].map((d) => idx.reduce((s, i, k) => s + sys.mass[i] * x[3 * k + d], 0));
      const c1 = [0, 1, 2].map((d) => idx.reduce((s, i, k) => s + sys.mass[i] * sub.x[3 * k + d], 0));
      const mt = idx.reduce((s, i) => s + sys.mass[i], 0);
      idx.forEach((i, k) => { for (let d = 0; d < 3; d++) sys.x[3 * i + d] = sub.x[3 * k + d] + (c0[d] - c1[d]) / mt; });
    }
    if (scene.target && scene.preset) {
      const [a, b] = scene.target;
      placeFacing(sys, sys.fragmentOf[a], a, sys.fragmentOf[b], b, scene.preset.distance);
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
    this.sim = new Simulation(eng, {
      numbers: sys.numbers, charge: sys.charge, uhf: Number(this.spinSel.value) || 0,
      solvent: (this.mediumSel.value === 'water' ? 'water' : null) as Solvent, etemp: this.etemp(), method: 'GFN2-xTB',
    }, x, sys.mass, sys.covRadius, sys.fragmentOf, { temperature, thermostat: 'staged', seed: (Math.random() * 1e9) | 0 });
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
    if (mode === 'collide') {
      this.sim.thermalize(temperature);
      const A = sys.fragments[0], B = sys.fragments.slice(1).flat();
      const energy = Number(this.energyIn.value);
      if (B.length && energy > 0) {
        this.sim.launch(A, B, energy, { impact: Number(this.impactIn.value) || undefined, aim: this.scene.target ?? undefined });
        this.launchEnergy = energy;
      }
      if (this.pushCb.checked && this.scene.target) {
        this.sim.addRestraint({ i: this.scene.target[0], j: this.scene.target[1], kind: 'push', force: this.scene.preset?.push ?? 11.5, releaseAtOrder: 0.5 });
      }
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
        toast(e instanceof EngineError ? `Engine: ${e.message}` : String(e), 'error', 5000);
        if (e instanceof EngineError && e.code === 'closed') { this.engine = null; void this.connect(); }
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
    const sim = this.sim;
    if (sim?.result && this.perceiver) this.perception = this.perceiver.update(sim.x, sim.result.bonds, sim.result.charges);
    this.view.draw(sim?.x ?? this.scene.sys.x, sim?.result ? this.perception : null, sim?.result?.charges ?? null);
    this.drawPlot();
    this.updateStrip();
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
    const medium = this.mediumSel.value === 'water' ? 'Implicit water (ALPB)' : 'Gas phase';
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
    if (sim.work || sim.peakBias) lines.push(`Energy you put in ${fmtSigned(sim.work)} kcal/mol · peak spring ${sim.peakBias.toFixed(1)}`);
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

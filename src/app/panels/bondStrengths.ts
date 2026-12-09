// "Compare X–H bond strengths": a static tool for antioxidants and oils. A GFN2-xTB screen picks the weakest
// X–H bonds, a better level (OrbMol-v2) recomputes them, and phenol computed the same way gives the reference.
// Collisions cannot rank antioxidants (GFN2 makes peroxyl attack barrierless); bond strengths can.
import type { App } from '../app';
import { h, toast } from '../dom';
import { parseSmiles } from '../../chem/smiles';
import { embed3D } from '../../chem/3d/index';
import { Mol } from '../../chem/mol';
import { systemFromMol } from '../../sim/scene';
import { RemoteEngine, BdeResult, BdeProgress, EngineError } from '../../sim/engine';
import { BDE_EXAMPLES, BdeExample, bondKind } from '../../sim/bde';

const LEVEL = 'OrbMol-v2';

type Computed = { name: string; mol: Mol; res: BdeResult; example?: BdeExample };

export class BondStrengthsBox {
  el: HTMLElement;
  private sel: HTMLSelectElement;
  private out: HTMLElement;
  private job: { cancel: () => void } | null = null;
  /** Phenol at the same level, the reference every other value is compared with (one per engine level). */
  private phenol = new Map<string, number>();
  private last: Computed | null = null;

  constructor(private app: App, private engine: () => Promise<RemoteEngine | null>) {
    this.sel = h('select', { class: 'input input-small', 'aria-label': 'Molecule' },
      ...BDE_EXAMPLES.map((e) => h('option', { value: e.id }, e.name)),
      h('option', { value: 'drawing' }, 'Selected molecule in the drawing')) as HTMLSelectElement;
    this.sel.value = 'pmc';
    this.out = h('div', { class: 'small', 'aria-live': 'polite' });
    this.el = h('details', { class: 'pg-bde' },
      h('summary', null, 'Compare X–H bond strengths (antioxidants, oils)'),
      h('p', { class: 'small muted' }, 'How easily a hydrogen atom comes off. Antioxidants work by giving a hydrogen atom to a peroxyl radical faster than the oil does, so a weaker O–H than the oil\'s weakest C–H is what matters. Collisions in the playground cannot show this; bond strengths can.'),
      h('div', { class: 'row-actions wrap' }, this.sel,
        h('button', { class: 'btn btn-small', onclick: () => void this.run() }, 'Compute'),
        h('button', { class: 'btn btn-small', onclick: () => this.job?.cancel(), title: 'Stop the running calculation' }, 'Cancel')),
      this.out);
  }

  private molecule(): { name: string; mol: Mol; example?: BdeExample } | null {
    if (this.sel.value === 'drawing') {
      const mol = this.app.chemMolForSelection();
      if (!mol) { toast('Draw or select one molecule first'); return null; }
      return { name: 'Your molecule', mol };
    }
    const ex = BDE_EXAMPLES.find((e) => e.id === this.sel.value)!;
    return { name: ex.name, mol: parseSmiles(ex.smiles), example: ex };
  }

  private async run(): Promise<void> {
    if (this.job) return;
    const pick = this.molecule();
    if (!pick) return;
    const eng = await this.engine();
    if (!eng) { this.out.textContent = 'The engine is not connected.'; return; }
    if (!eng.jobs.includes('bde')) { this.out.textContent = 'This engine is older than the bond-strength tool; restart it.'; return; }
    const level = eng.refineLevels.includes(LEVEL) ? LEVEL : null;
    try {
      if (level && !this.phenol.has(level) && pick.example?.id !== 'phenol') {
        const ph = BDE_EXAMPLES[0];
        const r = await this.compute(eng, ph.name, parseSmiles(ph.smiles), level);
        if (!r) return;
        this.store(r.res, level);
      }
      const r = await this.compute(eng, pick.name, pick.mol, level);
      if (!r) return;
      this.last = { ...r, example: pick.example };
      if (pick.example?.id === 'phenol') this.store(r.res, level);
      this.render();
    } catch (e) {
      this.out.textContent = e instanceof EngineError && e.code === 'cancelled' ? 'Cancelled.' : `Failed: ${e instanceof Error ? e.message : String(e)}`;
    } finally {
      this.job = null;
    }
  }

  /** Keeps phenol's weakest refined O–H as the reference for this level. */
  private store(res: BdeResult, level: string | null): void {
    const v = res.sites.filter((s) => s.refined !== null).map((s) => s.refined!);
    if (level && v.length) this.phenol.set(level, Math.min(...v));
  }

  private async compute(eng: RemoteEngine, name: string, mol: Mol, level: string | null): Promise<{ name: string; mol: Mol; res: BdeResult } | null> {
    const m3 = embed3D(mol, { seed: 5 });
    const sys = systemFromMol(m3);
    if (sys.symbols.length > 60) throw new Error(`${sys.symbols.length} atoms: the bond-strength tool takes up to 60 (each bond costs minutes at ${LEVEL}). Trim long chains.`);
    if (m3.atoms.some((a) => a.charge) || m3.atoms.some((a) => a.radical)) throw new Error('Neutral molecules without unpaired electrons only.');
    const job = eng.bde(sys.numbers, sys.x, level, 3, (p: BdeProgress) => {
      this.out.textContent = {
        molecule: `${name}: relaxing the molecule…`,
        screen: `${name}: GFN2-xTB screen, hydrogen site ${(p.iter ?? 0) + 1} of ${p.of ?? '?'}…`,
        refine: p.iter ? `${name}: ${LEVEL}, weakest bond ${p.iter} of ${(p.of ?? 1) - 1} (about a minute each)…` : `${name}: ${LEVEL}, relaxing the molecule…`,
      }[p.stage];
    });
    this.job = job;
    this.out.textContent = `${name}: starting…`;
    return { name, mol: m3, res: await job.result };
  }

  private render(): void {
    const c = this.last;
    if (!c) return;
    const { res, mol } = c;
    const ph = res.level ? this.phenol.get(res.level) : undefined;
    const refined = res.sites.filter((s) => s.refined !== null).sort((a, b) => a.refined! - b.refined!);
    const rows: HTMLElement[] = [];
    if (refined.length) {
      rows.push(h('table', { class: 'pg-bde-table' },
        h('thead', null, h('tr', null, h('th', null, 'Bond'), h('th', null, `${res.level} (kcal/mol)`), h('th', null, 'vs phenol O–H'))),
        h('tbody', null, ...refined.map((s) => h('tr', null,
          h('td', null, `${bondKind(mol, s.atom)} · atom ${s.atom + 1}`),
          h('td', null, s.refined!.toFixed(1)),
          h('td', null, ph === undefined ? '–' : `${s.refined! - ph >= 0 ? '+' : '−'}${Math.abs(s.refined! - ph).toFixed(1)}`))))));
      const lit = c.example?.lit;
      if (lit) rows.push(h('div', null, `Literature, weakest X–H: ${lit.range ?? lit.value.toFixed(1)} kcal/mol (${lit.text}).`));
      if (ph !== undefined && c.example?.id !== 'phenol') {
        const est = 87.5 + (refined[0].refined! - ph);
        rows.push(h('div', null, h('strong', null, `Estimate for the weakest bond: ≈ ${est.toFixed(0)} kcal/mol`),
          ` (phenol's 87.5 ± 1 plus the computed difference)`));
      }
      rows.push(h('div', { class: 'muted' }, `${res.label}, gas phase, ${(res.ms / 1000).toFixed(0)} s. The values are electronic bond energies (no zero-point energy), so they sit about 5–8 kcal/mol above measured bond enthalpies; differences from phenol cancel most of that. Only the ${refined.length} weakest sites from the GFN2-xTB screen were recomputed.`
        + (res.sites.some((s) => s.rearranged) ? ' Sites where a hydrogen moved onto the radical as it relaxed are left out (that is a different radical).' : '')));
    } else {
      // no refinement level: the GFN2 screen gives an order, not numbers
      rows.push(h('div', null, 'Weakest first (GFN2-xTB screen):'));
      rows.push(h('ol', null, ...res.sites.filter((s) => !s.rearranged).slice(0, 6).map((s) => h('li', null, `${bondKind(mol, s.atom)} · atom ${s.atom + 1}`))));
      rows.push(h('div', { class: 'pg-mismatch' }, `Order only: GFN2-xTB radical energies are too rough for numbers. Install ${LEVEL} on the engine (engine/refine.py) for bond strengths.`));
    }
    rows.push(h('div', { class: 'muted' }, 'A ranking aid, not a prediction of antioxidant performance in a product: that also depends on solvent, concentration, partitioning and regeneration (e.g. by vitamin C).'));
    this.out.replaceChildren(h('div', null, h('strong', null, c.name)), ...rows);
  }
}

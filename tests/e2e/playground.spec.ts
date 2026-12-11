import { test, expect } from '@playwright/test';
import { openApp } from './helpers';

test.beforeEach(async ({ page }) => {
  const errors: string[] = [];
  page.on('pageerror', (e) => errors.push(String(e)));
  (page as any)._errors = errors;
  await openApp(page);
});

test.afterEach(async ({ page }) => {
  expect((page as any)._errors, 'uncaught page errors').toEqual([]);
});

test('the React tab shows presets, draws the scene and reports the engine state', async ({ page }) => {
  await page.click('button.tab[title="React"]');
  const panel = page.locator('.panel-playground');
  await expect(panel).toBeVisible();
  // either a running local engine or the start instructions, never a silent failure
  await expect(panel.locator('.pg-dot.pg-ok, .pg-dot.pg-off')).toBeVisible({ timeout: 8000 });
  if (await panel.locator('.pg-dot.pg-off').count()) {
    await expect(panel.locator('.pg-cmd')).toContainText('engine/chirally_engine.py');
  }
  // the scene is drawn before any engine call
  const painted = () => page.evaluate(() => {
    const c = document.querySelector('.pg-canvas') as HTMLCanvasElement;
    const d = c.getContext('2d')!.getImageData(0, 0, c.width, c.height).data;
    let n = 0;
    for (let i = 3; i < d.length; i += 4) if (d[i] > 0) n++;
    return n;
  });
  expect(await painted()).toBeGreaterThan(500);
  await panel.locator('select[aria-label="Experiment"]').selectOption('hoo-pentadiene');
  await expect(panel.locator('.pg-note')).toContainText('rancidity');
  await expect(panel.locator('select[aria-label="Spin state"]')).toHaveValue('1');
  await panel.locator('select[aria-label="Experiment"]').selectOption('methyl-radicals');
  await expect(panel.locator('select[aria-label="Spin state"] option')).toHaveText(['Singlet', 'Triplet']);
  await expect(panel.locator('.pg-strip')).toContainText('Gas phase');
  expect(await painted()).toBeGreaterThan(500);
});

test('Use drawing builds a scene from the canvas molecules', async ({ page }) => {
  await page.evaluate(() => (window as any).chirally.insertFromText('CCO.O', null));
  await page.click('button.tab[title="React"]');
  await page.locator('.panel-playground button:has-text("Use drawing")').click();
  await expect(page.locator('.panel-playground .pg-note')).toContainText('Your drawing');
  await expect(page.locator('.panel-playground .pg-strip')).toContainText('Charge 0');
});

test('a saved engine address that does not answer falls back to this computer', async ({ page }) => {
  await page.evaluate(() => localStorage.setItem('chirally.playground.engineUrl', 'ws://127.0.0.1:9/engine'));
  await page.click('button.tab[title="React"]');
  const engine = page.locator('.panel-playground .pg-engine');
  await expect(engine.locator('.pg-dot.pg-ok, .pg-dot.pg-off')).toBeVisible({ timeout: 10000 });
  if (await engine.locator('.pg-dot.pg-off').count()) await expect(engine).toContainText('ws://127.0.0.1:9/engine');
  else await expect(engine).not.toContainText('127.0.0.1:9');
  // the address editor round-trips and "This computer" clears the saved address
  await engine.locator('button:has-text("Address")').click();
  await expect(page.locator('input[aria-label="Engine address"]')).toHaveValue('ws://127.0.0.1:9/engine');
  await page.locator('.panel-playground button:has-text("This computer")').click();
  expect(await page.evaluate(() => localStorage.getItem('chirally.playground.engineUrl'))).toBeNull();
});

/** Draws thiolate + methyl acrylate with the three curved arrows of the Michael addition. */
async function drawMichaelWithArrows(page: import('@playwright/test').Page): Promise<void> {
  await page.evaluate(() => {
    const app = (window as any).chirally;
    app.insertFromText('C[S-].C=CC(=O)OC', null);
    app.editor.clearSelection();
    app.editor.mutate('arrows', (doc: any) => {
      const atoms = [...doc.atoms.values()];
      const bonds = [...doc.bonds.values()] as any[];
      const S = atoms.find((a: any) => a.el === 'S');
      const co = bonds.find((b) => b.order === 2 && (doc.atoms.get(b.a).el === 'O' || doc.atoms.get(b.b).el === 'O'));
      const O5 = doc.atoms.get(doc.atoms.get(co.a).el === 'O' ? co.a : co.b);
      const carbonyl = co.a === O5.id ? co.b : co.a;
      const cc = bonds.find((b) => b.order === 2 && doc.atoms.get(b.a).el === 'C' && doc.atoms.get(b.b).el === 'C');
      const deg = (id: number) => bonds.filter((b) => b.a === id || b.b === id).length;
      const [beta, alpha] = deg(cc.a) === 1 ? [cc.a, cc.b] : [cc.b, cc.a];
      const ac = bonds.find((b) => (b.a === alpha && b.b === carbonyl) || (b.b === alpha && b.a === carbonyl));
      const add = (from: any, to: any) => { const id = doc.nextId++; doc.curved.set(id, { id, type: 'curved', electrons: 2, from, to, c1: { t: 0.3, h: -0.4 }, c2: { t: 0.7, h: -0.4 } }); };
      add({ type: 'atom', id: S.id }, { type: 'between', a: S.id, b: beta });
      add({ type: 'bond', id: cc.id }, { type: 'bond', id: ac.id });
      add({ type: 'bond', id: co.id }, { type: 'atom', id: O5.id });
    });
  });
}

test('curved arrows on the drawing steer the run and predict the product', async ({ page }) => {
  await drawMichaelWithArrows(page);
  await page.click('button.tab[title="React"]');
  const panel = page.locator('.panel-playground');
  await panel.locator('button:has-text("Use drawing")').click();
  await expect(panel.locator('.pg-note')).toContainText('forms S–C');
  await expect(panel.locator('.pg-steer')).toBeVisible();
  await expect(panel.locator('.pg-steer input').first()).toBeChecked();
  await expect(panel.locator('.pg-result')).toContainText('Your arrows predict');
  await expect(panel.locator('.pg-result code')).toContainText('[O-]');
  await expect(panel.locator('.pg-strip')).toContainText('Charge −1');
});

// Needs the engine to accept this page's origin: it skips under the default config (port 5199, refused by
// the engine's Origin check) and runs against the dev server on 5173.
test('with a running engine, an arrow-steered run sends the enolate back to the canvas', async ({ page }) => {
  test.setTimeout(120000);
  await drawMichaelWithArrows(page);
  await page.click('button.tab[title="React"]');
  const panel = page.locator('.panel-playground');
  await expect(panel.locator('.pg-dot.pg-ok, .pg-dot.pg-off')).toBeVisible({ timeout: 8000 });
  test.skip(await panel.locator('.pg-dot.pg-off').count() > 0, 'no local engine running');
  await panel.locator('button:has-text("Use drawing")').click();
  await panel.locator('select[aria-label="Medium"]').selectOption('water');
  await panel.locator('button:has-text("Collide")').click();
  await expect(panel.locator('.pg-result')).toContainText('The simulation shows', { timeout: 30000 });
  await expect(panel.locator('.pg-match')).toBeVisible({ timeout: 60000 });
  await expect(panel.locator('.pg-result .chip')).toHaveText('forced');
  await panel.locator('button:has-text("Pause")').click();
  const before = await page.evaluate(() => (window as any).chirally.editor.doc.arrows.size);
  await panel.locator('button:has-text("Send to canvas")').click();
  const after = await page.evaluate(() => {
    const doc = (window as any).chirally.editor.doc;
    const arrows = [...doc.arrows.values()] as any[];
    const oMinus = [...doc.atoms.values()].filter((a: any) => a.el === 'O' && a.charge === -1).length;
    return { n: arrows.length, above: arrows.at(-1)?.above, below: arrows.at(-1)?.below, oMinus };
  });
  expect(after.n).toBe(before + 1);
  expect(after.above).toBe('GFN2-xTB');
  expect(after.below).toMatch(/^forced · \d+\.\d ps$/);
  expect(after.oMinus).toBe(1);
  const shots = (globalThis as { process?: { env: Record<string, string | undefined> } }).process?.env.PG_SHOT;
  if (shots) await page.screenshot({ path: shots + '/full.png' });
});

// Engine-backed like the test above (skips without an engine that accepts this origin).
test('with a running engine, Energy profile computes a path and scrubs through it', async ({ page }) => {
  test.setTimeout(240000);
  await page.goto('/');
  await page.click('button.tab[title="React"]');
  const panel = page.locator('.panel-playground');
  await expect(panel.locator('.pg-dot.pg-ok, .pg-dot.pg-off')).toBeVisible({ timeout: 8000 });
  test.skip(await panel.locator('.pg-dot.pg-off').count() > 0, 'no local engine running');
  await panel.locator('select[aria-label="Experiment"]').selectOption('diels-alder-steered');
  await panel.locator('button:has-text("Collide")').click();
  const profile = panel.locator('button:has-text("Energy profile")');
  await expect(profile).toBeVisible({ timeout: 90000 });
  await expect(panel.locator('.pg-match')).toBeVisible({ timeout: 60000 });
  await profile.click();
  const box = panel.locator('.pg-path');
  await expect(box).toBeVisible();
  await expect(box).toContainText(/Relaxing|Scanning|elastic band|saddle/);
  await expect(box).toContainText('Converged', { timeout: 180000 });
  await expect(box).toContainText('Pathway shape only');
  await expect(box).not.toContainText('kcal/mol vs');
  const slider = box.locator('input[type=range]');
  await expect(slider).toBeEnabled();
  const max = Number(await slider.getAttribute('max'));
  expect(max).toBeGreaterThanOrEqual(10);
  await slider.fill('0');
  await slider.fill(String(max));
  const shots = (globalThis as { process?: { env: Record<string, string | undefined> } }).process?.env.PG_SHOT;
  if (shots) await page.screenshot({ path: shots + '/path.png' });
  await box.locator('button:has-text("Close")').click();
  await expect(box).toBeHidden();
});

// Engine-backed, and needs OrbMol-v2 on the engine (engine/refine.py); several minutes on a busy machine.
test('with a running engine, the bond-strength box ranks the tocopherol head group against phenol', async ({ page }) => {
  test.setTimeout(900000);
  await page.goto('/');
  await page.click('button.tab[title="React"]');
  const panel = page.locator('.panel-playground');
  await expect(panel.locator('.pg-dot.pg-ok, .pg-dot.pg-off')).toBeVisible({ timeout: 8000 });
  test.skip(await panel.locator('.pg-dot.pg-off').count() > 0, 'no local engine running');
  const box = panel.locator('details.pg-bde');
  await box.locator('summary').click();
  await box.locator('select[aria-label="Molecule"]').selectOption('pmc');
  await box.locator('button:has-text("Compute")').click();
  await expect(box).toContainText(/Phenol: |GFN2-xTB screen|relaxing/, { timeout: 30000 });
  await expect(box.locator('table, ol')).toBeVisible({ timeout: 880000 });
  test.skip(await box.locator('ol').count() > 0, 'engine has no OrbMol-v2: order only');
  await expect(box).toContainText('O–H (phenolic)');
  await expect(box).toContainText('Literature, weakest X–H: 77.1');
  const est = Number((await box.textContent())!.match(/weakest bond: ≈ (\d+)/)![1]);
  expect(est).toBeGreaterThanOrEqual(74);
  expect(est).toBeLessThanOrEqual(80);
});

// Engine-backed, and needs Egret-1t on the engine (engine/refine.py); a few minutes.
test('with a running engine, Refine barrier gives a Diels–Alder barrier at Egret-1t beside the experiment', async ({ page }) => {
  test.setTimeout(900000);
  await page.goto('/');
  await page.click('button.tab[title="React"]');
  const panel = page.locator('.panel-playground');
  await expect(panel.locator('.pg-dot.pg-ok, .pg-dot.pg-off')).toBeVisible({ timeout: 8000 });
  test.skip(await panel.locator('.pg-dot.pg-off').count() > 0, 'no local engine running');
  await panel.locator('select[aria-label="Experiment"]').selectOption('diels-alder-steered');
  await panel.locator('button:has-text("Collide")').click();
  await expect(panel.locator('.pg-match')).toBeVisible({ timeout: 90000 });
  await panel.locator('button:has-text("Energy profile")').click();
  const box = panel.locator('.pg-path');
  await expect(box).toContainText('Converged', { timeout: 180000 });
  const refine = box.locator('button:has-text("Refine barrier (Egret-1t)")');
  test.skip(await refine.count() === 0, 'engine has no Egret-1t');
  await refine.click();
  await expect(box).toContainText(/Egret-1t/, { timeout: 30000 });
  await expect(box.locator('.pg-barrier')).toBeVisible({ timeout: 860000 });
  const text = (await box.locator('.pg-barrier').textContent())!;
  const barrier = Number(text.match(/Barrier (?:≈ )?([\d.]+)/)![1]);
  expect(barrier).toBeGreaterThan(15);
  expect(barrier).toBeLessThan(32);
  await expect(box).toContainText('25.8');
  await expect(box).toContainText('no zero-point or thermal correction');
  await expect(box).not.toContainText('Pathway shape only');
});

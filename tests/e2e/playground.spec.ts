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

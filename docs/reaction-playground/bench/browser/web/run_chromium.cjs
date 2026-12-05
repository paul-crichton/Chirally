// Drives the pre-installed Playwright Chromium against the local static servers.
// Usage: node run_chromium.cjs <phase: probe|uff|ort>
const { chromium } = require('/opt/node-tools/node_modules/playwright');
const fs = require('fs');
const path = require('path');
const EXE = '/opt/pw-browsers/chromium-1243/chrome-linux64/chrome';
const RES = path.join(__dirname, '..', 'results');
const phase = process.argv[2] || 'probe';

async function withPage(args, url, fn) {
  const b = await chromium.launch({ executablePath: EXE, headless: true, args });
  const p = await b.newPage();
  const logs = [];
  p.on('console', (m) => logs.push(m.text()));
  p.on('pageerror', (e) => logs.push('PAGEERROR ' + e.message));
  await p.goto(url);
  try { return await fn(p); } catch (e) { return { error: String(e).slice(0, 300), logs: logs.slice(-5) }; } finally { await b.close(); }
}

(async () => {
  const out = {};
  if (phase === 'probe') {
    const variants = {
      default_headless: [],
      unsafe_webgpu: ['--enable-unsafe-webgpu'],
      unsafe_webgpu_vulkan_swiftshader: ['--enable-unsafe-webgpu', '--enable-features=Vulkan', '--use-angle=swiftshader', '--use-webgpu-adapter=swiftshader'],
      unsafe_webgpu_swiftshader_ignore_blocklist: ['--enable-unsafe-webgpu', '--ignore-gpu-blocklist', '--enable-unsafe-swiftshader', '--use-webgpu-adapter=swiftshader'],
    };
    for (const [k, args] of Object.entries(variants)) {
      for (const [port, label] of [[8701, 'coop_coep'], [8702, 'no_headers']]) {
        if (label === 'no_headers' && k !== 'default_headless') continue;
        out[`${k}__${label}`] = await withPage(args, `http://127.0.0.1:${port}/web/probe.html`, async (p) => {
          await p.waitForFunction(() => window.PROBE, null, { timeout: 30000 });
          return p.evaluate(() => window.PROBE);
        });
      }
    }
  } else if (phase === 'uff') {
    out.uff = await withPage([], 'http://127.0.0.1:8701/web/uff.html', async (p) => {
      await p.waitForFunction(() => window.DONE, null, { timeout: 600000 });
      return p.evaluate(() => globalThis.UFF_RESULTS);
    });
  } else if (phase === 'ort') {
    const rows = [];
    const cases = [];
    for (const threads of [1, 4]) for (const model of ['ani2x_m0_nbl_ef', 'ani1xnr_m0_nbl_ef', 'aimnet2_m0_ef', 'mace-off23_small_ef']) for (const sys of ['DA_pair', 'michael_w28']) cases.push({ threads, model, sys, ep: 'wasm', port: 8701 });
    cases.push({ threads: 4, model: 'ani2x_m0_nbl_ef', sys: 'michael_w28', ep: 'wasm', port: 8702 }); // no COOP/COEP: threads unavailable
    const wgArgs = ['--enable-unsafe-webgpu', '--enable-features=Vulkan', '--use-angle=swiftshader', '--use-webgpu-adapter=swiftshader'];
    for (const model of ['ani2x_m0_nbl_ef', 'aimnet2_m0_ef']) cases.push({ threads: 1, model, sys: 'DA_pair', ep: 'webgpu', port: 8701, args: wgArgs });
    for (const c of cases) {
      const r = await withPage(c.args || [], `http://127.0.0.1:${c.port}/web/ort.html?threads=${c.threads}&ep=${c.ep}`, async (p) => {
        await p.waitForFunction(() => window.READY, null, { timeout: 60000 });
        return p.evaluate(([m, s]) => window.runOrt(m, s), [c.model, c.sys]);
      });
      const row = { engine: `onnxruntime-web 1.31.1 ${c.ep} (chromium-1243 headless)`, ...c, ...r };
      delete row.args;
      rows.push(row);
      console.log(JSON.stringify(row));
    }
    out.ort = rows;
  }
  fs.writeFileSync(path.join(RES, `chromium_${phase}.json`), JSON.stringify(out, null, 1));
  console.log(JSON.stringify(out, null, 1).slice(0, 6000));
})();

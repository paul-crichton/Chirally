// Times the MLIP ONNX models with onnxruntime-web (wasm EP) or onnxruntime-node (CPU EP) in node.
// Usage: node ort_bench.mjs web|node <threads> [modelFilter]
import { readFileSync, writeFileSync, appendFileSync } from 'node:fs';

const [, , which = 'web', thr = '1', filter = ''] = process.argv;
const threads = +thr;
const ROOT = new URL('..', import.meta.url).pathname;
const OX = ROOT + '../mlip/onnx/';
const ort = which === 'web' ? await import('onnxruntime-web') : await import('onnxruntime-node');
if (which === 'web') {
  ort.env.wasm.numThreads = threads;
  ort.env.wasm.simd = true;
}
const index = JSON.parse(readFileSync(ROOT + 'onnx_feeds/index.json', 'utf8'));
const pkgVer = JSON.parse(readFileSync(ROOT + `node_modules/onnxruntime-${which}/package.json`, 'utf8')).version;
const median = (a) => { const s = [...a].sort((x, y) => x - y); return s[s.length >> 1]; };
const rows = [];
const sessions = {};
for (const it of index) {
  if (filter && !it.model.includes(filter)) continue;
  const file = OX + it.model + '.onnx';
  let sess = sessions[it.model];
  let loadMs = 0;
  if (!sess) {
    const t0 = performance.now();
    const opts = which === 'web'
      ? { executionProviders: ['wasm'], graphOptimizationLevel: 'all' }
      : { executionProviders: ['cpu'], intraOpNumThreads: threads, interOpNumThreads: 1, graphOptimizationLevel: 'all' };
    sess = sessions[it.model] = await ort.InferenceSession.create(readFileSync(file), opts);
    loadMs = performance.now() - t0;
  }
  const raw = JSON.parse(readFileSync(ROOT + 'onnx_feeds/' + it.feeds, 'utf8'));
  const feeds = {};
  for (const [k, [dt, data, shape]] of Object.entries(raw)) {
    const arr = dt === 'float32' ? Float32Array.from(data) : dt === 'int32' ? Int32Array.from(data) : BigInt64Array.from(data.map((v) => BigInt(v)));
    feeds[k] = new ort.Tensor(dt, arr, shape);
  }
  let out;
  try {
    out = await sess.run(feeds);
  } catch (e) {
    const r = { engine: `onnxruntime-${which} ${pkgVer} ${which === 'web' ? 'wasm' : 'cpu'}`, model: it.model, system: it.system, atoms: it.atoms, threads, error: String(e).slice(0, 300) };
    rows.push(r); console.log(JSON.stringify(r)); continue;
  }
  for (let k = 0; k < 5; k++) await sess.run(feeds);
  const ts = [];
  const tEnd = performance.now() + 4000;
  for (let k = 0; k < 40 || (k < 400 && performance.now() < tEnd && k < 40); k++) {
    const t = performance.now();
    await sess.run(feeds);
    ts.push(performance.now() - t);
  }
  const E = Number(out.energy.data[0]);
  const F = out.forces.data;
  const r = {
    engine: `onnxruntime-${which} ${pkgVer} ${which === 'web' ? 'wasm(simd' + (threads > 1 ? ',threads' : '') + ')' : 'cpu'}`,
    model: it.model, system: it.system, atoms: it.atoms, threads, note: it.note,
    median_ms: +median(ts).toFixed(3), min_ms: +Math.min(...ts).toFixed(3), n: ts.length,
    session_load_ms: loadMs ? +loadMs.toFixed(0) : undefined, energy_raw: E,
    OMP_NUM_THREADS: process.env.OMP_NUM_THREADS ?? 'unset',
  };
  if (it.system === 'DA_pair') {
    try {
      const tv = JSON.parse(readFileSync(OX + it.model + '_testvector_DA_pair.json', 'utf8'));
      const ef = tv.expected.forces_eV_per_A.flat();
      let maxdF = 0;
      for (let i = 0; i < 16 * 3; i++) maxdF = Math.max(maxdF, Math.abs(F[i] - ef[i]));
      r.dE_vs_testvector_eV = E - tv.expected.energy_eV_raw_output;
      r.max_dF_vs_testvector = maxdF;
    } catch {}
  }
  rows.push(r);
  console.log(JSON.stringify(r));
}
appendFileSync(ROOT + 'results/ort_js.jsonl', rows.map((r) => JSON.stringify(r)).join('\n') + '\n');
process.exit(0);

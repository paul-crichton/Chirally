// AIMNet2 forces: onnxruntime-web wasm 1 thread vs 4 threads (separate processes) on michael_w14/w28.
import { readFileSync, writeFileSync } from 'node:fs';
const [, , thr, sys] = process.argv;
const ROOT = new URL('..', import.meta.url).pathname;
const ort = await import('onnxruntime-web');
ort.env.wasm.numThreads = +thr;
const sess = await ort.InferenceSession.create(readFileSync(ROOT + '../mlip/onnx/aimnet2_m0_ef.onnx'), { executionProviders: ['wasm'] });
const raw = JSON.parse(readFileSync(ROOT + `onnx_feeds/aimnet2_m0_ef__${sys}.json`, 'utf8'));
const feeds = {};
for (const [k, [dt, data, shape]] of Object.entries(raw)) feeds[k] = new ort.Tensor(dt, dt === 'float32' ? Float32Array.from(data) : dt === 'int32' ? Int32Array.from(data) : BigInt64Array.from(data.map(BigInt)), shape);
const F = [];
for (let r = 0; r < 3; r++) { const o = await sess.run(feeds); F.push(Array.from(o.forces.data)); }
writeFileSync(ROOT + `results/aimnet_wasm_forces_t${thr}_${sys}.json`, JSON.stringify(F));
process.exit(0);

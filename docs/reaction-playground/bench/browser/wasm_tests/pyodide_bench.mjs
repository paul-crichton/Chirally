// Loads Pyodide (npm package) in node, reports package availability, runs py/numpy_bench.py.
import { loadPyodide } from 'pyodide';
import { readFileSync, writeFileSync } from 'node:fs';

const ROOT = new URL('..', import.meta.url).pathname;
const t0 = performance.now();
const py = await loadPyodide();
const tLoad = performance.now() - t0;
const out = { pyodide_version: py.version, load_ms: +tLoad.toFixed(0) };
const t1 = performance.now();
await py.loadPackage(['numpy']);
out.numpy_load_ms = +(performance.now() - t1).toFixed(0);
// availability check through the lockfile the runtime itself uses
const lock = JSON.parse(readFileSync(ROOT + 'node_modules/pyodide/pyodide-lock.json', 'utf8'));
const want = ['pyscf', 'ase', 'rdkit', 'openmm', 'tblite', 'xtb', 'psi4', 'torch', 'onnxruntime', 'scipy', 'scikit-learn', 'sisl', 'freesasa', 'biopython'];
out.available = Object.fromEntries(want.map((w) => [w, lock.packages[w]?.version ?? null]));
// try micropip for pure-python ase from PyPI
try {
  await py.loadPackage('micropip');
  const t2 = performance.now();
  await py.runPythonAsync("import micropip\nawait micropip.install('ase')\nimport ase\nASEV = ase.__version__");
  out.micropip_ase = { ok: true, version: py.globals.get('ASEV'), ms: +(performance.now() - t2).toFixed(0) };
} catch (e) {
  out.micropip_ase = { ok: false, error: String(e).split('\n').slice(-3).join(' | ').slice(0, 300) };
}
const code = readFileSync(ROOT + 'py/numpy_bench.py', 'utf8');
let captured = '';
py.setStdout({ batched: (s) => { captured += s + '\n'; } });
await py.runPythonAsync(code);
out.bench = JSON.parse(captured.trim().split('\n').pop());
console.log(JSON.stringify(out, null, 1));
writeFileSync(ROOT + 'results/pyodide_bench.json', JSON.stringify(out, null, 1));

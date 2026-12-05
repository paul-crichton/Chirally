// Tiny static server. COI=1 adds COOP/COEP headers (cross-origin isolation for SharedArrayBuffer / wasm threads).
import http from 'node:http';
import { readFile } from 'node:fs/promises';
import path from 'node:path';
const ROOT = path.resolve(new URL('..', import.meta.url).pathname);
const MLIP = path.resolve(ROOT, '../mlip/onnx');
const port = +process.argv[2], coi = process.argv[3] === '1';
const types = { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.wasm': 'application/wasm', '.json': 'application/json', '.onnx': 'application/octet-stream' };
http.createServer(async (req, res) => {
  const u = decodeURIComponent(new URL(req.url, 'http://x').pathname);
  const file = u.startsWith('/mlip_onnx/') ? path.join(MLIP, u.slice(11)) : path.join(ROOT, u);
  if (!file.startsWith(ROOT) && !file.startsWith(MLIP)) { res.writeHead(403); return res.end(); }
  try {
    const data = await readFile(file);
    const h = { 'Content-Type': types[path.extname(file)] ?? 'application/octet-stream', 'Cache-Control': 'no-store' };
    if (coi) { h['Cross-Origin-Opener-Policy'] = 'same-origin'; h['Cross-Origin-Embedder-Policy'] = 'require-corp'; h['Cross-Origin-Resource-Policy'] = 'same-origin'; }
    res.writeHead(200, h); res.end(data);
  } catch { res.writeHead(404); res.end('not found'); }
}).listen(port, '127.0.0.1');

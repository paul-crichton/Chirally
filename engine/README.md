# Chirally reaction engine

A small local service that gives the Reaction Playground GFN2-xTB energies, gradients, bond orders and charges. It wraps [tblite](https://github.com/tblite/tblite) (LGPL-3.0-or-later).

## Run it

You need [uv](https://docs.astral.sh/uv/). On macOS the tblite wheel requires macOS 15 or later.

```
uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/chirally_engine.py
```

The engine listens on `127.0.0.1:8766`, so only this computer can reach it. `npm run dev` proxies `/engine` to it, which gives the page and the engine the same origin.

## Settings (environment variables)

| Variable | Default | Meaning |
|---|---|---|
| `CHIRALLY_ENGINE_PORT` | 8766 | Port to listen on |
| `CHIRALLY_ENGINE_ORIGINS` | – | Extra allowed page origins, comma-separated. The Vite dev and preview ports on localhost are always allowed |
| `CHIRALLY_ENGINE_TOKEN` | – | If set, clients must send this token in their `hello` message |
| `CHIRALLY_ENGINE_MAX_ATOMS` | 200 | Largest system accepted |
| `CHIRALLY_ENGINE_HOST` | 127.0.0.1 | Bind address. Keep it local and put a reverse proxy in front |
| `CHIRALLY_ENGINE_SLOTS` | min(4, CPUs) | Computations run at once; further requests queue |
| `CHIRALLY_ENGINE_CPUS` | – | Linux only: one core per slot, e.g. `0,2,4,6` for P-cores |
| `CHIRALLY_ENGINE_MAX_SESSIONS` | 8 | Open sessions allowed; more are refused with code `busy` |

`GET /health` answers `{"ok": true, "sessions": …}` for monitoring. To run the engine on a server, see `deploy/README.md`. To check concurrency, run `engine/bench_concurrency.py [url] --sessions 4`.

## Behaviour

- **One session per WebSocket connection.** Each step reuses the previous wavefunction as its start guess. This is faster and gives fewer SCF failures.
- **The electronic temperature is fixed for the whole session.** Switching it mid-trajectory injects heat (see `docs/reaction-playground/decision.md`, section 2b). If the SCF fails, the engine retries once from a fresh guess and otherwise reports `scf_failed`. The simulation core then undoes the step and damps the velocities.
- **Every request is validated:** atom count, element range, finite coordinates, consistent charge and spin, and message size.
- **Pages from other origins are refused** with HTTP 403.

## Energy profiles (path jobs)

`{"op": "neb", ...}` finds a minimum-energy path between two structures with the same atom order (see the protocol in `chirally_engine.py`). It relaxes both ends and scans along the bonds that change. Then it refines the highest point to a saddle point; without changing bonds it uses an IDPP elastic band instead. Progress streams as `progress` messages, `{"op": "cancel", "job": id}` stops it, and the session's own `compute` calls keep answering meanwhile. Path jobs have their own queue:

| Variable | Default | Meaning |
|---|---|---|
| `CHIRALLY_ENGINE_PATH_SLOTS` | 1 | Path jobs run at once; more wait |
| `CHIRALLY_ENGINE_PATH_CPUS` | – | Linux only: cores for path jobs, e.g. `8,9,10,11` (E-cores) |
| `CHIRALLY_ENGINE_PATH_SECONDS` | 900 | Time limit per job |

## Better barriers and bond strengths (optional machine-learned levels)

GFN2-xTB gives the path's shape, not its barrier. Two machine-learned levels can recompute the numbers; each
needs its weights in `~/.cache/chirally/models` (commands in `refine.py`) and runs in a worker process
(`refine_worker.py`), because torch and tblite each bring an OpenMP runtime and crash in one process. The engine
starts the worker with `uv`, which downloads torch (about 1 GB) the first time. Weights load only when their
SHA-256 matches the hash pinned in `refine.py`.

| Level | Licence | Covers | Used for |
|---|---|---|---|
| Egret-1t (MACE, trained on transition states) | MIT | Neutral, closed-shell; H C N O F P S Cl Br I | Path barriers (`refine`) |
| OrbMol-v2 (trained on ωB97M-V/def2-TZVPD) | Apache 2.0 | Any charge and spin; H–Bi | Path barriers for ions and radicals; X–H bond strengths (`bde`) |

- `{"op": "refine", ...}` takes a path result: it relaxes both ends at the new level and climbs from the GFN2 saddle to that level's saddle. About 0.3 s per call for 16 atoms on an idle M4, so a few minutes per barrier.
- `{"op": "bde", ...}` screens every X–H of a molecule with GFN2-xTB and recomputes the weakest at OrbMol-v2. Phenol, computed the same way, is the reference the app compares with.
- Both are gas phase and give electronic energies (no zero-point or thermal correction).

| Variable | Default | Meaning |
|---|---|---|
| `CHIRALLY_MODEL_DIR` | `~/.cache/chirally/models` | Weights folder |
| `CHIRALLY_REFINE_PYTHON` | uv with pinned torch, mace-torch, orb-models | Command for the worker's Python |
| `CHIRALLY_REFINE_THREADS` | 1 | torch threads in the worker |

## Test it

```
uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_engine.py
uv run --python 3.12 --with numpy engine/test_neb.py           # path maths on analytic surfaces
uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_path.py   # SN2 and Diels–Alder paths vs scans (~1 min)
uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_refine.py # Egret-1t Diels–Alder barrier vs its own scan (minutes)
uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_bde.py    # OrbMol-v2 X–H bond strengths vs literature (minutes)
```

To test the TypeScript simulation core against a running engine:

```
CHIRALLY_ENGINE_URL=ws://127.0.0.1:8766 npx vitest run tests/engine.integration.test.ts
```

# Reaction Playground: handoff

This folder holds the research, benchmarks and plan for adding a real-time "draw molecules, collide them, watch the reaction" mode to Chirally. Read this file first, then `decision.md`.

Published version of the plan, with a replay of six benchmark collisions: https://claude.ai/artifact/3pRUSzfQubwbomXoHWWf6w (private to the owner until shared).

## Where things stand

- **Done:** research, three benchmark campaigns (xTB, ML potentials, in-browser engines), a reviewed decision document (`decision.md`, version 2) and the replay page (`page/`).
- **Measured on the M4 (5 Dec 2026):** speed benchmark, 20-seed collision ensembles and ORCA DFT barriers. See `m4/RESULTS.md`. The M4 is 2.3–3.4× the cloud machine (16 atoms ≈ 385 fs/s). Collision outcomes are chaotic, so report them as ensembles. GFN2-xTB barriers are 10–16 kcal/mol too low against ωB97M-V. Implicit water fails for OH⁻ even at DFT level.
- **Phase 1 done (5 Dec 2026):** `src/chem/3d/uff.ts` now uses a Verlet pair list (1.5 Å skin, rebuilt when an atom moves more than half of it). Van der Waals and Coulomb terms switch smoothly to zero between 10 and 12 Å, so the energy is a smooth function of position whatever the list state. `tests/uffNeighbors.test.ts` covers the collision (old code: carbons passed within 0.22 Å), rebuild-independence and smoothness through the switch. Not done: a force cap. That belongs in the Playground integrator, not in `energy()`, because the minimiser needs the true gradient.
- **Phase 2 first slice done (5 Dec 2026):** a **React** tab in the sidebar (`src/app/panels/playground.ts`).
  - **Engine:** `engine/chirally_engine.py`, a local GFN2-xTB WebSocket service; see `engine/README.md`.
  - **Simulation core:** `src/sim/core.ts`, with velocity Verlet, FIRE, staged Bussi thermostat, launcher, drag, restraints, wall, work bookkeeping and SCF recovery.
  - **Bonds:** `src/sim/bonds.ts`, bond perception from Wiberg bond orders with hysteresis. Solid from 0.55, so dative bonds near 0.6 count as bonds.
  - **Scenes:** `src/sim/scene.ts` builds and places fragments; `src/sim/presets.ts` holds 8 presets with measured notes.
  - **View:** `src/sim/view.ts`, the canvas renderer.
  - **Before each first Collide,** each molecule is relaxed on its own with GFN2-xTB. This removes UFF strain that otherwise heated the start to 450–800 K.
  - **Tests:** `tests/sim.test.ts`, `tests/playgroundScene.test.ts`, `tests/e2e/playground.spec.ts`, and `tests/engine.integration.test.ts`, which runs only when `CHIRALLY_ENGINE_URL` is set.
- **Phase 2 complete (6 Dec 2026):**
  - **Acceptance runs:** `tests/playground.acceptance.test.ts`, 5 seeds per preset against the live engine, 2 ps cap, product must hold 400 fs. Run: `CHIRALLY_ENGINE_URL=ws://127.0.0.1:8766 CHIRALLY_ACCEPT=1 npx vitest run --silent=false tests/playground.acceptance.test.ts` (about 8 minutes).

    | Preset | Reacted | Notes |
    |---|---|---|
    | BH₃ + NH₃ (relax) | 5/5 | dative B–N |
    | Thiolate + acrylate, gas | 5/5 | first at 160–1120 fs |
    | Thiolate + acrylate, water | 4/5 | first at 130–290 fs |
    | Cl⁻ + CH₃Br, push | 5/5 | forced; C–Br breaks |
    | CH₃• + CH₃•, singlet | 5/5 | first at 60–115 fs |
    | CH₃• + CH₃•, triplet | 0/5 | |
    | HOO• + pentadiene | 5/5 | first at 90–140 fs |
    | OH⁻ + methyl acetate, water | 5/5 | first at 95–150 fs |
    | OH⁻ + CH₃Cl, water | 0/5 | |

    No SCF failures. Engine time per step 1.6–9 ms (8–17 atoms).
  - **Placement fix:** a terminal O, S or halogen with one neighbour (thiolate, alkoxide, peroxyl) is now approached at 105° to its bond, where the lone pairs or SOMO are, not along it. Before this, the thiolate presets reacted 0/5, because the sulfur met the alkene with its C–S axis.
  - **Impact parameter:** for an aimed shot it is measured between the reactive atoms, so 0 keeps them facing. It used to be measured between centres of mass, which knocked the reactive atoms out of line.
  - **Safari:** checked with Playwright's WebKit 26 build. All presets run with no page errors. Headless frame rate: methyl radicals about 160 fs/s, thiolate in water about 50 fs/s. Not yet checked in a real Safari window.
  - Shared run setup in `src/sim/run.ts`, used by both the panel and the acceptance runner.
  - Arrow-driven steering and product mapping came in Phase 4 (below).
- **Phase 3, Mac-side work done (6 Dec 2026); the i5 itself is not set up yet:**
  - **Spin from structure:** unpaired electrons now come from valence, not only from electron-count parity. So `[CH3]` is a doublet, `O=O` or `[O][O]` is a triplet, and the spin menu lists every coupling (CH₃• + O₂: doublet or quartet). A lone radical species starts in its ground state; two or more radicals start low-spin, so they can pair up.
  - **New presets:**
    - CH₃• + O₂: doublet 5/5 (CH₃OO•, through either oxygen), quartet 0/5. The doublet needs a 1000 K electronic temperature: at 300 K its SCF fails at long range. This is now the default for low-spin couplings of three or more unpaired electrons.
    - OH⁻ (3 explicit waters) + methyl acetate: 0/5, against 5/5 with implicit water alone.
  - **Explicit waters:** `withWaters`/`solvate` in `scene.ts`, and an "Explicit waters" control (none, 3 or 6). Waters are hydrogen-bonded to the anion (or the first reactive atom) at O···X 2.75 Å, with one O–H pointing at it, at least 75° from the attack direction. They are pre-relaxed together with their host as one cluster, launched with it, and count as part of it for contact detection. The strip shows "+ n explicit waters".
  - **NVE check:** OH⁻ + CH₃Cl in ALPB water for 2 ps drifted 1 meV (limit 50 meV), with no SCF failures.
  - **SCF give-up:** after 20 SCF failures in a row a run stops with a clear message, instead of retrying the same geometry forever.
  - **Engine capacity:** compute slots (`CHIRALLY_ENGINE_SLOTS`; extra requests queue), Linux core pinning (`CHIRALLY_ENGINE_CPUS`), a session cap (`CHIRALLY_ENGINE_MAX_SESSIONS`, refused as "busy"), `CHIRALLY_ENGINE_HOST`, and `GET /health`. 18 engine checks.
  - **Concurrency:** `engine/bench_concurrency.py`. On the M4, four 17-atom sessions run at most 22% slower than one alone (limit 25%), unpinned.
  - **Engine address:** the React tab has **Address…** (a ws/wss address plus a token, saved in this browser). If the saved engine does not answer, the tab falls back to this computer's engine. If the engine stops mid-run, the scene is kept and **Resume** continues on a new connection with the same positions, velocities and time (`Simulation.rebind`). Checked by killing and restarting the engine in the browser: the run continued from 2356 to 4805 fs.
  - **i5 deployment kit:** `engine/deploy/`, with a conda-forge environment (tblite-python 0.8.0), a hardened systemd unit, an env template, a Caddyfile (TLS, LAN-only, `/engine` plus the static app) and step-by-step notes. **Not yet run on the i5.**
  - **Still to do in Phase 3, on the i5:**
    - install it;
    - check P-core numbering with `lscpu --extended`;
    - run `engine/test_engine.py` and `engine/bench_concurrency.py wss://<host>/engine --token … --origin https://<host>`;
    - trust Caddy's root certificate on the Mac;
    - try the address fallback in Safari.
- **Phase 4 done (7 Dec 2026):** arrow-driven steering and product mapping.
  - **Steering from curved arrows** (`src/sim/steer.ts`): "Use drawing" reads the first unapplied arrow group on the molecules used, applies it with the mechanism engine and diffs the bonds. Bonds to form become pull restraints (k 161 kcal/mol/Å², 0.5 ps ramp to the bonded length, released at Wiberg order 0.5). Bonds to break are pulled apart only with the opt-in "Also pull breaking bonds apart" (released at 0.25). Hydrogen moves are found from the change in H counts, and the H nearest the acceptor is pulled. The first intermolecular bond to form sets the aim and the 3.6 Å placement.
  - **Product perception** (`src/sim/perceive.ts`): xyz2mol-style. Connectivity comes from the live solid bonds; integer bond orders, formal charges and radicals are chosen to meet the run's total charge and spin, at the lowest cost against the Wiberg orders and the engine's partial charges. Bond orders are enumerated per conjugated block, and charge and spin are combined by dynamic programming. Intact explicit waters are left out.
  - **Readout:** "Your arrows predict … / The simulation shows … · held N fs · label", with "Matches, but forced: a match under restraint does not show the mechanism is right". **Send to canvas** puts a drawn reaction's product beside its reactants as a mechanism step (same drawing atoms, labelled arrow "GFN2-xTB" / "forced · 0.5 ps"); presets go in as a reaction scheme.
  - **New preset:** butadiene + ethylene Diels–Alder, arrow-steered (s-cis diene, two pulls).
  - **Acceptance (live engine, 5 seeds):** steered Diels–Alder gives cyclohexene 5/5 at about 0.4 ps, labelled forced, peak restraint 14 kcal/mol. Thiolate + acrylate in ALPB water: 4/5 reacted, and every one perceived as `COC([O-])=CCSC`, the enolate with charge −1.
  - **Tests:** `tests/perceive.test.ts` (15), `tests/steer.test.ts` (4), two new cases in `tests/e2e/playground.spec.ts`. The engine-backed one (arrows → Collide in water → forced match → Send to canvas gives the enolate) skips under the default Playwright config, because the engine refuses origin `localhost:5199`; run it against the dev server on 5173.
- **Phase 5, first part done (8 Dec 2026):** energy profiles on the Mac engine, GFN2-xTB only.
  - **Energy profile button** (React tab, once a run has made something new): the start of the run and the structure on screen become the two ends. The product keeps the reactant's atom order, is aligned onto it (Kabsch) and has the hydrogens on each atom renumbered to sit nearest their counterparts (`src/sim/path.ts`), so a methyl that turned 120° does not swap hydrogens through each other. The profile plots energy against distance along the path, **with no energy scale**, marks the saddle point ‡, and has a slider and Play to step through the path in 3D. Text: "Pathway shape only … no barrier number is shown".
  - **Engine path job** (`op: "neb"`, `engine/neb.py`): it relaxes both ends and finds the bonds that change from the Wiberg orders. Then it runs a relaxed scan along Σ(forming lengths) − Σ(breaking lengths) and refines the scan's highest point to a true saddle point by climbing along that coordinate. When no bond changes (a conformer change), it builds an IDPP path, relaxes it as a nudged elastic band and refines the band's top. Progress messages stream; the job can be cancelled. It runs on its own queue (`CHIRALLY_ENGINE_PATH_SLOTS`, `CHIRALLY_ENGINE_PATH_CPUS` for the i5's E-cores) while the session's dynamics keep running.
  - **Deviation from the plan (measured):** a plain climbing-image NEB with IDPP was built first and failed on the Diels–Alder (70 kcal/mol downhill). Its images slid off the narrow ridge into the product basin even with 21 images and stiffer springs, and the "barrier" came out about 6 kcal/mol too low. Two bugs were also found and fixed on the way: FIRE step sizes copied from ASE's eV defaults were about 5x too large in kcal/mol, and steering the scan toward the product's exact conformer made a +76 kcal/mol spike. The scan-plus-saddle method gives the same saddle as an independent synchronous scan.
  - **Acceptance:**
    - Cl⁻ + CH₃Cl (gas, Tel 1000 K): the path follows a relaxed GFN2 scan to 0.08 kcal/mol RMS. Its barrier above the ion–dipole complex is 10.60 vs the scan's 10.60, and its top is mid-path.
    - Diels–Alder: the saddle is +5.19–5.20 kcal/mol above the separated reactants, at C···C 2.31/2.32 Å. A synchronous relaxed scan at the same settings tops out at 5.19 at 2.32 Å (`decision.md`: 5.2). The experimental ΔH‡ ≈ 25.8 is shown for information only. Converged, 0 SCF failures, about 25 s on the M4.
    - Where these run: `engine/test_path.py` (with a fixture from a steered run), `tests/playground.acceptance.test.ts` (steered run → panel path → live engine) and a browser test (Collide → Energy profile → converged → scrub → Close).
- **Phase 5, second part (8 Dec 2026):** barrier numbers and X–H bond strengths from machine-learned levels on the Mac.
  - **Refinement levels** (`engine/refine.py`, `engine/refine_worker.py`): Egret-1t (MIT; neutral closed-shell) and OrbMol-v2 (Apache 2.0; any charge and spin, trained on ωB97M-V/def2-TZVPD). Weights live in `~/.cache/chirally/models` and load only against pinned SHA-256 hashes. The models run in a separate worker process, because torch and tblite each ship an OpenMP runtime and abort when loaded together. Egret-1t was "not on PyPI", but its weights are on GitHub (rowansci/egret-public) and run with mace-torch. g-xTB still needs the i5.
  - **Refine barrier** button in the Energy profile box: the engine relaxes both ends at Egret-1t and climbs from the GFN2 saddle to the Egret-1t saddle along the same coordinate (`op: "refine"`). The box then shows "Barrier X kcal/mol · reaction energy Y", the level of theory, "potential energy, no zero-point or thermal correction", a gas-phase warning when the run was in water, and, for the Diels–Alder preset, the experimental ΔH‡ ≈ 25.8 for information. The plot keeps the GFN2 shape.
  - **Compare X–H bond strengths** (React tab, `src/app/panels/bondStrengths.ts`, engine `op: "bde"`): examples (phenol, the tocopherol head group PMC, BHT, 1,4-pentadiene for linoleate's bis-allylic CH₂, 2-pentene for oleate) or the selected molecule. GFN2-xTB screens every atom carrying hydrogens; the three weakest are recomputed at OrbMol-v2. Phenol computed the same way is the reference: the table shows each bond and its difference from phenol, and the weakest gets an estimate of 87.5 + that difference. Literature anchors are shown where checked (α-tocopherol 77.1, Lucarini 1994; 1,4-pentadiene 76.4, Trenwith 1982). Without OrbMol the tool gives the GFN2 order only, with no numbers. Bonds are named by `src/sim/bde.ts` (phenolic, bis-allylic, allylic, benzylic, …).
  - **L-BFGS** (`engine/neb.py`) for the ML relaxations: 2.5x fewer steps than FIRE on PMC and its radical.
  - **Refinement method, after two measured failures:** climbing from the GFN2 saddle on the Egret-1t surface ran away (to +158 kcal/mol, where the model is unphysical), and a one-way Egret scan jumps between two tracks (23.3 → 16.4 kcal/mol). The engine now scans across the top from both sides at the new level, keeps the lower energy at each point, climbs from the top along two tangents (with a runaway guard), and takes the lowest converged saddle at 1 kcal/mol/Å (the usual 0.05 eV/Å NEB criterion). If none converges it reports the scan maximum, which the app shows as "Barrier ≈ X … approximate".
  - **Acceptance:**
    - X–H bond strengths (`engine/test_bde.py`, OrbMol-v2), relative to phenol O–H (90.5 electronic): PMC −10.4 (literature −10 to −11.6), 1,4-pentadiene −11.8 (−10.6 to −12.3), BHT −7.0 (about −7). Ranking right. **Pass.** Under heavy machine load: phenol 54 s, PMC 185 s. Browser test: the tocopherol head group's estimate lands at 74–80 next to the literature 77.1. **Pass.**
    - Two bugs found on the way: BHT's tert-butyl radical pulled the phenolic hydrogen over while relaxing, which gave a fake "C–H" equal to the O–H. Such sites are now detected and left out. A phenol embedded with its O–H at exactly 90° sat on the rotational saddle (87.0 instead of 90.5); the molecule now gets a small seeded nudge and a tight GFN2 relaxation first.
    - Diels–Alder at Egret-1t (`engine/test_refine.py`), first try (8 Dec): **fail**. No climb converged. Egret-1t's ridge is so steep that a restrained scan with a soft spring (k 600) jumps over it, which showed up as a 22 kcal/mol "cliff" between C···C 2.01 and 1.98 Å.
- **Phase 5, third part (10 Dec 2026):**
  - **Dimer saddle search** (`neb.dimer_saddle`, Kästner–Sherwood rotation): before each step it turns to the lowest-curvature direction, so it follows the real reaction mode instead of a fixed guess. The refine job now tries it first, then the old climbs, then the scan maximum. Default convergence 0.5 kcal/mol/Å. On the Diels–Alder it converges in about 60 steps (41 s on an idle M4) to a true saddle (negative curvature) at C···C 2.00/2.00 Å.
  - **Egret-1t Diels–Alder:** saddle 22.44 kcal/mol above the separated reactants (23.95 above the relaxed start), reaction −46.4; GFN2 5.2; experiment ΔH‡ ≈ 25.8. Egret-1t's own synchronous scan, with a stiff spring (k 5000) and 0.01 Å steps, rises smoothly to 22.44 at 2.00 Å, with no cliff: the saddle sits exactly at its maximum. **Pass.** (`decision.md` had 24.4 from a different protocol.)
  - **OrbMol-v2 for ions and radicals:** the app now refines charged or open-shell paths at OrbMol-v2 (Egret-1t only covers neutral closed-shell). Cl⁻ + CH₃Cl (`engine/test_refine.py sn2`): symmetric saddle (C–Cl 2.316/2.314 Å) at fmax 0.07, 14.2 kcal/mol above the ion–dipole complex (high-level theory ≈ 13, from memory), 47 s. **Pass.**
  - **Multistep profiles:** when an energy profile starts from the structure the previous one ended at (same SMILES), the box joins them into one profile (shape only). Once every step is refined at the same level it lists each step's barrier and reaction energy and the highest saddle point above the first start. Workflow: run step 1 → Energy profile → Send to canvas → draw the next arrows on the product → Use drawing → run → Energy profile. Typechecked, but **not yet exercised end to end** in a browser test.
  - **Browser tests (engine-backed, against 5173):** Refine barrier on the steered Diels–Alder (3.9 min) and the bond-strength box (2.1 min) both pass.
  - **Not done yet (rest of Phase 5):**
    - g-xTB refinement (i5 only).
    - AIMNet2-NSE first pass: skipped for now. Its broad barrier error (WTMAD-2 16.6) is worse than GFN2's, and Egret-1t and OrbMol now cover the job.
    - A browser test of a two-step chain (e.g. saponification: addition, then elimination).
- **Branch:** `claude/cool-noether-4yb04b`. All earlier Chirally work (the arrow-pushing simulator and its review fixes) is committed on it.

## Decisions the user has made

- **The engine runs on the M4 MacBook first**, at localhost. The i5-1240P box (8 GB) becomes the always-on server later. The in-browser engine comes last (Phase 6).
- **Build order:** Phase 1 (fix the UFF pair-list bug), then Phase 2 (simulation core, Mac engine service, first presets). See section 7 of `decision.md`.

## Open questions to ask the user

- MacBook Air or Pro, and which macOS version? The tblite wheel needs macOS 15 or later.
- Is the i5 the Proxmox host? LAN-only or public? Anyone besides the user?
- Which reaction classes matter most (ester hydrolysis, Michael additions, autoxidation, antioxidants)?
- Commercial use? It decides whether MACE-OFF can be used at all, and the licensing of any shipped WASM.

## Next steps

### Phase 0: measure on the Mac (about 1–2 days)

Run the benchmark (needs macOS 15+, takes 1–2 minutes):

```
cd docs/reaction-playground/bench
uv run --python 3.12 --with tblite==0.8.0 --with numpy chirally_sim_bench.py
```

Compare the output with `bench/reference_result_cloud_xeon.json`. The Mac wheel bundles OpenBLAS, so compare 32- and 59-atom results with the MKL columns in `decision.md` section 2a (12.3 and 34.7 ms per step), not the reference-BLAS ones. Also record `sysctl hw.model` and `sw_vers`. The other Phase 0 checks are listed in section 7.

### Phase 1: UFF pair-list fix (own commit, about 2–4 days)

- **Bug:** `src/chem/3d/uff.ts` builds the non-bonded pair list once, at construction (about lines 242–272; the 12 Å cutoff is at line 243). `energy()` never rebuilds it, and there is no force cap. Molecules that start more than 12 Å apart pass through each other.
- **Related:** `src/chem/3d/embed.ts` (about line 64) lays separate molecules out in a row 3.5 Å apart.
- **Fix:** a Verlet list with a 1–2 Å skin, rebuilt when any atom moves more than half the skin; a force cap; shifted Coulomb.
- **Acceptance:** a vitest test. Two molecules started 14 Å apart and pushed together at 30 kcal/mol in a short test-harness UFF MD never get closer than 2.5 Å (C–C). All existing tests still pass.

### Phase 2: core, Mac engine and first presets (about 2.5–3.5 weeks)

- **Engine service** (Python): `tblite.interface` with wavefunction reuse; msgpack over WebSocket; bound to 127.0.0.1:8766; checks the Origin header and a session token.
- **Development wiring:** proxy it from Vite with `server.proxy['/engine'] = { target: 'ws://127.0.0.1:8766', ws: true }`.
- **TypeScript side:** an `Engine` interface and RemoteEngine. A Playground panel with Relax and Collide modes. The collision launcher: COM energy with thermal context, impact parameter, aimed shot, "start in contact", high-energy labels.
- **Engine handling:** fixed electronic temperature per trajectory; ALPB by default for ions.
- **Display:** live bonds from Wiberg bond orders; charge chip; energy plot with work and peak-restraint readout; honesty strip.
- **Presets:** BH₃ + NH₃, thiolate + acrylate (gas and ALPB), Cl⁻ + CH₃Br, Diels–Alder as a labelled high-energy shot.
- **Full acceptance tests:** `decision.md` section 7.

## Technical rules already settled (details in `decision.md`)

- **Engine:** GFN2-xTB through `tblite.interface`, passing the previous result back as the next guess.
- **Electronic temperature: one per trajectory, never toggled step by step.** Switching injected up to 15 kcal/mol of heat. Use 300 K for neutral, radical and ALPB runs, and 1000 K for gas-phase hard anions such as OH⁻. Show the value in the bias label.
- **ALPB implicit water by default for ion pairs.** Gas-phase anions leak charge between molecules (a thiolate keeps only about −0.7 e).
- **MD:** dt 0.5 fs, real hydrogen masses, NVE until first contact, then a strong thermostat. Launch in the centre-of-mass frame.
- **Bonds from Wiberg bond orders**, with a distance bound and a 3-frame moving average. The thresholds used by `page/player.js`:
  - solid when the order is ≥ 0.75 and d < 1.3 × the sum of covalent radii;
  - delocalised from 1.3, double from 1.55, triple from 2.5;
  - dashed (forming or breaking) from 0.3 to 0.75 when d < 1.55 × the sum.
- **Open-shell bond orders from tblite 0.8.0** must be read as `bo.ravel().reshape(2, n, n).sum(0)` (see `bench/xtb/scripts/common.py`, `XTB.bond_orders`).
- **Every steered result is labelled** spontaneous, assisted or forced. Barrier numbers appear only after refinement with a better method.
- **Never pin more than 1 thread per session** below about 30 atoms.

## Folder map

| Path | Contents |
|---|---|
| `decision.md` | Decision document v2: measurements, options, design, hardware, roadmap, risks |
| `page/` | Replay page: `reaction-playground.html` (built), `trajectories.json`, and the sources `shell.html`, `player.js`, `build.py`, `make_traj.py`, `add_qm.py` |
| `bench/chirally_sim_bench.py` | Standalone benchmark for the Mac or i5 |
| `bench/xtb/` | Dedicated xTB benchmark: scripts, results (JSON), and the six trajectories shown on the page |
| `bench/mlip/` | ML-potential benchmark: scripts and results. ONNX models and trajectories are not committed; regenerate them with the scripts |
| `bench/browser/` | In-browser engine benchmark: UFF timing, onnxruntime-web, Chromium probe, Pyodide |
| `evidence/` | Raw research and verification output, benchmark summaries, the v1 document and its critique |

Data files may still mention the old cloud-session paths (`/tmp/claude-0/...`). Those are provenance only. `.log` files are ignored by git, so the JSON files carry the data.

### Rebuilding the page

```
pip install markdown-it-py mdit-py-plugins
python3 page/build.py <site-packages dir> decision.md page/reaction-playground.html page/shell.html
```

The first argument is the directory holding `markdown_it`. Serve `page/` over HTTP: the page fetches `trajectories.json`, so opening it as a file does not work.

To regenerate `trajectories.json`, first run `make_traj.py` on the XYZ files, then run `add_qm.py`. `add_qm.py` recomputes bond orders and charges with tblite.

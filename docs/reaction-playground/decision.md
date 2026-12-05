# Reaction Playground for Chirally: can we watch reactions happen in real time?

*Decision document, version 2, 27 Nov 2026. It draws on two kinds of evidence. The research agents ran **side experiments**. Three **dedicated benchmarks** (xtb, mlip, browser) ran afterwards under controlled conditions. Where both measured the same thing under the same conditions, the dedicated benchmark wins; where conditions differ, both are shown. "**Measured**" means the number came from those runs. "**Estimate**" means reasoning, not measurement. "**From memory**" marks literature values not re-checked in this evidence.*

*All measurements ran on a shared 4-vCPU Intel Xeon cloud container (AVX-512, no GPU). Section 6 translates them to your M4 MacBook and i5-1240P. Those translations stay estimates until `chirally_sim_bench.py` has run on both machines (box in section 6.0). Safari and Firefox were never measured for any engine.*

---

## Decision (recommended default)

> - **Build first:**
>   1. Fix the UFF pair-list bug as its own small PR.
>   2. Write the TypeScript simulation core (integrator, launcher, restraints, bond perception) behind an `Engine` interface, with a **RemoteEngine** first.
> - **Engine:** a small Python service on `tblite.interface`. It runs GFN2-xTB with wavefunction reuse, one electronic temperature per trajectory, ALPB implicit water and explicit spin.
> - **Where it runs:** first on the **M4 MacBook at localhost**, which is the fastest machine you own and needs no network. Then the same service runs on the **i5** for always-on and shared use.
> - **Browser engine (occjs or axtb compiled to WASM):** later (Phase 6), and only if you need offline use or users without a server.
> - **Why:**
>   - All 58 dedicated chemistry trajectories ran on tblite.
>   - tblite has the electronic-temperature control, spin and implicit water that half the presets need. occjs lacks these or they are unconfirmed.
>   - No browser engine has run in Safari.
>   - The M4 is estimated at roughly 1.5–2.5x the i5 per session with the stock wheels.
> - **What would flip it:**
>   - If other people must use the Playground without a server, or you need it offline, move the browser engine up and pick occjs or axtb-WASM from Safari tests.
>   - If the hosted page cannot reach a localhost engine (a Phase 0 test), the Mac engine becomes a development tool, and the i5 becomes your daily engine sooner.
> - **Always labelled:** engine, medium, electronic temperature and bias. GFN2-xTB is qualitative. Barrier numbers appear only after refinement with a better method.

## Open questions (each answer changes a concrete choice)

| Question | What it changes |
|---|---|
| MacBook **Air or Pro**, and which **macOS version**? (`sysctl hw.model`, `sw_vers`) | Air: fine for one session, but it throttles under long multi-session load. The tblite wheel needs macOS 15+. WebGPU in Safari needs a recent macOS (section 6.3) |
| Is the i5 **the Proxmox host**? Bare metal, LXC or VM? | Deployment layout (6.4) and CPU-type settings |
| **LAN-only or public**? Will **anyone besides you** use it? | Security work (6.7). With other users and no server for them, the browser engine moves up |
| Do you need it **offline** (the Mac away from home)? | The Mac-local engine covers this; otherwise the browser engine moves up |
| **Commercial use**, or a strictly MIT bundle? | MACE-OFF is excluded even server-side if the use is commercial; LGPL compliance for shipped WASM (risk 19) |
| Which **reaction classes** matter most (ester hydrolysis, Michael additions, autoxidation, antioxidants, transesterification...)? | Presets and the validation set |
| **Full-time or part-time** development? | Calendar time (section 7) |

## What this can and cannot tell you about a formulation

**It can show you:**
- how molecules approach, which atoms meet, and whether your drawn arrows are geometrically sensible;
- mechanism *shapes* as GFN2-xTB sees them (concerted or stepwise, which bond forms first);
- qualitative solvent and charge effects (OH⁻ + CH₃Cl reacts in the gas phase and not in implicit water);
- spin selection (a radical adds to O₂ on the doublet surface, not the quartet).

**It cannot tell you:**
- rates, half-lives, shelf life, or which of two pathways wins in a real formulation;
- skin-sensitisation potency, safety or stability;
- antioxidant ranking (GFN2-xTB makes peroxyl H-abstraction barrierless; section 5.7);
- pH effects, concentrations, emulsions, or months-long behaviour.

**The main trap:** a reaction that happens here instantly may be slow, or absent, in reality (section 1).

---

## Terms used in this document

| Term | Meaning in plain words |
|---|---|
| **SCF / SCC** | The iterative loop a quantum method runs at every step to settle the electrons. If it "fails to converge", that step gives no usable forces. |
| **Electronic temperature (Tel, Fermi smearing)** | A numerical setting that spreads electrons over orbitals near the HOMO–LUMO gap so the SCF converges more easily. It is **not** the temperature of the molecules. "Temperature" alone always means atomic motion. |
| **ALPB / GBSA / CPCM** | Implicit water in xTB: water treated as a continuum, not as molecules. |
| **Wavefunction reuse (warm start)** | Starting each step's SCF from the previous step's converged electrons. Faster and more robust. |
| **Collision energy (COM)** | The relative kinetic energy of the two molecules in their centre-of-mass frame. All dedicated-benchmark energies use this frame. "Lab" energies are not converted. |
| **Impact parameter (b)** | How far off-centre a shot is: the miss distance between the two molecules' centres if they flew straight. 0 means head-on. |
| **Steered / restraint** | A spring pulling chosen atoms together. "k" is the spring stiffness in kcal/mol/Å². |
| **WBO** | Wiberg bond order, computed from the electrons (about 1 for a single bond, 2 for a double). Used to draw bonds live. |
| **Multiplicity / uhf** | Spin state: singlet, doublet, triplet, quartet. "uhf" is the number of unpaired electrons given to xTB. |
| **NVE / thermostat** | NVE: no heat bath, so total energy is conserved. A thermostat (Bussi, Langevin) adds or removes heat. |
| **Eyring equation / transmission coefficient** | The formula that turns a free-energy barrier into a rate. The transmission coefficient is the fraction of barrier crossings that do not recross; it is taken as 1 here. |
| **Ion–dipole complex / submerged barrier** | In the gas phase an ion first sticks to a neutral molecule in a well. A "submerged" barrier lies below the energy of the separated reactants. |
| **NEB / IDPP** | Methods that find the minimum-energy path between a known reactant and a known product, and that build a starting guess for that path. |
| **Metadynamics / AFIR / nanoreactor** | Ways to bias a simulation so rare reactions happen: adding energy where the system has been, pushing fragments together, or squeezing them in a heated sphere. |
| **XL-BOMD** | A dynamics scheme that propagates the electrons along with the atoms so each step needs fewer SCF iterations. |
| **Mediator surrogate** | SCINE's trick: a cheap stand-in surface drives the display at 60 Hz while the quantum method catches up. |
| **Kabsch alignment / xyz2mol** | Kabsch: best rotation to overlay two structures. xyz2mol: turns 3D coordinates (plus total charge) into a bond graph with formal charges. |
| **Verlet list and skin** | A neighbour list that includes pairs a little beyond the cutoff (the "skin") and is rebuilt only when atoms have moved far enough. |
| **GMTKN55 / WTMAD-2** | A large benchmark of chemical energies and its error score in kcal/mol (lower is better). |
| **MLIP / ONNX / onnxruntime-web** | Machine-learned interatomic potential. ONNX is a portable model format; onnxruntime-web runs it in a browser. |
| **WASM / WASI / pthreads** | WebAssembly runs compiled code in the browser. WASI is a system interface for it. A pthreads build uses several threads and needs shared memory. |
| **SharedArrayBuffer / COOP/COEP / crossOriginIsolated** | Shared memory between browser threads is available only on pages served with two security headers (COOP and COEP). `crossOriginIsolated` reports whether the page has them. |
| **WebSocket / RPC / msgpack** | A WebSocket is a two-way browser connection (`wss://` when encrypted). RPC: a request and its reply. msgpack: a compact binary message format. |
| **BLAS (reference, OpenBLAS, MKL)** | The linear-algebra library under tblite. "Reference" BLAS is unoptimised; OpenBLAS and MKL are fast. |
| **P-core / E-core** | Intel and Apple chips have fast performance cores and slower efficiency cores. |
| **LXC / cpuset / QoS** | LXC: a lightweight Linux container (Proxmox offers it). cpuset: the list of CPUs a process may use. QoS: macOS's priority class, which decides P-core or E-core. |
| **ZPE** | Zero-point vibrational energy. Experimental ΔH includes it; a raw computed ΔE does not. |
| **Units** | Energies in kcal/mol; forces in kcal/mol/Å; stiffness in kcal/mol/Å² (1 eV/Å² = 23.06 kcal/mol/Å²). |

---

## 1. Short answer

**Yes, it can be built, and versions of it already exist.**

The engine to use is **GFN2-xTB**, a semi-empirical tight-binding quantum method. It is far cheaper than the DFT that ORCA runs, and it needs no bond list, so bonds form and break wherever the electrons put them.

Existing tools:
- [neoden/chemsim](https://github.com/neoden/chemsim) already lets you push two molecules together in a browser and watch GFN2-xTB dynamics live.
- [InteraChem](https://www.osti.gov/pages/servlets/purl/1873512) and Narupa/[NanoVer](https://arxiv.org/abs/2606.30678) run live reactive dynamics on the desktop.
- [SCINE Heron](https://arxiv.org/abs/2406.09541) re-optimises the structure continuously while you pull atoms. That is interactive, but it is not collision dynamics.

**What a step costs (measured, 1 CPU thread, reference container):**

| Where | Engine | What was timed | 7 atoms | 16 atoms | ~32 atoms | ~59 atoms |
|---|---|---|---|---|---|---|
| Server (dedicated) | tblite, direct API, PyPI wheel (reference BLAS) | MD ms/step | 1.06 | 3.07 | 18.9 | 68.6 |
| Server (dedicated) | tblite with MKL | MD ms/step | 1.06 | 2.54 | 12.3 | 34.7 |
| Browser (side experiment, Node V8) | occjs WASM | ms per gradient, small random displacements, warm SCF (optimistic) | 5.5 (6 at.) | 13.0 | 37.1 (24 at.) | 87.8 (48 at.) |

**What "real time" honestly means.** Reactive dynamics needs a 0.5 fs time step, because hydrogens vibrate every ~11 fs. Simulated time per second of screen time = (1000 / ms per step) × 0.5 fs.

| Cost per step | Simulated time per second | Where measured |
|---|---|---|
| 1.06 ms | 473 fs | server, 7 atoms |
| 2.5–3.1 ms | 160–200 fs | server, 16 atoms |
| 13 ms | 38 fs | browser, 16 atoms |
| 35 ms | 14 fs | server with MKL, 59 atoms; browser, 24 atoms |
| 88 ms | 5.7 fs | browser, 48 atoms |

So you see about **6–40 fs of chemistry per second in the browser** and **up to ~500 fs/s on a server** for small systems. That is enough to watch bonds vibrate, form and break. It is about a trillion times too slow to wait for an ordinary reaction.

### Two ways the simulation can mislead you

**1. False negatives: real reactions are rare events.** The Eyring equation gives the average wait at 298 K. It assumes the molecules are already in contact and a transmission coefficient of 1 ([Eyring](https://en.wikipedia.org/wiki/Eyring_equation); computed).

| Barrier ΔG‡ (kcal/mol) | Molecular wait | Screen wait, server (~150 fs/s, 13–16 atoms) | Screen wait, browser (13.5 fs/s, 24 atoms) |
|---|---|---|---|
| 2 | 4.7 ps | 31 s | 6 min |
| 5 | 0.74 ns | 1.4 hours | 15 hours |
| 10 | 3.4 µs | 266 days | 8 years |
| 15 | 16 ms | ~3,400 years | ~37,000 years |
| 20 | 74 s | ~16 million years | ~170 million years |

Most cosmetic chemistry in water sits at about 15–25 kcal/mol. Reference values from bimolecular rate constants (1 M standard state):
- ester hydrolysis by OH⁻: ΔG‡ ≈ 18.8 (k_OH of methyl acetate);
- linoleate peroxyl H-abstraction: ≈ 15.6 (k_p = 62 M⁻¹s⁻¹ measured at 37 °C);
- glutathione + acrylamides: ≈ 19–22, including thiol ionisation. Acrylates react faster, so this is an upper bound for them.

**None of these happens by chance in the few picoseconds a playground can show.** The clean barrier-limited example measured: Diels–Alder at 300 K did not react (0/3 dedicated runs; never in the research heating runs).

Some "no reaction" results have other causes. These are not barrier-limited:
- **Cl⁻ + CH₃Br, 0/16 head-on shots.** Its gas-phase barrier is near or below the reactants. The failures reflect trapping and poor energy transfer: few shots, perfectly collinear, a vibrationally cold CH₃Br, lab-frame energies.
- **OH⁻ + methyl acetate, 0/8 tetrahedral intermediate.** That intermediate is a GFN2 minimum, but a competing channel (α-deprotonation) won in 6/8 gas-phase runs.
- **Thiolate + acrylate from 6 Å at 3 kcal/mol, 0/4.** The cause is not established (section 2c).

**2. False positives: GFN2-xTB makes some reactions happen instantly that are slow or absent in reality.** Its barriers are often too low. Causes include delocalisation error ([review](https://wires.onlinelibrary.wiley.com/doi/full/10.1002/wcms.1636)) and missing desolvation in implicit water. This is the canonical list; later sections refer back to it.

| Case | What GFN2-xTB did | Reality |
|---|---|---|
| **Thiolate + methyl acrylate, placed in contact** (S 3.5–4 Å over Cβ) | 7/7 research runs formed S–Cβ within 0.2 ps, including in ALPB water. Scan: 1.5 kcal/mol bump in gas, 0.1 in ALPB | GSH + acrylamides ≈ 19–22, including ionisation. The intrinsic barrier for a ready-made thiolate + acrylate is probably lower, perhaps ~14–17 (estimate; replace with an acrylate-specific value). The gap is smaller than 19–22 suggests, but still large |
| **HOO• + 1,4-pentadiene** (bis-allylic H) | 1/3 dedicated runs abstracted on their own; the scan has no barrier | Linoleate peroxyl: ≈ 15.6 at 37 °C (15.0 if the same k applied at 25 °C). HOO• itself is more reactive: k ≈ 1.2×10³ M⁻¹s⁻¹ with linoleic acid (Bielski; from memory), ≈ 13.3 |
| **Bare OH⁻ + methyl acetate in ALPB** | Added to the carbonyl in 2/3 research runs (not re-tested by the dedicated benchmark) | ≈ 18.8 |
| **Diels–Alder barrier** | 5.2–6.5 kcal/mol | ΔH‡ ≈ 25.8 |

**For a formulator this is the bigger risk:** *a reaction that happens here instantly may be slow, or absent, in a real formulation.*

**What reacts on its own and is also fast in reality** (barrierless or nearly so), with conditions:
- **Radical–radical recombination on the singlet surface.** Dedicated runs: CH₃• + CH₃• from 6 Å, 4/4 by bond order with uhf = 0; the triplet gave 0/3 bonds. Only ~1/4 of real radical-pair encounters are singlet (spin statistics; estimate).
- **Radical + O₂ on the doublet surface.** Research runs: C–O formed within 0.6 ps (n = 1 per setting; the spin-polarised doublet ended ambiguous); the quartet separated. Only ~1/3 of real encounters are on the doublet surface (estimate).
- **Gas-phase proton transfer to a strong base.** OH⁻ took a proton from methyl acetate's acetyl CH₃ in 6/8 dedicated runs. **Gas phase only**: in water, hydroxide does not deprotonate an ester α-CH (pKa ~25; from memory). This is not saponification behaviour.
- **Lewis acid–base adducts such as BH₃ + NH₃** (chemsim's test suite, not our runs).

**How existing tools handle rare events.** They bias the simulation: a user-pulled spring, a heated shrinking sphere (the [ab initio nanoreactor](https://www.osti.gov/servlets/purl/1293892)), an artificial push between fragments ([AFIR](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/67240/Maeda_ChemRec_MS_6427.pdf)), metadynamics, or a computed path (NEB/IRC) played back.

Chirally has something none of them have: **an arrow-pushing engine that already knows which bonds should form and break.** Those arrows are the steering instructions a biased simulation needs. Every steered result must be labelled as steered (section 5.4).

---

## 2. What the measurements showed

**Test machine.** A shared 4-vCPU KVM Intel Xeon labelled "@ 2.10 GHz" (family 6 model 207, 260 MB L3, Emerald Rapids-class), AVX-512, no GPU. Its effective single-core clock measured 3.2–3.45 GHz, so it is faster per thread than the label suggests (section 6).

**Sources, in order of preference:**
1. The **dedicated benchmarks** (`rt-bench/xtb`, `rt-bench/mlip`, `rt-bench/browser`). Clean timings, with at most 0.09 cores of other load, and multi-seed collision tests. Wall times inside the reaction runs were taken with 4 concurrent processes, so those are not clean timings.
2. The **research side experiments**. These include a "clean" occjs-vs-tblite run (a verifier repeated it within ~20%) and a "contended" cross-engine run taken while another job held the CPU. Treat the contended numbers as upper bounds.

### 2a. Speed

**GFN2-xTB native (dedicated benchmark).** tblite 0.8.0 via `tblite.interface`, wavefunction reuse. MD is NVE at dt 0.5 fs, 1000 steps.

| System (atoms, charge) | Gradient ms, ref. BLAS 1 thr | ref. BLAS 4 thr | MKL 1 thr | MKL 4 thr | MD ms/step (fs/s), ref. BLAS 1 thr | MD, MKL 1 thr | MD, MKL 4 thr |
|---|---|---|---|---|---|---|---|
| methanol (6, 0) | 0.43 | 1.04 | 0.46 | 0.75 | – | – | – |
| [OH⁻···CH₃Cl] (7, −1) | 1.43 | 1.68 | 1.06 | 1.66 | 1.06 (473) | 1.06 (473) | 1.71 (292) |
| methyl acetate + OH⁻ (13, −1) | 2.55 | 2.50 | 2.47 | 2.41 | – | – | – |
| s-cis-butadiene + ethylene (16, 0) | 3.11 | 3.83 | 2.47 | 2.54 | 3.07 (163) | 2.54 (196) | 2.82 (177) |
| MeS⁻ + methyl acrylate + 5 H₂O (32, −1) | 26.1 | 24.0 | 17.3 | 11.5 | 18.9 (26) | 12.3 (41) | 10.7 (47) |
| same + 14 H₂O (59, −1) | 94.4 | 95.2 | 42.7 | 30.9 | 68.6 (7.3) | 34.7 (14.4) | 21.9 (22.8) |
| same + 28 H₂O (101, −1) | 260.4 | 232.1 | 104.3 | 58.4 | not run | not run | ~8.6 fs/s (extrapolated; estimate) |

What this table means:
- **The PyPI Linux wheel is slow at 30+ atoms.** It bundles unoptimised reference BLAS/LAPACK 3.8.0, and every native number in version 1 used it. With MKL preloaded (energies identical to 10⁻⁸ eV), 1-thread gradients are 1.5x faster at 32 atoms, 2.2x at 59 and 2.5x at 101. With MKL on 4 threads the gains are 2.3x, 3.1x and 4.5x. Below ~13 atoms MD gains nothing, though the 7-atom single gradient was 1.35x faster (1.43 → 1.06 ms).
  - **For a server**, use conda-forge tblite (OpenBLAS by default, MKL selectable), a source build, or preload MKL (`scripts/with_mkl.sh`).
  - **The Linux wheel needs the system `libgomp1`** on slim Docker images. Confirmed from the wheel: `_libtblite` needs `libgomp.so.1`, and `tblite.libs/` holds only BLAS, LAPACK, gfortran and quadmath.
  - **The macOS arm64 wheel differs**: it bundles optimised OpenBLAS (section 6).
- **Call tblite directly and reuse the wavefunction.** Passing the previous result as the next guess speeds single points by 1.03–1.97x and MD by 1.17–1.86x (reference BLAS). It also gave 0 SCC failures. Fresh guesses failed 1/35 times (GFN2, 32 atoms) and up to 11/35 (GFN1, 101 atoms).
  - The ASE calculator's overhead measured 0.04–0.54 ms per call at small sizes. At 32–101 atoms ASE was slightly *faster* than the direct call (21.8 vs 26.1, 93.1 vs 94.4, 251 vs 260 ms). Version 1's 2.4 ms "6-atom" figure is not comparable with the 1.06 ms here: it was a different system (Cl⁻ + CH₃Br in 600 K MD).
- **Threads depend on BLAS and size.**
  - Reference BLAS: 4 threads give at most 1.12x and are slower below ~16 atoms.
  - MKL: 1.4–1.8x per gradient at 32–101 atoms, slower at 7–16.
  - Four concurrent single-thread processes barely slowed each other (16-atom steps 3.04–3.62 ms vs 3.07 alone). The research's 100x slowdown came from oversubscription with default threads.
  - **Pin 1 thread per session below ~30 atoms.**
- **Cost differs between systems of similar size, for reasons not separated.** Under the same 4-process load: the 17-atom anion pair MeS⁻ + methyl acrylate took 6.3–9.0 ms/step; the 16-atom neutral Diels–Alder pair 3.0–3.6; the 16-atom radical pair HOO• + pentadiene 4.1–4.9. The anion pair also contains S (with d functions in GFN2), so charge, element and basis size are confounded. Set the atom cap from the in-app micro-benchmark (5.2), not from a charge rule.
- **Solvent cost depends on the system.**
  - Research, neutral water-grid systems: ALPB cost 1.6–1.8x at 15–30 atoms.
  - Dedicated benchmark, ionic systems: ALPB was *cheaper* than gas phase because the SCC converges faster (0.81x at 7 atoms, 0.69x at 59). GBSA costs the same.
  - ddX-CPCM costs 6–34x gas phase, so it is unusable live.
- **GFN1 has no advantage.** In MD it is 1.36–1.60x slower than GFN2 with reference BLAS and 1.23–1.65x with MKL (1 thread). Only at 7 atoms with MKL on 4 threads was GFN1 faster.
- **Energy drift is small when the SCC behaves.** Drift was ≤3.1 meV per 500 fs in clean MD, and ≤12.5 meV (0.29 kcal/mol) in 1–2 ps reactive runs without failures. The only large drifts (+0.11 to +0.66 eV) came from SCF fallbacks (2b).

**Cross-engine comparison (research side experiments, ms per energy+gradient, 1 thread).** Kept because the dedicated benchmark did not measure these engines.

| Engine | Run | 6 atoms | 16 atoms | 24 atoms | 48 atoms | 83–99 atoms |
|---|---|---|---|---|---|---|
| **GFN2-xTB, occjs WASM** (browser engine, timed in Node 22's V8) | clean | 5.5 | 13.0 | 37.1 | 87.8 | 490 (99) |
| GFN2-xTB, tblite via ASE, reference BLAS | clean | 2.4 | 4.2 | 10.2 | 28.0 | 164 (99) |
| GFN2-xTB, tblite via ASE, reference BLAS | contended | 2.0 | 3.7 | 12.2 | 67 | 145 (83) |
| GFN2-xTB, axtb native (Rust) | contended | 1.0 | 2.0 | 6.5 | 20.9 | 43.5 (83) |
| g-xTB 2.0.1, axtb native | contended | 2.3 | 6.2 | 22.0 | 56 | 130 (83) |
| PM6 / DFTB3, SCINE Sparrow ⚠ | contended | 3.9 / 0.7 | 2.8 / 1.6 | 13.8 / 9.0 | 90 / 71 | 168 / 163 (83) |
| OrbMol (OMol25-class ML) | contended | 57 | 117 | 247 | 491 | 985 (83) |

Notes:
- ⚠ Sparrow numbers conflict with a separate measurement (PM6 36 / DFTB3 29 ms at 49 atoms). Re-measure before using them to rule an option in or out.
- **axtb vs tblite.**
  - Within the contended run, axtb was 1.9–3.3x faster.
  - Against clean ASE tblite it was 2.1–2.4x faster at 6–16 atoms and 1.3–1.6x at 24–48. The 48-atom molecules differ between the two runs (16 waters vs 2 caffeines).
  - Against tblite with the direct API and MKL, the gap is unmeasured and probably smaller (estimate).
- **g-xTB costs 2.3–3.4x axtb-GFN2**, but about the same as tblite-GFN2 with the reference-BLAS wheel (0.8–1.8x, contended).
- **Browser vs server.**
  - occjs is 2.3–3.6x slower than clean ASE tblite in the original data, and 3.2–4.0x in the verifier's rerun.
  - At 16 atoms it is 4–5x slower than direct-API tblite (13.0 vs 2.5–3.1 ms).
  - The occjs loop used small random displacements with a warm SCF, which is optimistic for reactive steps.
- **Node vs browser.** The browser benchmark measured how Node timings carry over to headless Chromium 158.
  - Pure JS is identical.
  - onnxruntime-web WASM medians were 1.1–1.8x Node's, with more noise: ANI-1xnr 1.41/1.46, ANI-2x 1.40/1.44, AIMNet2 1.81/1.12, MACE-OFF23 1.12/0.95 at 16/101 atoms.
  - occjs in Chrome is probably 1.0–1.5x its Node figures (estimate).
  - **Safari and Firefox were never measured for any engine.**
- The ML timings in version 1 (ANI 18–32 ms, AIMNet2 17–47 ms) came from the contended run. ANI used torchani's default 8-network ensemble; the AIMNet2 ensemble size there is not established, and contention alone probably explains most of the gap. The clean numbers are in section 3.

### 2b. Robustness: the SCF is what breaks, and the fix matters

**SCC failure census, all 58 dedicated trajectories** (dt 0.5 fs, max 250 iterations; first-try failures per run):

| System, medium, electronic temperature | Runs | First-try failures | Notes |
|---|---|---|---|
| OH⁻ + CH₃Cl, gas, Tel 300 K setting | 4 | 58 / 214 / 1 / 47 (~2% of steps) | Each failure fell back to an EEQ guess, then Tel 1000 K, then 3000 K. Mean 15.1 ms/step (1.5–38.5); drift up to +0.66 eV (15 kcal/mol) |
| OH⁻ + methyl acetate, gas, Tel 300 K setting | 4 | 30 / 12 / 15 / 40 (~0.6%) | 4.8–9.0 ms/step |
| Same two systems, gas, Tel 1000 K | 8 | **0** | 1.4–2.8 ms/step; drift ≤ 8.7 meV |
| OH⁻ + CH₃Cl, ALPB, Tel 300 K | 4 | **0** | 1.18 ms/step MD (1.09 ms per gradient) |
| Thiolate (gas 3 and 15 kcal/mol, steered gas, steered ALPB), Tel 300 K | 13 | **0** | The research's 7 thiolate runs also had 0 |
| Diels–Alder / methyl radicals / HOO• doublet, Tel 300 K | 12 / 7 / 6 | **0** | |

**Lessons:**
- **SCF trouble is specific to small, hard gas-phase anions such as OH⁻, not to anions in general.** The thiolate preset needs no smearing. Research side experiments agree on a different system: ethyl acetate + OH⁻ failed 4–6/30 steps at Tel 300 K and 0/30 at 3000 K or in ALPB.
- **Do not switch electronic temperature step by step.** Version 1's ladder (300 → 1000 → 3000 K for a failing step, then back) is exactly what the benchmark ran. Each switch changes the potential-energy surface, so total energy was not conserved: up to 15 kcal/mol of heat was injected.
- **Electronic temperature may change the chemistry, but the evidence is thin.** Gas-phase OH⁻ + CH₃Cl, 6 Å backside, 3 kcal/mol:
  - Only one run stayed at 300 K throughout (1 failure, −15 meV drift), and it gave SN2. The other three "300 K" runs switched temperature on failure, so they are mixed-temperature runs; all four ended as CH₃OH + Cl⁻.
  - Four clean 1000 K runs gave 1 SN2 and 3 proton transfers (H₂O···CH₂Cl⁻).
  - So: 1 clean 300 K run (SN2) vs 4 clean 1000 K runs (1 SN2, 3 proton transfer). Never compare outcomes across electronic temperatures, and always show the value.
- **The 1000 K proton-transfer channel is probably wrong.** In the gas phase, moving a proton from CH₃Cl to OH⁻ should be endothermic (ΔH_acid of H₂O ≈ 390 vs CH₃Cl ≈ 396 kcal/mol; from memory, unverified). AIMNet2 wB97M-D3 took the same channel (2/4); AIMNet2-2025 gave SN2 in 4/4.
- **Gas-phase anions leak charge, and the leak does not fade with distance.**
  - At 6 Å, OH⁻ kept only −0.87 e next to CH₃Cl, and the thiolate −0.72 e next to the acrylate.
  - Separated thiolates still carried only −0.64 to −0.68 e at 12–23 Å (last frames of the 0/4 runs). The research measured ~0.25 e moved at 6–20 Å.
  - This is a self-interaction artefact. In ALPB the charge stays at −1.00.
  - (The −0.15 to −0.44 e on the oxygen fragment at the moment Cl⁻ leaves is product charge transfer after C–O formed, not leakage.)
- **Research side experiments:** smearing shifted the OH⁻ complex energy by 9.5 kcal/mol (caffeine only 0.04), and the steered Cl⁻ + CH₃Br SN2 completed only at Tel 3000 K.

**Rule adopted:**
- **One electronic temperature per trajectory**, kept and shown:
  - 300 K for neutral closed-shell molecules, explicit-spin radicals and anything in ALPB;
  - 1000 K for gas-phase hard anions, labelled because it may favour a different channel.
- If a run still fails, restart it at the higher value and log that in the bias label.
- **Prefer ALPB for any ion pair** (no charge leakage, 0 failures, same or lower cost).
- **Gas-phase anion runs carry a permanent "charge leaks between fragments" badge**, since the leak is always present.

### 2c. Collision tests: what reacted on its own and what needed help

Collision energies are COM relative energies unless marked "lab". For scale: the mean thermal relative energy at 298 K is ~0.9 kcal/mol, about 4% of collisions exceed 3 kcal/mol, and only ~8×10⁻⁷ exceed 10 (computed from (1+x)e⁻ˣ). Dedicated runs add Maxwell–Boltzmann 300 K internal motion and run NVE at dt 0.5 fs. "n" is the number of seeds, so these are illustrations, not statistics.

| Test (cosmetic relevance) | Source and setup | Result | Notes |
|---|---|---|---|
| **CH₃S⁻ + methyl acrylate** (thiol–acrylate sensitisation; cysteine-reactivity proxy as in [OECD TG 442C](https://www.oecd.org/en/publications/2023/07/test-no-442c-in-chemico-skin-sensitisation_g1g507cd.html)) | Research: S 4.0 Å over Cβ along the plane normal (90°), aimed through the centres, ~0.9 kcal/mol; gas (n=1), ALPB (n=3), ALPB + 3 H₂O (n=3) | **7/7** formed S–Cβ (WBO > 0.5) at 150–205 fs | GFN2 scan at Tel 1000 K, nearly barrierless once in contact. Gas: complex −16.1, 1.5 bump, adduct −30.8. ALPB: −2.0, 0.1 bump, adduct −19.7. **False positive** (section 1) |
| same | Dedicated: S 6.0 Å, 109° to the C=C, aimed atom-to-atom (COM b = 2.37 Å), 3 kcal/mol, gas, n=4 | **0/4**; closest S···Cβ 3.42–5.09 Å; all four ended separated (11.9–23.1 Å) | **Cause not established.** The rigid approach is repulsive (+4 kcal/mol from 6 to 3.2 Å), more than the shot energy. The setup differs from the 7/7 runs in four ways at once: start distance (outside vs inside the −16.1 well), angle, impact parameter and energy. Untested control: b = 0 at 3 kcal/mol from 6 Å. AIMNet2 also gave 0/4 |
| same | Dedicated: same geometry, 15 kcal/mol, n=3 | **3/3** formed S–Cβ at 195–235 fs, still hot and loose at 1 ps (S–C 2.0–2.2 Å) | A high-energy shot (~3×10⁻¹⁰ of thermal collisions exceed 15 kcal/mol) |
| same | Dedicated, steered (S···Cβ 3.5 → 1.85 Å over 500 fs, k = 161 kcal/mol/Å²) | **3/3** during the pull. After release: gas 1 retro-Michael, 2 loose; ALPB 2 proper enolates, 1 at 2.03 Å | The gas-phase adduct is marginal, so bond display will flicker in gas and hold in ALPB |
| **HOO• + 1,4-pentadiene** (lipid autoxidation propagation) | Dedicated: O 5.0 Å from the bis-allylic H, 3 kcal/mol, uhf=1, n=3; and steered | **1/3 spontaneous** (O–H WBO > 0.5 at 390 fs; HOOH and pentadienyl separate). Steered 3/3, kept | Scan has no barrier (−6.0 complex → −32.7). **False positive** (section 1) |
| **CH₃• + CH₃•** (radical termination) | Dedicated: 6.0 Å face to face, 1 kcal/mol, uhf=0 (n=4) vs uhf=2 (n=3) | Singlet **4/4** bonded by WBO (the hot bond oscillates 1.19–1.8 Å); triplet **0/3** | Correct for each spin state. Version 1's "bond in 20 fs" (research, from 4 Å) was a bond-order artefact: the restricted smeared singlet shows WBO 0.33 at 4.0 Å and 0.98 at 3.42 Å, before any bond exists |
| **CH₃• + O₂** (first step of autoxidation) | Research: C···O 3.5 Å, slow approach (0.005 Å/fs), 0.6 ps, n=1 per setting | Doublet: C–O formed (final 1.52 Å); spin-polarised doublet ambiguous (C–O 1.61 Å, O–O 1.20 Å). Quartet: separated | Version 1's "10–30 fs" was a bond-order threshold crossing, not a bond: the approach cannot close 2 Å that fast |
| **OH⁻ + methyl acetate** (saponification proxy) | Research: gas from 4 Å (n=1); ALPB bare OH⁻ (n=3); ALPB + 3 H₂O (n=3) | Gas: proton taken from acetyl CH₃ at 130 fs. ALPB bare: addition 2/3 (false positive). ALPB + 3 H₂O: 0/3 | Implicit water under-penalises hydroxide desolvation |
| same | Dedicated: gas, 6.0 Å at the Bürgi–Dunitz angle, 3 kcal/mol, Tel 300 and 1000 K, n=4+4 | **0/8** tetrahedral intermediate; **6/8** α-deprotonation (enolate + H₂O) at 210–374 fs | The tetrahedral intermediate is a GFN2 minimum but loses to deprotonation in the gas phase. Full saponification needs steering |
| **OH⁻ + CH₃Cl** SN2 (new) | Dedicated: O 6.0 Å backside, b = 0, 3 kcal/mol, n=4 per condition | Gas, Tel 300 K setting: 4/4 SN2, but only 1 run stayed at 300 K (2b). Gas, Tel 1000 K: 1/4 SN2, 3/4 proton transfer (probably the wrong channel). **ALPB: 0/4** | Relaxed scans at Tel 1000 K on discontinuous paths: gas, submerged barrier ~+1.4 above the −14.2 complex; ALPB ~+7.3 (approximate). No reaction in water on a ps timescale is expected, so the ALPB run is a good "solvent matters" preset |
| **Cl⁻ + CH₃Br**, head-on SN2 | Research: 0/12 shots at 5–50 kcal/mol (lab) and 0/4 at 0.5–30 (lab; COM ≈ 73%) | 0/16. Spring pull (69 kcal/mol/Å², Tel 3000 K): reacts in ~100–150 fs. Constant pull 11.5 kcal/mol/Å at 300 K: inversion at 366 fs | Not barrier-limited (section 1): few, perfectly collinear shots with a vibrationally cold CH₃Br; gas barrier near or below the reactants (not re-checked for this pair) |
| **Cl⁻ + CH₃Cl** | Research | Rattled at 3.1–5.3 Å for 1.5 ps; no substitution | Real overall barrier +2.7 to +3.1 above reactants ([W1/W2](https://arxiv.org/abs/physics/0011029)); GFN2 scan about +0.5 (too low) |
| **Butadiene + ethylene** (Diels–Alder) | Research: 3.7 Å start, no directed velocity, n=1 per condition: 300 K, heated, 800–1600 K in a 4 Å sphere | Never reacted | Thermal runs only |
| same | Dedicated: s-cis, face-on, planes 5.5 Å apart, b = 0, n=3 per energy | 1 kcal/mol: **0/3**. 30 kcal/mol: **1/3**; 2 bounced at C···C 2.27–2.43 Å, the transition-state region. 60 kcal/mol: **3/3**, concerted | Translational energy couples poorly into the two forming C–C bonds: even 6x GFN2's own +5.2 barrier mostly bounced. These are **high-energy shots, not spontaneous** reactions |
| same, steered | Research: k 30–100, cyclohexene at 0.66–1.19 ps. Dedicated: both bonds 3.60 → 1.55 Å over 500 fs, k = 161 | 3/3 at 412–436 fs (distance criterion), stable after release | Peak potential along the pull +11–18 kcal/mol, and 10–24 on re-runs: **a pulled-MD peak is not a barrier** |

**What the two thiolate results mean.** GFN2 adds near-barrierlessly once S sits over Cβ at 3.5–4 Å. From 6 Å, a 3 kcal/mol shot with an off-centre atom-to-atom aim missed 4/4, and a 15 kcal/mol shot connected 3/3. Whether aim, start distance or energy caused the misses is a **hypothesis to test** (Phase 0: b = 0, 3 kcal/mol, 6 Å, 4 seeds; about a minute on the Mac, estimate). The launcher design in 5.4 does not depend on the answer, but its default does.

**Time to the first bond event** (simulated time, WBO > 0.5 held 25 fs unless marked):
- methyl radicals from 6 Å: 230–255 fs;
- thiolate from 4 Å: 150–205 fs; from 6 Å at 15 kcal/mol: 195–235 fs;
- Diels–Alder at 60 kcal/mol: 75–85 fs by WBO, 115–130 fs by distance (both C–C < 1.65 Å); at 30 kcal/mol: 105 fs by WBO, 143–153 fs by distance;
- HOO• abstraction: 390 fs (1/3);
- gas-phase OH⁻ + CH₃Cl SN2: 235–1365 fs;
- 500 fs steered pulls: 340–395 fs by WBO (400–483 fs by distance).

In the browser at 16 atoms (~38 fs/s) most of these take **2–13 s of screen time**, and the slow SN2 up to ~36 s (estimate).

**Conclusion: a playground needs steering and a well-designed launcher as core features, not add-ons.**

### 2d. Accuracy: GFN2-xTB energies are qualitative; some ML potentials do better on one test

**GFN2-xTB vs reference:**

| Quantity | GFN2-xTB | Reference | Comparison |
|---|---|---|---|
| Diels–Alder barrier (relaxed synchronous scan, electronic ΔE‡) | Dedicated: +5.2 vs separated reactants (+6.7 vs the −1.5 complex). Research: 6.5 | ΔH‡ ≈ 25.8 (Arrhenius Ea 27.5; [source](https://www2.chem.wisc.edu/~nbo7/DIELS.HTM)) | ~19–21 kcal/mol too low. A synchronous scan is an upper bound on GFN2's own barrier |
| Diels–Alder reaction energy | Dedicated: −65.5. Research: −67.4 | Textbook ΔH ≈ −39.5 to −40 (not ZPE-corrected; electronic ≈ −42 to −45, estimate) | ~20–25 too exothermic |
| Ethylene + H₂ | −51.7 | ΔH −32.6; with ΔZPE ≈ +9 (estimate), electronic ≈ −41 to −42 | ~10 too exothermic (estimate) |
| Cyclohexene + H₂ | −45.6 | ΔH −28.3, similar ZPE correction | ~8–9 too exothermic (estimate) |
| Ethane C–C bond energy (electronic Dₑ) | 132.0 restricted; 114 spin-polarised | D₂₉₈ 90.1 (Blanksby & Ellison; from memory); electronic Dₑ ≈ 96–98 (estimate) | overbound by ~35 (restricted) / ~17 (spin-polarised) |

Published GFN2 barrier errors: GMTKN55 barrier WTMAD-2 13.9 ([Rowan](https://benchmarks.rowansci.com/methods/gfn2-xtb)); mGSM barrier MAD 8.2 kcal/mol ([review](https://wires.onlinelibrary.wiley.com/doi/full/10.1002/wcms.1493)).

**Diels–Alder across engines (dedicated mlip benchmark, identical scan protocol and seeds; kcal/mol):**

| Method | Barrier vs separated | Reaction energy | Head-on shot 30 / 60 kcal/mol | Steered pull: peak / final vs start |
|---|---|---|---|---|
| GFN2-xTB | 5.2 | −65.5 | 1/3 / 3/3 | 11–18 / −37 to −47 |
| **Egret-1t** | **24.4** | −42.7 | not run / 1/2 + 1 blow-up | 35–42 / −1 to −20 |
| AIMNet2-NSE | 20.6 | −41.7 | not run | not run |
| AIMNet2-rxn | 18.2 | −42.0 | 0/3 / 2/3 | 22–32 / −14 to −23 |
| AIMNet2 wB97M-D3 | 15.6 | −44.9 | 0/3 / 2/3 | 24–36 / −12 to −18 |
| AIMNet2-2025 | 11.8 | −41.2 | not run | not run |
| ANI-1xnr | 32.2 | −16.2 | 0/3 / 0/3 | 36–42 / −3 to −5 |
| MACE-OFF23-small | 34.5 | −42.3 | 0/3 / 1/3 | 40–49 / −7 to +13 |
| ANI-2x | 43.9 | −52.6 | 0/3 / 0/3 | 46–55 / −5 to +13 |
| MACE-OFF24-medium | 53.6 | −42.5 | 0/3 / 0/3 | 54–60 / +12 to +27 |

Reading:
- **Reaction energy.** Every ML potential except ANI-1xnr (−16.2, far too weak) and ANI-2x (−52.6, 8–13 too exothermic) lands within a few kcal/mol of experiment. GFN2 is ~20–25 too exothermic. The references are enthalpies, so these comparisons are approximate.
- **Barrier.** Egret-1t comes closest. The AIMNet2 family is 5–14 too low; ANI and MACE are 6–28 too high.
- **Scope.** One reaction on one synchronous path: an illustration, not a benchmark.
- **Steering readout.** The "work done" shown for the same drawn arrows will differ 2–5x between engines.

**Other ionic tests with ML potentials (dedicated, gas phase):**
- **OH⁻ + CH₃Cl.** AIMNet2 wB97M-D3: 0/4 SN2, 2/4 proton transfer. AIMNet2-2025: 4/4 SN2 (C–O at 1071–1738 fs, very hot product).
- **Thiolate + acrylate.**
  - AIMNet2 wB97M-D3: 0/4 at 3 kcal/mol; 1/3 at 15 kcal/mol, not kept; steered 3/3 and stable.
  - AIMNet2-2025: 1/4 transient; 2/3 at 15, not kept; steered 3/3, not kept.

**GFN2-xTB numbers are qualitatively useful, not reliable enough to show as fact.**

### 2e. Bonds breaking and radicals need explicit spin

- **Ethane stretched to 6 Å (research, rigid-fragment scan).**
  - Closed-shell GFN2 reached 145 vs its own radical limit of 132.5. The 12.5 gap is about the size of two CH₃ relaxations, which a rigid scan omits. At Tel 3000 K, GFN2 gives 130.1, below the limit.
  - g-xTB overshot clearly: 180 vs 97.6.
  - AIMNet2 variants reached 212–215. Only AIMNet2-NSE has a computed own limit (98.5).
  - ANI-1xnr plateaued at 105.6. ANI-2x rose to 174 by 2.3 Å and reached 283 at 6 Å, with a non-monotonic curve.
  - Spin-polarised GFN2 brings its limit to 114.8.
- **CH₃• + CH₃• with ML potentials** (dedicated, 6 Å, 2 ps, n=4):
  - ANI-1xnr bonded 2/4, with no spin input.
  - AIMNet2-NSE: singlet 2/4, triplet 0/4. But its singlet pair sits a spurious +90 kcal/mol above two doublets at 10 Å, so it bonds for the wrong reason.
  - AIMNet2 and AIMNet2-rxn overbind by ~2x.
  - ANI-2x and MACE: 0/4. Egret-1t blew up 2/2.
  - **No tested ML potential replaces spin-polarised GFN2 for radical presets.**

### 2f. Chirally's own UFF in the browser (dedicated browser benchmark)

- **Speed.** 0.36 / 2.97 / 8.1 / 25 / 61 µs per energy+gradient at 7 / 16 / 32 / 59 / 101 atoms in Node, and the same in headless Chromium. That leaves room for hundreds to thousands of MD steps per frame.
- **The L-BFGS "play button".** It converged at 7 and 16 atoms (9 ms and 54 ms). It hit its 2000-iteration cap without converging on the packed 32–101-atom solvated clusters.
- **UFF cannot react.** Bonds are fixed and harmonic: stretching ethane's C–C to 3 Å costs +772 kcal/mol, and the bond never dissociates.
- **Confirmed bug: the non-bonded pair list is frozen at construction.**
  - Where: `src/chem/3d/uff.ts` lines 242–272 keep only pairs within the 12 Å cutoff (line 243) at the starting coordinates. `energy()` (lines 411–433) never revisits that list. There is also no force cap (line 416).
  - Effect: butadiene + ethylene started 14 Å apart at 30 kcal/mol had 6 intermolecular pairs, and the carbons **passed through each other** (closest C–C 1.48 Å). Started 6 Å apart (60 pairs), they bounced.
  - Related: `embed.ts` line 64 lays separate molecules in a row 3.5 Å apart, so most intermolecular pairs fall outside the cutoff (608 instead of ~4,900 for the 101-atom cluster).
  - Today's minimisation-only use mostly hides this, but any UFF dynamics (spectators, IM-UFF sketch, fallback collide) would show it.

---

## 3. Options compared

ML speeds below are clean dedicated-benchmark numbers: one ensemble member, 1 thread, ms per energy+forces. ONNX timings exclude building the neighbour list. "wasm" timings are onnxruntime-web under Node unless marked Chromium.

| Method | Reactive? | Speed (measured, 1 thread) | Runs in browser? | Licence | Accuracy for barriers |
|---|---|---|---|---|---|
| **GFN2-xTB** (tblite, axtb; occjs in browser) | **Yes.** Charge, unpaired electrons, optional spin polarisation, ALPB/GBSA (native, axtb), H–Rn | 16 atoms: tblite MD 2.5–3.1 ms; occjs 13 ms. 59 atoms: tblite MD 35–69 ms | **Yes, two routes.** occjs: gas phase only; no documented smearing; open-shell "out of scope for v1" per OCC's README despite a `numUnpairedElectrons` setter. axtb compiled to WASM, as in chemsim: single-threaded; electronic temperature, retry ladder, ALPB | tblite/axtb LGPL-3.0+. occjs GPL-3.0+ **or** LGPL-3.0+ (choose LGPL). xtb-wasm GPL (avoid) | Qualitative. Barrier WTMAD-2 13.9; Diels–Alder 5.2–6.5 vs ΔH‡ ≈ 25.8 |
| GFN1-xTB | Yes | 1.23–1.65x GFN2 in MD | No | LGPL | No advantage |
| **g-xTB 2.0.1** (axtb) | Yes; charge, spin, Z = 1–103 | 16 atoms 6.2 ms (contended): 2.3–3.4x axtb-GFN2, about tblite-GFN2 with the reference-BLAS wheel | Not yet (possible via axtb 0.2.x WASM; unproven) | LGPL-3.0+ with the g-xTB authors' permission (verify NOTICE) | Better in general (GMTKN55 WTMAD-2 9.3 vs 25.0 in the [preprint](https://chemrxiv.org/doi/10.26434/chemrxiv-2025-bjxvt)). **Several SCF solutions at stretched bonds**: jumps up to 0.30 Eh (~190 kcal/mol). Homolysis overshoot worse than GFN2 |
| DFTB3 / PM6 (Sparrow, MOPAC) | Yes | 16 atoms 1.6 / 2.8 ms (noisy) | Only mopac7-wasm (no gradients, so not for MD) | Sparrow BSD-3; MOPAC Apache-2.0; 3ob parameters reportedly CC BY-SA (unverified) | DFTB3 6 kcal/mol MAE on enzyme models; PM6 barrier MAE ~11–12 |
| ReaxFF | Only within its fitted chemistry | No real ReaxFF run. A TS cost proxy suggests ~0.2–0.4 ms at 16 atoms and 3–8 ms at 101 (estimate) | lammps.js (not executed) | LAMMPS GPL-2.0 | Poor transfer; unreliable for ionic or solution organic chemistry |
| **ANI-1xnr** (ML) | Neutral C/H/N/O only; no charge or spin; 5.2 Å cutoff | PyTorch 2.9 (16) / 4.5 (59). ONNX native 1.6 / 5.2 | **Yes, measured**: wasm 3.6 / 11.5 / 20.4 ms at 16 / 59 / 101 atoms (Chromium 5.1 / – / 29.8) | Code MIT (torchani 2.15.1); **weights: check the model card** (Hugging Face roitberg-group). Our ONNX graph is a re-implementation: keep the MIT notices | Diels–Alder barrier 32.2, ΔE −16.2 (badly wrong); 0/3 collisions even at 60 kcal/mol. Fastest, but chemically weak |
| ANI-2x (ML) | Neutral H/C/N/O/F/S/Cl | PyTorch 3.5 / 5.0. ONNX 2.0 / 8.0 | **Yes**: wasm 7.7 / 22.2 / 40.0 (Chromium 10.7 / – / 57.7) | MIT (same notes as ANI-1xnr) | Diels–Alder 43.9, ΔE −52.6; homolysis curve unusable |
| **AIMNet2 wB97M-D3** (ML) | Closed-shell with total charge; long-range Coulomb + D3; 14 elements, no Na/K; no solvent | PyTorch 16.0 / 32.3. ONNX 10.9 / 34–43 | **Yes, measured**: wasm 18.7 / 54.4 / 137.7; Chromium 33.9 at 16 and 154.6 at 101. **Must run on 1 thread**: forces vary between runs with more threads | MIT | Diels–Alder 15.6, ΔE −44.9. Ionic gas-phase runs unreliable: OH⁻ + CH₃Cl took the probably-wrong proton-transfer channel (0/4 SN2); thiolate collisions 0/4 and 1/3 (not kept). Radicals overbound |
| AIMNet2-rxn / -NSE / -2025 | rxn: neutral H/C/N/O. NSE: charge and spin, no Na/K. 2025: charge, B97-3c level | PyTorch 14.2 / 40.6 (rxn), 15.6 / 34.6 (NSE) | Not exported (probably exportable; estimate) | MIT (AIMNet2-2025 weights licence not checked) | DA 18.2 / 20.6 / 11.8. 2025: gas SN2 4/4. **NSE broad barrier WTMAD-2 16.58, worse than GFN2's 13.92**; one good reaction does not overturn that |
| **Egret-1t** (ML) | Neutral closed-shell; no charge input | 422 ms at 16 atoms (129 ms on 4 threads); 1.95 s at 59 | No. Egret-1S exports to ONNX only for exactly 16 atoms and 206 edges, and its chemistry was never tested: not usable | MIT per Rowan's listing (check the egret-public LICENSE); not on PyPI | **Best Diels–Alder barrier tested (24.4)**. **Unsafe in MD**: blew up in 3/4 high-energy runs |
| OrbMol / UMA (OMol25) | Partly; charge and spin | OrbMol 117 ms at 16 atoms (contended). UMA untested (gated) | No | OrbMol Apache-2.0; UMA gated | Barrier WTMAD-2 UMA-S 2.77, OrbMol 3.16; errors grow away from the path |
| MACE-OFF23/24 | No: neutral, near equilibrium | 23-small 49 / 138; 24-medium 133 / 486 | 23-small via ONNX: wasm 97 / 340 / 728 | **ASL, non-commercial**: cannot ship in an MIT bundle, and **if your formulation work is commercial, even self-hosted server use is excluded** | DA 34.5 / 53.6. Not a reaction engine (confirmed) |
| mlip.js + uPET | Not validated; no charge or spin | Not run (blocked) | Documentation says yes | BSD-3 | Unknown |
| sci-form-wasm 2.2.0 (new) | Docs claim GFN0/1/2-xTB, PM3, ANI-2x, ReaxFF and MD; type definitions take no charge or spin | Not run | Claimed | MIT, single author, published 26 Nov 2026 | Unvalidated; check against tblite before any use |
| DPA4_rxn26 | Unimolecular neutral singlet H/C/N/O | – | No | Unknown | Out of scope for collisions |
| **UFF** (Chirally today) | **No**: fixed bonds. Pair-list bug (2f) | 3 µs (16 atoms), 61 µs (101) | Yes (shipped) | Yours | None |
| IM-UFF ([Jaillet 2017](https://team.inria.fr/nano-d/files/2015/04/jaillet2017im-uff.pdf)) / GFN-FF | IM-UFF looks reactive but has no real barriers; GFN-FF has fixed topology | UFF-like | Portable into your TS UFF | Method from a paper | A "valence sketch" only |

**Browser ML caveats:**
- All five exported models (ANI-1xnr, ANI-2x, AIMNet2, MACE-OFF23-small, Egret-1S) ran in onnxruntime-web under Node.
- Headless Chromium timed only ANI-1xnr, ANI-2x, AIMNet2 and MACE-OFF23, nearly all on cross-origin-isolated pages. One non-isolated run (ANI-2x, 101 atoms) worked at 44.5 ms median.

**Bottom line.**
- **GFN2-xTB stays the default live engine.** It is the only engine tested that is reactive with no setup, handles radicals with explicit spin, has implicit water, covers formulation elements (Na, K, Si, S, Cl...) and is cheap enough for live use.
- **AIMNet2 (ONNX) also runs in a browser today.**
  - Cost in Chromium: 1.7–2.6x occjs's estimated Chrome cost at 16 atoms, similar at ~50–60 atoms, and faster at ~100.
  - It has much better Diels–Alder energetics.
  - It lacks radicals, Na/K and solvent, must run on 1 thread, and was unreliable in gas-phase ionic collisions.
  - It is a credible **opt-in "ML, neutral closed-shell" engine**, not a replacement.
- **Do not ship ANI-1xnr as a reaction engine.** It is fast but chemically weak.
- **Refinement engines (server):**
  - **g-xTB** for NEB;
  - **Egret-1t** for neutral closed-shell scans and NEB, never MD;
  - **OrbMol** as a higher-level check;
  - **AIMNet2-NSE** as a cheap first pass, labelled unvalidated.

---

## 4. Prior art worth borrowing from

| Project | What it is | What to borrow | Licence |
|---|---|---|---|
| **[neoden/chemsim](https://github.com/neoden/chemsim)** | Browser app running GFN2-xTB (axtb compiled to wasm32-wasip1) in one Web Worker; no COOP/COEP; ~50 tested pairs; editor up to 100 atoms | The architecture: a worker that drops stale requests, DOM-free `md.js`, a curated experiments list, its **LGPL compliance checklist**, six WASI shims. **Try it before building anything.** Its `md-check.html` (steps per second) and `large-check.html` (per-step cost near 100 atoms) test pages measure axtb-WASM on your machines; `speed-check.html` measures rendering, not the engine | App MIT; axtb LGPL (pinned 0.1.2) |
| **[axtb](https://pypi.org/pypi/axtb/json)** | Rust GFN2-xTB / g-xTB / GFN-FF; no Fortran or BLAS | SCF restart and retry ladder, Wiberg bond orders, ALPB/GBSA. First release 0.1.0 on 7 Nov 2026. Wheels: manylinux x86-64 needing x86-64-v3 (AVX2). No macOS wheel; an sdist exists, so a macOS source build (Rust/maturin) is possible but untested | LGPL-3.0+ |
| **[SCINE Heron + Sparrow](https://arxiv.org/abs/2406.09541)** | Desktop real-time QM with pulling; continuous optimisation, not collision dynamics | **Mediator/surrogate loop** ([Vaucher et al.](https://arxiv.org/abs/1510.06384)), live energy graph, force arrows, hand-off to a TS search | BSD-3 |
| **[SCINE teaching demos](https://arxiv.org/abs/2011.03256)** | SN2 works at charge −1 and is "almost impossible" set neutral | **Charge settings dominate outcomes**: put charge on the toolbar | BSD-3 |
| **[InteraChem](https://www.osti.gov/pages/servlets/purl/1873512)** | VR/desktop reactive MD with GFN2-xTB | Strong Bussi thermostat, reflecting wall, spring pull, bonds from Mayer orders, "atom happiness" cue | Licence not stated (ideas only) |
| **Narupa iMD-VR** ([1](https://arxiv.org/abs/1902.01827), [2](https://doi.org/10.1126/sciadv.aat2731)) | Students found OH + propyne channels with PM6 | Spring pull with a **hard force cap**; whole-molecule throw; **velocity reset on release** (Maxwell–Boltzmann at 0.5×T) | GPL (ideas only) |
| **[NanoVer](https://irl2.github.io/nanover-docs/index.html)** | Python iMD server; any ASE calculator | Message shapes. A verifier found MessagePack over WebSocket in the docs and the wheel source; one docs read said gRPC. Confirm before writing a client | MIT |
| **[Nanoreactor](https://www.osti.gov/servlets/purl/1293892)** / [AFIR](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/67240/Maeda_ChemRec_MS_6427.pdf) | Batch reaction discovery with pistons and pushing forces | "Squeeze" and "push A into B" buttons. Not real-time | Methods |
| **[SAMSON IM-UFF](https://documentation.samson-connect.net/tutorials/uff/im-uff/)** / **[Avogadro AutoOpt](https://avogadro.cc/docs/tools/autoopt-tool.html)** | Smooth valence building / continuous minimisation while dragging (the feature you referenced) | A "Relax" mode with the same feel; an optional labelled sketch mode | SAMSON non-commercial (port the method only); Avogadro BSD-3 reported (not re-verified) |
| **[ChemTube3D](https://www.chemtube3d.com/guides/ChemTube3DGuide.pdf)** / **[webORA](https://webora.chem.byu.edu/)** / **[PhET](https://phet.colorado.edu/en/simulations/reactions-and-rates)** | Precomputed mechanism animations with 3D arrows; rule-based teaching sims | Arrows synchronised to bond changes; an energy diagram synchronised with particles | Content terms not checked (UI ideas only) |
| **[FlowER](https://arxiv.org/abs/2502.12979)** / **[React-OT](https://arxiv.org/abs/2404.13430)** | ML arrow-pushing / ML transition states (≤7 heavy C/N/O atoms, needs the product) | Possible cross-check for your arrow engine; React-OT **cannot predict collisions** | Code licences not checked |
| **Tako / Atomli** | Browser g-xTB/GFN2/MLIP workspace | Reference only | PolyForm Strict (no reuse) |

Recurring lessons:
- Real-time reactive tools run semi-empirical QM, never DFT, on a CPU.
- Bonds are re-perceived every frame.
- Charge and solvent dominate outcomes.
- MD modes need damping, force caps, walls and velocity resets.

---

## 5. Recommended design: the "Reaction Playground"

### 5.1 Engines

| Role | Engine | Why |
|---|---|---|
| Live dynamics (default) | **GFN2-xTB via a Python `tblite.interface` service**: on the Mac at localhost first, then on the i5 with conda-forge optimised BLAS | Reactive with no setup; all relevant elements; spin; ALPB; every measured chemistry result came from it |
| Live dynamics, browser (Phase 6) | occjs or axtb-WASM, chosen then from Safari/Chrome tests | Offline use and users without a server |
| Live dynamics, opt-in, server | **g-xTB** via axtb | Lower general error. Costs 2.3–3.4x axtb-GFN2 (about tblite-GFN2 with the reference-BLAS wheel), has SCF-solution jumps and worse homolysis. Off by default, with a warning |
| Live dynamics, opt-in, browser or server (Phase 6) | **AIMNet2 wB97M-D3 ONNX**, 1 thread, behind the same Engine interface | **Neutral closed-shell** steered presets (e.g. Diels–Alder), where its energetics are more honest. Ionic use only with the label "gas phase, unvalidated". Label "ML, closed-shell, no solvent" |
| Refine a path (on demand, server) | **g-xTB NEB** first. **Egret-1t** for neutral closed-shell paths: ~7–21 min on 1 thread or 2–6.5 min on 4 at 16 atoms for a 10-image NEB of 100–300 iterations (estimate). **OrbMol** check: ~4–12 min at 24 atoms (estimate). **AIMNet2-NSE**: NEB in under a minute (estimate), a first pass only | Better barriers than GFN2. Never run Egret in MD |
| Spectators, sketch fallback | Your **TS UFF + L-BFGS**, **after fixing the frozen pair list** | Already built and fast |
| Pre-relax before a run | UFF embed, then a short **xTB relaxation of each fragment** | Leftover UFF strain otherwise heats the system at t = 0 |

**Not for the reactive path:**
- ANI-1xnr and ANI-2x (wrong energetics);
- MACE-OFF (non-commercial, not reactive);
- Egret-1 without the "t" (steered product +5.8 kcal/mol above reactants) and Egret-1S (fixed shape, untested);
- GFN-FF, ReaxFF, DPA4_rxn26;
- mlip.js and sci-form-wasm until validated.

### 5.2 Architecture

```
Chirally (browser)
 ├─ 2D editor ── arrow-pushing engine ── 3D embed (UFF/L-BFGS in chem3d.worker.ts)
 ├─ Playground UI (main thread, requestAnimationFrame): interpolated frames, drag/launch, energy plot
 ├─ Simulation core (TypeScript, written once): integrator, thermostat, wall, restraints,
 │    user forces, bond perception, product detection
 └─ Engine interface: energyAndGradient(positions) -> {E, gradient, bond orders, charges, SCF info}
        ├── RemoteEngine (first): wss://<same origin>/engine  (energy+gradient request/reply;
        │      optional "run K steps" batch)
        │      Python worker: tblite.interface + wavefunction reuse, fixed Tel per trajectory,
        │      ALPB, spin; later g-xTB (axtb), NEB/refine jobs
        └── LocalEngine (Phase 6): NEW dedicated Web Worker, spawned lazily
               (occjs or axtb-WASM; AIMNet2-ONNX opt-in)
```

- **One simulation core, several engines.** Every engine answers the same question: *here are the positions; return energy, gradient, bond orders and charges*. The TypeScript integrator, restraints and bond perception are written once.
- **The server keeps the previous wavefunction per session.** Wavefunction reuse is a speed and robustness feature (2a).
- **Round trips matter for small systems.**
  - A 7–16-atom step costs 1–3 ms on the server.
  - Over Wi-Fi a round trip of ~2–10 ms (estimate) would cut throughput 2–4x.
  - Mitigations: run the engine on the same machine as the browser (the Mac) for small systems; add a "run K steps" call that runs the same integrator and restraint definitions server-side; or wire the i5 to the network (section 6).
- **Dedicated engine worker (Phase 6).** Do **not** put a WASM engine into `src/workers/chem3d.worker.ts`. That worker serves UFF requests with per-request timeouts (`src/app/panels/viewer3d.ts`), and a ~25 MB WASM init plus ~100 MB of RAM would stall them.
- **NanoVer-style streaming** (the server runs the MD and the browser receives frames) stays optional for long server-side jobs.

**Browser engine: decide in Phase 6, from measurements.**

| Criterion | occjs (LGPL option) | axtb compiled to WASM (chemsim route) | AIMNet2 / ANI via onnxruntime-web (measured option) |
|---|---|---|---|
| Availability | npm; Vite-ready (pass `wasmPath`/`dataPath`) | Must be built: Rust toolchain plus six WASI shims | Exported `.onnx` files exist (`rt-bench/mlip/onnx`); onnxruntime-web 1.31.1 (MIT) |
| Threading / browser risk | pthreads build with shared memory; loaded in headless Chrome without COOP/COEP. **Safari, Firefox untested** | Single-threaded WASI; no shared-memory risk | 1 thread needs no COOP/COEP in principle (one non-isolated run timed). 4 threads helped little in headless Chromium |
| Speed (Xeon) | 13 ms at 16 atoms; 88 at 48 (Node) | Unmeasured | AIMNet2: Node 18.7 / 54 / 138 ms at 16 / 59 / 101, Chromium 33.9 / – / 155. ANI-1xnr: Node 3.6 / 11.5 / 20.4, Chromium 5.1 / – / 29.8 |
| Smearing / SCF retry | Not documented | Yes | No SCF at all |
| Implicit water | No | In the library; not demonstrated in browser MD | No |
| Radicals | Conflicting evidence | Confirm | No |
| Download | ~34 MB raw / ~9 MB gzip | Unknown | AIMNet2 11.9 / 8.6 MB gzip; ANI-1xnr 3.0 / 2.5 MB; plus the runtime's WASM (size unmeasured) |

**Serving.** The page and `/engine` share one origin over HTTPS (`wss://`). An HTTPS page cannot open `ws://` (mixed content), and a page on plain http at a LAN IP gets no SharedArrayBuffer and no WebGPU.

**Fallback logic.**
- Probe the configured engines (section 6.6), then fall back to the in-browser engine once it exists.
- A 2-second micro-benchmark, including the round trip, sets the atom cap.
- If nothing is fast enough, offer **playback of recorded preset trajectories** and the labelled sketch mode.

### 5.3 Simulation core

**Two modes:**
- **Relax**: continuous minimisation with the xTB gradient, like Avogadro AutoOpt. It uses the same force cap and SCF handling as MD.
- **Collide**: velocity-Verlet MD at 0.5 fs, real hydrogen masses, no bond constraints, and a soft spherical wall. Do not use xtb's own defaults (4 fs, heavy H, SHAKE), which freeze bonds ([xtb docs](https://xtb-docs.readthedocs.io/en/latest/md.html)).

**Thermostat staging.** A 50 fs Bussi or Langevin thermostat would damp a launched velocity within ~100 fs (estimate). So:
1. Launch in the **centre-of-mass frame** with zero total momentum.
2. Run **NVE until first close contact or the first bond-order change**.
3. Then switch the strong thermostat on to soak up reaction heat.

**SCF defaults** (from 2b):
- tblite direct API with **wavefunction reuse**.
- On a failure, first retry from a fresh guess. If the run keeps failing, **restart it** at the higher electronic temperature rather than toggling step by step.
- **One electronic temperature per trajectory**: 300 K for neutral, radical and ALPB runs; 1000 K for gas-phase hard anions. Show it in the bias label.
- **ALPB by default for ion pairs.**
- Capped iterations, and "freeze frame and damp" as a last resort.

**Energy drift** is tiny when the SCF behaves (≤0.07 kcal/mol per 500 fs). A visible jump in total energy means an SCF fallback happened, so flag it. XL-BOMD (Phase 6) may still cut cost per step.

**Smooth display.** Interpolate between steps when they are slower than 60 Hz ([Luehr et al.](https://pubs.acs.org/doi/10.1021/acs.jctc.5b00419)). SCINE's mediator surrogate comes in Phase 6.

### 5.4 How the user interacts

1. **Draw** molecules in 2D and press *Playground*.
   - Total charge, unpaired electrons and multiplicity appear as **large editable toolbar chips**.
   - The multiplicity chip is active only on engines that support open-shell runs (the tblite service; a browser engine only if confirmed).
2. **3D embed and pre-relax.** UFF embedding, then xTB per fragment, with the Playground's own placement. The default `embed3D` row layout is not suitable (2f).
3. **Drag to steer.**
   - Spring from cursor to atom, with a **hard force cap**.
   - Shift-drag throws a whole molecule (mass-weighted force).
   - Velocities reset on release (Narupa).
4. **Collision launcher.**
   - Orient the fragments so the chosen reactive atoms face each other **on the centre-to-centre line**.
   - **Impact parameter** is a separate slider (0–3 Å, default 0). Whether b matters at low energy is untested: the 0/4 thiolate misses had b = 2.37 Å, but start distance, angle and energy also differed (2c). Phase 0 runs the b = 0 control.
   - Optional **"aimed shot"** that removes each fragment's random rotation at launch.
   - **Collision energy slider in COM kcal/mol**, 0–60, with fine steps below 5. Show the thermal context next to it: mean thermal ≈ 0.9; 3 is "gentle" but already ~3x thermal (~4% of collisions).
   - Anything above ~10 kcal/mol is labelled **"high-energy shot (biased)"**, because such collisions are thermally improbable: ~8×10⁻⁷ of collisions at 298 K exceed 10 kcal/mol, ~3×10⁻¹⁰ exceed 15. (It is not that the energy exceeds the real barrier; 15 is below the thiolate's reference.) Measured outcomes: thiolate at 15 (3/3); Diels–Alder at 30 (1/3) and 60 (3/3).
   - **"Start in contact"** places the molecules 3.5–4 Å apart, labelled as placement, not collision. Gas-phase anion pairs are already in GFN2's −16 kcal/mol complex well at that distance.
   - Approach takes time: a thiolate closing 2.5 Å needs 275 fs at 3 kcal/mol and 123 fs at 15. That is seconds of screen time.
5. **Help buttons for rare events:**
   - *Push together* (AFIR-style constant force). 11.5 kcal/mol/Å worked for Cl⁻ + CH₃Br in 1 ps; 2.3 and 5.8 did not.
   - *Squeeze*, *Heat ramp*.
   - *Metadynamics* later.
6. **Arrow-driven steering**, the feature unique to Chirally:
   - Arrows become restraints on **bonds to form** only. Pushing bonds apart is opt-in.
   - **Ramp weakly and release early**, at a bond-order threshold. Measured starting points: a 500 fs linear pull at k = 161 kcal/mol/Å² worked in 3/3 for thiolate, HOO• and Diels–Alder. Research used k = 30–100 for Diels–Alder and 69 for SN2.
   - **Record how much was forced: peak restraint energy and accumulated work.**
     - Do not use restraint energy at release. It was ≤2.0 kcal/mol in all 12 benchmark pulls, because atoms catch up with the moving target.
     - Peaks separated the cases clearly: Diels–Alder 48–50, HOO• 10–12.5, thiolate 2.5–5 kcal/mol.
   - **Labels:**
     - **spontaneous**: no bias;
     - **assisted**: released before the bond formed, with little work;
     - **forced**: formed while still pulled.
     - All 12 benchmark pulls formed their bonds during the pull, so all would be "forced". **A match under restraint is not evidence that the mechanism is right.**
   - Report "Your arrows predicted X; the simulation produced Y [label]".
   - Examples:
     - The steered Diels–Alder is **forced** (48–50 kcal/mol peak restraint).
     - In an **unsteered** gas-phase run, OH⁻ deprotonated the ester instead of adding (6/8 dedicated runs). That is the mismatch the panel should surface. Arrows pulling O onto C=O would have forced the addition.
7. **Energy readout.** Potential, kinetic and total energy, temperature, and **work you put in** (not "barrier"). Engines differ 2–5x in work for the same arrows (2d).
8. **Energy profile / NEB.**
   - Build the 3D product with the **same atom order**, aligned to the reactant (Kabsch plus hydrogen permutation), then run IDPP and NEB.
   - Multistep reactions become a chain of NEBs (saponification: addition, elimination, proton transfer).
   - **Barrier numbers only after g-xTB / Egret-1t / OrbMol refinement, labelled with the level of theory.** With GFN2 alone, show the pathway shape only.
   - Implicit-solvent NEB gives potential energy, not free energy.

### 5.5 Live bond detection mapped back to 2D

- **Draw bonds on WBO with hysteresis *and* a distance sanity bound** (e.g. under 1.3x the sum of covalent radii; tunable estimate). The two disagree:
  - Restricted singlet methyl radicals show WBO ≈ 1 at 3.4 Å, before any bond exists.
  - The hot ethane bond oscillates between 1.19 and 1.8 Å, so a distance rule fired in only 1/4 runs.
  - In Diels–Alder, WBO fires ~40 fs before the distance criterion (60 kcal/mol: 75–85 vs 115–130 fs; 30 kcal/mol: 105 vs 143–153 fs).
- **Open-shell bond orders from tblite 0.8.0** must be read as `bo.ravel().reshape(2,n,n).sum(0)`, because the array is mislabelled (n,n,2).
- **Round to half-integers** and scale tube thickness; optionally add the InteraChem "happiness" halo.
- **On a stable change, diff the bond-order matrix.** Gas-phase adducts flicker (2c), so require a hold time and prefer ALPB for ions.
  - Turning fractional orders into a 2D structure with formal charges needs **xyz2mol-style perception with a total-charge constraint** (Phase 4).
  - Send the product back to the canvas; atom indices map directly.

### 5.6 What to show honestly

**A persistent status strip:**
- **Engine and level**: "GFN2-xTB (semi-empirical), on this Mac" or "AIMNet2 (ML, closed-shell)".
- **Medium**: "Gas phase" (amber badge) or "Implicit water (ALPB)", plus "+ n explicit waters".
  - Tooltip: gas phase over-reacts anions and leaks charge between fragments; ALPB alone under-penalises hydroxide.
- **Fragment charges**, plus a **permanent "charge leaks between fragments" badge on gas-phase anion runs** (0.13–0.36 e moved in the runs measured, and it does not fade with distance).
- **Time scale**: "Simulated 312 fs (3×10⁻¹³ s) · playing at ~40 fs per second".
- **Bias**: "Unbiased", "High-energy shot: 30 kcal/mol", or "Steered (forced): peak restraint 48 kcal/mol". Always show the **electronic temperature** and any restart.
- **Spin and charge**: always visible.

**Disclaimers, one click away:**
- **A reaction that happens here instantly may be slow or absent in reality** (the list in section 1).
- A reaction you expect may never happen here on its own. An unreacted collision may also be a setup effect (start distance, aim, energy).
- A reaction you see here may take hours, or years, in a real formulation.
- Barriers at this level are often off by 8–14 kcal/mol and can be badly too low (Diels–Alder 5–6.5 vs ~26).
- **Not a skin-sensitisation, safety or stability prediction. Not a substitute for OECD TG 442C or other validated tests.**
- Classical nuclei (no tunnelling, no ZPE). Gas-phase products are unrealistically hot. Smearing shifts energies and forces.

### 5.7 Cosmetic preset "experiments"

All presets run on the tblite service first (Phases 2–3). Browser availability comes in Phase 6, gas phase only unless the chosen engine has ALPB.

| Preset | Phase | Setup | What the user sees | Honesty note |
|---|---|---|---|---|
| BH₃ + NH₃ | 2 | Relax or gentle collide, gas | Lewis adduct | chemsim's test; neutral, low SCF risk |
| Thiolate + methyl acrylate (sensitisation / cysteine reactivity) | 2 (gas and ALPB) | **Start in contact**: S 3.5–4 Å over Cβ, gentle centred approach. Alternative: 6 Å at ≥15 kcal/mol, labelled high-energy | S–Cβ bond in ~0.2 ps; flickers in gas, holds in ALPB | **Too fast: an artefact** (section 1). With cysteine pKa ≈ 8.3, the thiolate fraction is ~5% at pH 7.0 (viable epidermis, where haptenation happens) and ~14% at pH 7.5 (DPRA) (computed). GSH's pKa is higher, about 8.8–9.2 (from memory). Not a sensitisation prediction |
| Acrylate vs methacrylate (nail products: HEMA, IBOA) | 3, untested | Same setup with methyl methacrylate | Probably both add quickly | Real methacrylates are much less thiol-reactive. GFN2 may show both as barrierless, which teaches the engine's limits |
| Cl⁻ + CH₃Br SN2 | 2 | Push together, gas | Walden inversion in seconds | Charge −1. **Forced**; the 366 fs reflects the bias |
| OH⁻ + CH₃Cl, water vs gas | 3 | 6 Å backside, 3 kcal/mol; ALPB vs gas at Tel 1000 K | Water: no reaction. Gas: substitution or proton transfer | Teaches solvent and charge leakage. In the gas phase at Tel 1000 K, 3/4 runs took a probably-wrong proton-transfer channel; label it, and verify the acidities before using it to teach anything else |
| CH₃• + CH₃• | 3 | 6 Å, gentle; singlet vs triplet | Bond vs none | Restricted singlet bond orders appear early (5.5). Hot product. Only ~1/4 of real encounters are singlet |
| CH₃• + O₂ (proxy for L• + O₂) | 3 | Doublet vs quartet | Peroxyl radical within ~0.6 ps; quartet: nothing | Spin selection decides the outcome. n = 1 per setting so far |
| HOO• + bis-allylic C–H (lipid autoxidation) | 3 | 5 Å, gentle; or arrow-steered | Abstraction sometimes on its own (1/3), always when steered | **False positive** (section 1) |
| HOO• + phenol, or trimmed tocopherol (PMC chromanol, ~39 atoms) (antioxidants) | 3, untested | Doublet, gentle or steered | Probably abstraction of the O–H | **Collisions cannot rank antioxidants here.** GFN2 already makes peroxyl + bis-allylic H barrierless, so it cannot show that tocopherol (k_inh ≈ 3.2–3.5×10⁶ M⁻¹s⁻¹, ΔG‡ ≈ 8.5) traps peroxyls ~5×10⁴ times faster than propagation (k_p 62) |
| Diels–Alder | 4 (arrows); 2 as high-energy shot | Arrow-steered, or a 60 kcal/mol head-on shot | Cyclohexene | **Forced or high-energy**. GFN2 barrier 5–6.5 vs ~26. An AIMNet2 or Egret-1t comparison shows the engine dependence |
| OH⁻ + methyl acetate (saponification; methyl acetate stands in for ester emollients and triglycerides) | 3–5 | Gas → ALPB → ALPB + 3 H₂O, then arrows and an NEB chain | Gas: α-deprotonation. Bare ALPB: too-easy addition. With 3 waters: none until steered | The gas-phase enolate is not what happens in water. The lesson is "solvent and steering matter". Real ΔG‡ ≈ 18.8; barrier only after refinement |

**For antioxidants, a static tool beats dynamics.** Add a "compare X–H bond strengths" panel with g-xTB or OrbMol refinement and literature anchors. Approximate values, from memory and to verify: tocopherol O–H ≈ 78, bis-allylic C–H ≈ 76, phenol O–H ≈ 87 kcal/mol. For a formulator this is more useful than collisions.

---

## 6. Your hardware: where each part runs

All numbers in this section are **estimates** unless marked measured. They come from the reference-container measurements scaled by public single-thread benchmarks. Replace them with `chirally_sim_bench.py` results when available.

### 6.0 How to run the benchmark

> **Commands** (Python 3.10–3.14; about 2–5 minutes):
> ```
> uv run --python 3.12 --with tblite==0.8.0 --with numpy chirally_sim_bench.py
> # or
> python3 -m venv .venv && .venv/bin/pip install tblite==0.8.0 numpy && .venv/bin/python chirally_sim_bench.py
> ```
> **On the Mac:**
> - Needs **macOS 15 or later** (the wheel is tagged `macosx_15_0_arm64`).
> - Use AC power with Low Power Mode off.
> - Run it twice back-to-back to detect throttling, and once with `OPENBLAS_VERBOSE=2` to log the BLAS kernel.
>
> **On the i5:**
> - Find the P-cores with `lscpu -e` (MAXMHZ 4400 vs 3300; usually logical CPUs 0–7 are P-core threads and 8–15 E-cores).
> - Run it on a P-core with `taskset -c 0 python3 chirally_sim_bench.py`, and on an E-core with `taskset -c 8 ...`. Child processes inherit the pinning.
> - For the 4-session test, run 4 copies **in 4 separate folders**, pinned to `-c 0`, `-c 2`, `-c 4`, `-c 6`.
>
> **Caveats from reading the script:**
> - The JSON is named `chirally_bench_<hostname>.json`, and the XYZ filenames are fixed, so copies sharing a folder overwrite each other. The hostname may contain your name: check before sharing the file.
> - The script always runs a second 4-thread pass. Ignore it under single-core `taskset`. On macOS treat it with caution: the wheel ships both `libomp` and `libgomp`, so keep 1 thread for real use.
> - The printed "Nx faster" compares with the reference-BLAS Xeon numbers. On the Mac (OpenBLAS) or a conda-forge build, compare 32/59-atom results with the MKL columns (12.3 / 34.7 ms), not 18.9 / 68.6.
> - The field `barrier_kcal` is the peak potential energy of a pulled run, not a barrier (2c). Read it as `peak_epot_kcal`.
> - tblite's version is reported as "?". It is 0.8.0 if installed as above.
>
> **Send back:**
> - the JSON;
> - on the Mac, `sysctl hw.model` and `sw_vers` (these answer the Air-vs-Pro and macOS questions);
> - on the i5, `lscpu`, `free -h`, and how Python and tblite were installed.
>
> **Next version of the script (suggested):** an `--outdir` flag, a `--threads` option, an MKL reference column, the field renamed to `peak_epot_kcal`, the version read via `importlib.metadata`, the loaded BLAS and CPU affinity recorded, an optional thiolate b = 0 control (3 kcal/mol from 6 Å, 4 seeds), and an optional 10-minute sustained run.

### 6.1 How the machines compare per thread (estimates)

| Core | vs one reference vCPU | Basis |
|---|---|---|
| Reference "Xeon @ 2.1 GHz" (Emerald Rapids-class, AVX-512) | 1.0 | Effective clock measured at 3.2–3.45 GHz; public Geekbench 6 single-core 1,978–2,159 (not re-checked in this evidence) |
| **i5-1240P P-core** (Golden Cove, ≤4.4 GHz, AVX2 only) | **~0.95–1.15x** alone; ~0.85–1.0x with 4+ busy sessions at 28 W | Geekbench 6 single-core 2,102–2,209 (not re-checked) gives 0.97–1.12x |
| i5-1240P E-core (Gracemont, ≤3.3 GHz) | ~0.55–0.75x | estimate; measure |
| **Apple M4 P-core** | **~1.7–1.9x** | Geekbench 6 single-core 3,624–3,795 (not re-checked) |

**Caveats on these factors:**
- Single-thread scores ignore vector width. The Xeon's MKL numbers use AVX-512; the i5 has only AVX2, and the M4 uses 128-bit NEON with OpenBLAS's M4 kernels. That loss is folded into the wider ranges below, not measured.
- An earlier reconciliation input estimated the i5 at 1.5–2.5x and the M4 at 2–3x from the "2.1 GHz" label. That overstates the gap, because the reference vCPU actually boosts to ~3.3 GHz (measured).

**BLAS matters as much as the CPU** (inspected wheels):
- **On Linux** (the i5), `pip install tblite` bundles reference BLAS, so it performs like the "ref. BLAS" columns in 2a. It also needs the system `libgomp1` on slim images. The conda-forge build uses OpenBLAS by default, with MKL selectable.
- **On macOS** (the M4), the PyPI wheel already bundles **OpenBLAS 0.3.34 with M4-specific (VORTEXM4) kernels**. It requires **macOS 15 or later**.
- **axtb** has no macOS wheel (sdist only).

### 6.2 Expected GFN2-xTB speeds (MD, 1 thread, ms per step; estimates)

| Atoms | i5 P-core, PyPI wheel | i5 P-core, conda-forge OpenBLAS/MKL | i5 E-core, wheel | **M4 P-core, PyPI wheel** | Reference, measured (ref. BLAS / MKL) |
|---|---|---|---|---|---|
| 7 | 0.95–1.1 | 0.95–1.1 | 1.4–1.9 | 0.55–0.65 | 1.06 / 1.06 |
| 16 | 2.7–3.2 (155–185 fs/s) | 2.3–3.1 | 4.1–5.6 | **1.3–1.8 (280–380 fs/s)** | 3.07 / 2.54 |
| 32 | 17–19.5 | 11–16.5 | 25–34 | **6.5–11 (45–77 fs/s)** | 18.9 / 12.3 |
| 59 | 61–71 (7–8 fs/s) | 31–47 (11–16 fs/s) | 91–125 | **18–40 (12–28 fs/s)** | 68.6 / 34.7 |

How the ranges were built:
- **i5 conda-forge**: the low end assumes MKL/OpenBLAS matches the Xeon's MKL per unit of CPU speed; the high end allows ~1.3x for AVX2 vs AVX-512.
- **M4**: the low end assumes OpenBLAS on M4 matches MKL on the Xeon; the high end assumes it is no better than reference BLAS was.

Browser engines on the M4 (estimates: Xeon timings ÷ 1.7–1.9, using measured Chromium figures where they exist, otherwise Node × the measured Chromium/Node ratio of 1.1–1.8; **Safari unmeasured** and could differ either way):

| Engine | 16 atoms | ~50–60 atoms | ~100 atoms |
|---|---|---|---|
| occjs GFN2 (Chrome factor 1.0–1.5, estimate) | ~7–11.5 ms (45–73 fs/s) | ~46–77 ms at 48 atoms (6.5–11 fs/s) | ~260–430 ms at 99 |
| AIMNet2 ONNX (wasm, 1 thread) | ~18–20 ms | ~32–58 ms | ~81–91 ms |
| ANI-1xnr ONNX (wasm, 1 thread) | ~2.7–3.0 ms | ~8.5–10 ms | ~16–18 ms |
| UFF | ~1.6–1.8 µs | ~13–15 µs | ~32–36 µs |

**Reading these tables:**
- The **M4 is the fastest machine you own**: roughly 1.5–2.5x the i5 per session at 16 atoms with the stock wheels, and possibly more at 30–60 atoms (estimate).
- **For your own interactive work**, a local engine on the Mac beats the i5 on speed and avoids network round trips.
- **The i5 is the always-on host**: for other devices, shared sessions, queued NEB and refinement jobs, and times when the Mac runs only a browser.

### 6.3 Capacity, memory, thermals

| Host | Full-speed live sessions | Extra capacity | Memory | Thermal note |
|---|---|---|---|---|
| **i5-1240P, 8 GB** | **4**, one per physical P-core, pinned (usually logical CPUs 0, 2, 4, 6; verify with `lscpu -e`) | Up to 8 more on E-cores (usually 8–15) at ~0.55–0.75x; use them for NEB and refine jobs | Measured (research): ~98 MB RSS for 48-atom ASE MD. A bare tblite + numpy process is probably smaller: 30–39 MB was reported, but no output was saved (unverified). 1–2 torch ML processes at 0.3–0.8 GB each (estimate); ONNX processes ~50–150 MB (estimate). 8 GB is ample if any ZFS cache is capped | 28 W base power: with 4+ busy sessions each may slow 10–30% (estimate; measure) |
| **M4 MacBook, 24 GB** | 1–4 (the base M4 has 4 P-cores and 6 E-cores; an M4 Pro has more) | E-cores | Ample for engines and torch refiners | A fanless **Air** sustains one session fine but throttles under long multi-core loads. A long Cinebench comparison reportedly put the M4 Pro 14 ~21% ahead (not verified here). Use AC power with Low Power Mode off |

**Pinning:**
- **Linux**: one worker process per slot, each calling `os.sched_setaffinity`, with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`.
  - Docker: `--cpuset-cpus=0-7`.
  - LXC on Proxmox: `lxc.cgroup2.cpuset.cpus: 0-7`.
  - VM: `cpu: host` plus `affinity: 0-7`. A guest cannot tell P-cores from E-cores.
  - A 60–100-atom session that uses 2–4 threads must stay on P-cores.
- **macOS** has no core pinning. Start the engine at normal priority, never as a background-QoS launchd job, which confines it to E-cores. Keep 1 thread, because the wheel loads two OpenMP runtimes.

**GPU and NPU: not useful at these sizes.**
- tblite and axtb have no GPU path.
- For 7–100-atom ML graphs that take 1–40 ms on one core, dispatch and copy overheads would eat any Iris Xe or M4-GPU gain (estimate).
- If the i5's 8 GB is a single memory module, its iGPU also runs in the slower single-channel "UHD" mode.
- WebGPU was measured only on a software adapter (52–85x slower than wasm). Real-GPU WebGPU gets one measurement in Phase 6, not a design dependency. It is available in Chrome, and in Safari 26 on recent macOS (from release notes; not verified here).
- The Neural Engine is fp16 and unreachable from a browser.

### 6.4 Is the i5 the Proxmox box?

**If it is:**
- Run the engine in an **LXC container** pinned to the P-cores. LXC sees the host's AVX2, so axtb works too.
- Run Caddy and the static site in another LXC.
- Proxmox prefers VMs for Docker; Docker inside LXC needs nesting.

**If it is separate:**
- Install the engine bare metal or in Docker on the i5, and keep Caddy on the Proxmox host.
- In a VM, set CPU type `host` or `x86-64-v3`. The new-VM wizard defaults to `x86-64-v2-AES`, which hides AVX2 (verified in the Proxmox patch history), and VMs with no CPU line get `kvm64`.

### 6.5 The i5 software stack

> - **Packaging:** a micromamba-based Docker image or an LXC with micromamba; **Python 3.12 pinned**.
> - **Engine:** conda-forge tblite (OpenBLAS by default; MKL via conda-forge's BLAS switch, `libblas=*=*mkl`), numpy, and a WebSocket + msgpack server.
> - **Service:**
>   - runs under systemd or compose with a restart policy, a health-check endpoint (`/engine/health`) and logs;
>   - one worker process per P-core slot, pinned, with the `*_NUM_THREADS=1` variables;
>   - runs as non-root, with no outbound network.
> - **Optional parts:**
>   - axtb only when g-xTB is wanted (needs AVX2, which the i5 has);
>   - onnxruntime only for opt-in AIMNet2 (1 thread);
>   - torch from the CPU index with a constraints file, only for Egret-1t / OrbMol refiners, one job at a time.
> - **Memory:** if this is the Proxmox host with ZFS, cap the ARC (e.g. 1–2 GB; estimate) so 8 GB stays comfortable.

### 6.6 Deployment layout

```
M4 MacBook (main client)
 ├─ Safari/Chrome ──► https://chirally.<lan-domain>          (Caddy, real TLS certificate)
 │                       ├─ static Chirally build
 │                       └─ /engine ──► reverse_proxy <i5>:8765  (wss, LAN-only)
 └─ local engine: Python + tblite wheel, 1 thread, bound to 127.0.0.1:8766
      ├─ development: Vite dev server proxies /engine to it (same origin, localhost)
      └─ daily use: only if the hosted page can reach it (Phase 0 test)

Proxmox host: Caddy + static site (LXC); engine LXC here too if the i5 is the host

i5-1240P (always-on engine)
 ├─ dispatcher: 4 live slots pinned to P-cores (0,2,4,6); session cap 4, then queue
 ├─ E-cores (8-15): NEB / g-xTB / Egret-1t refine queue, overflow sessions
 └─ stack as in 6.5
```

**Reaching the Mac-local engine:**
- **For development**, use Vite's dev-server proxy: `server.proxy['/engine'] = { target: 'ws://127.0.0.1:8766', ws: true }`. The page and engine share an origin, and localhost is a secure context.
- **For daily use from the hosted page**, the browser must allow an HTTPS page to reach localhost. Safari treats `ws://localhost` from an HTTPS page as mixed content. Chrome 142+ asks for a Local Network Access permission for loopback connections (from release notes; not verified here). Test both in Phase 0.
- **The origin trap.** Serving a separate copy of Chirally from `http://localhost:8766` avoids both problems but is a different origin. Chirally keeps the user library, autosave and versions in `localStorage` (`src/app/panels/library.ts:132–140`, `src/app/app.ts:984–1037`), so drawings saved on `chirally.<lan>` would not appear there. Use it only with an export/import step, or not at all.

**Probe order on page load:** same-origin `/engine`, then the configured localhost URL (if the Phase 0 test passed), then the configured server URL, then WASM (Phase 6).

**Latency:** measure `ping -c 200 <i5>` from the Mac. On Wi-Fi, route sessions of 30 atoms or fewer to the local engine, or use the batched "K steps" call.

### 6.7 Security for the engine endpoint

A compute endpoint that accepts coordinates is an attack surface, even on a LAN.
- **Browsers do not apply CORS to WebSockets.** Any web page open in your browser can try to open `wss://chirally.<lan>/engine` or `ws://localhost:8766` (cross-site WebSocket hijacking, DNS rebinding).
  - **Check the `Origin` header** against an allow-list.
  - **Require a session token** issued by the Chirally page.
- **Bind the Mac engine to 127.0.0.1 only.**
- **Validate every request:** atom cap, element allow-list, finite coordinates, maximum steps, maximum message size. Set per-session CPU-time and idle timeouts.
- **Never unpickle client data.** Never let a client choose a file path or a model checkpoint. Load torch weights only from pinned hashes.
- **Run the engine as non-root** in its container or LXC, with no outbound network.
- **Real TLS on a LAN name:** either Caddy with DNS-01 challenges on a domain you own, or Caddy's internal CA with its root certificate trusted on the Mac. Self-signed certificates are fragile in Safari.
- **Keep `/engine` LAN-only:** a Caddy `remote_ip private_ranges` matcher plus a firewall rule. Use Tailscale or WireGuard for remote use, never an open port.

---

## 7. Phased roadmap

Effort figures are **estimates** in full-time weeks for one developer who knows the codebase. Part-time at about 10 hours a week, multiply calendar time by roughly 4.

| Phase | What ships | Effort (estimate) | Acceptance test (suggested) |
|---|---|---|---|
| **0. Measure and decide** | (a) Play with [chemsim](https://github.com/neoden/chemsim) for an hour. (b) **Run `chirally_sim_bench.py`** on the M4 and the i5 as in the 6.0 box (P-core, E-core, 4 concurrent pinned copies). Optionally repeat on conda-forge tblite. (c) Thiolate **b = 0 control**: 3 kcal/mol from 6 Å, 4 seeds, on the Mac (about a minute; estimate). (d) Mac-to-i5 `ping` median and p99. (e) Can the hosted HTTPS page reach a localhost WebSocket in Safari and in Chrome? (f) Is the i5 the Proxmox host? Bare metal, LXC or VM? | 1–2 days | A filled-in table: ms/step at 16/32/59 atoms on each machine, with BLAS and macOS/browser versions recorded; the b = 0 result; the latency; and a one-line decision on where the daily engine runs |
| **1. UFF pair-list fix (own PR)** | Verlet list with a ~1–2 Å skin, rebuilt when an atom moves more than half the skin; force cap; shifted Coulomb | 2–4 days | A **vitest** unit test: two molecules started 14 Å apart and propelled together at 30 kcal/mol in a short test-harness UFF MD never get closer than 2.5 Å (C–C). Existing 3D tests still pass |
| **2. Core, engine service and first presets (Mac-local)** | `Engine` interface and RemoteEngine. Python service on `tblite.interface` with wavefunction reuse, msgpack over WebSocket, bound to 127.0.0.1, behind the Vite proxy; Origin check and session token. Playground placement instead of the `embed3D` row. Relax mode with spring drag and force cap. Collide: velocity Verlet with staged thermostat, COM launch, wall; **launcher with COM energy and thermal context, impact parameter, aimed shot, "start in contact", high-energy labels**; velocity reset; *Push together*. Fixed electronic temperature per trajectory with restart-on-failure; ALPB default for ions; fragment charges and the gas-anion badge. Live bonds (WBO plus distance bound); charge chip; energy plot with work and peak-restraint readout; honesty strip. Presets: BH₃ + NH₃, thiolate + acrylate (gas and ALPB), Cl⁻ + CH₃Br, Diels–Alder as a labelled high-energy shot. Licences page and a LICENSE file | 2.5–3.5 weeks | BH₃ + NH₃ forms B–N within 10 s on the M4 in Safari and Chrome, with 0 SCF failures and no UFF job timing out. **Plumbing test:** thiolate + acrylate from "start in contact" forms S–Cβ within 30 s of wall time in 5/5 runs, with the "too fast: artefact" label and the bias/Tel strip visible. Cl⁻ + CH₃Br with push inverts within 30 s, labelled "forced". A page from another origin is refused. Record browser and macOS versions |
| **3. Engine on the i5; spin and solvent presets** | Same service on the i5 behind Caddy at `/engine` (stack in 6.5; security in 6.7); 4 pinned P-core slots, session cap and queue; optional "run K steps" call; unpaired electrons and spin; multiplicity chip; radical, HOO•, OH⁻ + CH₃Cl and saponification presets; settings toggle with fallback | 1–1.5 weeks | CH₃• + O₂ bonds on the doublet and not the quartet in 5/5 runs. OH⁻ + CH₃Cl in ALPB runs 2 ps with 0 SCF failures and energy drift under 0.05 eV. 4 concurrent 16-atom sessions on the i5 (conda-forge build, pinned to P-cores 0/2/4/6), timed from the client including the round trip, each stay within 25% of a lone session. Stopping the server falls back without losing the scene |
| **4. Arrow-driven steering and product mapping** | Forming-bond restraints (break restraints opt-in); ramp and release on bond order; peak-restraint and work record; spontaneous/assisted/forced labels; xyz2mol-style perception with a total-charge constraint; product sent back to the canvas; "predicted vs simulated" panel | 1.5–2.5 weeks | The arrow-steered Diels–Alder gives cyclohexene labelled "forced". The thiolate adduct (ALPB) comes back to the canvas as the enolate with charge −1 |
| **5. Energy profile / NEB and refine** | Same-atom-order product build (Kabsch plus hydrogen permutation); IDPP plus GFN2/g-xTB NEB on the i5 E-core queue; NEB chains; pathway-shape view; barrier numbers only after g-xTB / Egret-1t (neutral) / OrbMol refinement; AIMNet2-NSE first pass labelled as such; explicit-water helper; X–H bond-strength panel | 2–3 weeks | The Cl⁻ + CH₃Cl NEB reproduces the GFN2 scan shape. Each Diels–Alder NEB barrier is at or below that engine's own synchronous-scan maximum (GFN2 5.2, Egret-1t 24.4), is labelled with its level of theory, and is shown next to the experimental ΔH‡ ≈ 25.8 (ZPE and thermal caveat) for information, not as pass/fail |
| **6. Browser engine and upgrades** | Browser micro-benchmark page (UFF, occjs, onnxruntime-web test vectors, chemsim's test pages; logs `crossOriginIsolated` and the WebGPU adapter); occjs or axtb-WASM LocalEngine in a lazily spawned worker, excluded from the service-worker precache; optional AIMNet2-ONNX engine (1 thread); g-xTB live (opt-in); mediator surrogate; XL-BOMD; metadynamics; IM-UFF sketch; squeeze/AFIR auto-collide | 3–5 weeks | The chosen WASM engine loads in Safari and Chrome on the M4, runs 1 ps of each gas-phase preset with SCF failures counted, and matches tblite energies. AIMNet2 reproduces its ONNX test vector in both browsers and runs the steered Diels–Alder preset with the engine label shown |

**Total (estimate):** Phases 0–5 take about 7.5–11.5 full-time weeks; with Phase 6, about 10.5–16.5. Part-time at ~10 hours a week, Phases 0–5 are roughly 7–11 months of calendar time. Re-estimate after Phase 0.

---

## 8. Risks and open questions

| # | Risk / question | How to de-risk |
|---|---|---|
| 1 | **False negatives.** Users expect collisions to react, but thermal chemistry needs steering. A setup effect can also give "no reaction" (thiolate 0/4 from 6 Å; cause untested) | Steering, arrows and NEB are first-class. Phase 0 b = 0 control. Time-scale and bias labels everywhere |
| 2 | **False positives and wrong numbers** (the section 1 list). Barriers are far too low (Diels–Alder 5–6.5 vs ~26); reaction energies 10–25 too exothermic | A permanent "may be slow or absent" disclaimer. Barrier numbers only after refinement. High-energy shots labelled as biased. A small validation set for your classes (ester hydrolysis, transesterification, Michael additions, lipid autoxidation). **Open: which classes matter most?** |
| 3 | **Antioxidant ranking is impossible with GFN2 collisions** (propagation is already barrierless) | Static X–H bond-strength tool with refinement and literature anchors (5.7) |
| 4 | **Browser engines unmeasured in Safari** (occjs needs shared memory; only headless Chrome tested) | Server-first removes this from the critical path. Phase 6 test. **Do not enable COOP/COEP for now** (threads gained little in Chromium). If ever needed: set the headers in Caddy (no clash with `public/sw.js` unless using the coi-serviceworker shim); add `crossorigin="anonymous"` to the two PubChem `<img>` tags in `src/app/panels/pubchem.ts` (lines 105, 139); use `require-corp` (Safari lacks `credentialless`) |
| 5 | **occjs lacks solvent, smearing control and confirmed open-shell support** | Server for these features. Grey out unsupported options. Mark browser presets "gas phase" |
| 6 | **SCF failures** in gas-phase hard anions (up to 214 per 2 ps run at Tel 300 K) | Wavefunction reuse; one electronic temperature per trajectory; ALPB for ions; restart, not toggle; log failures per preset |
| 7 | **Smearing may change outcomes** (1 clean 300 K run SN2 vs 3/4 proton transfer at 1000 K, probably the wrong channel) and per-step switching injects heat | Fixed electronic temperature per trajectory; show it; never compare across values; ALPB for ions; verify the gas-phase acidities |
| 8 | **Timings may not transfer**: reference container, Node not Safari, estimated i5/M4 factors, AVX-512 vs AVX2/NEON | `chirally_sim_bench.py` on both machines; the in-app micro-benchmark sets the atom cap. **Open: MacBook Air or Pro, and which macOS?** |
| 9 | **Reference BLAS in the Linux wheel** (2.2–4.5x slower at 59–101 atoms) | conda-forge tblite on the i5; record the BLAS in the benchmark output |
| 10 | **Network latency**: Wi-Fi round trips can exceed the step cost at 7–16 atoms | Mac-local engine for small systems; "K steps" batching; wire the i5 |
| 11 | **Reaching localhost from the hosted HTTPS page** (Safari mixed content; Chrome Local Network Access prompt), and **the origin trap** (a localhost copy has a separate `localStorage` library) | Vite proxy for development; Phase 0 test for daily use; otherwise the i5 is the daily engine |
| 12 | **Energy blow-up vs damped collisions** | Staged thermostat, force caps, velocity reset, wall; show the temperature |
| 13 | **Confirmation bias in arrow steering** (all 12 benchmark pulls would be "forced") | Forming-bond restraints only by default; weak ramp, early release; peak restraint energy and work; labels |
| 14 | **Solvent realism and charge leakage**: gas-phase anions keep only −0.64 to −0.87 e, even when 12–23 Å apart; ALPB under-penalises hydroxide | ALPB default for ions; "add n waters" helper; fragment charges and a permanent gas-anion badge |
| 15 | **Spin**: the wrong multiplicity gives the wrong chemistry; restricted-singlet bond orders appear early; no ML potential handles radicals | Unpaired electrons derived from the drawing; multiplicity chip; spin-polarised GFN2 on the server; WBO plus distance for bonds |
| 16 | **UFF frozen pair list** (pass-through beyond 12 Å; no force cap at line 416; row embedding) | Phase 1 PR with a Verlet list, a force cap, shifted Coulomb and a vitest test; Playground placement in Phase 2 |
| 17 | **AIMNet2 ONNX forces vary between runs with more than 1 thread** (up to 0.13 eV/Å in saved runs); unreliable in gas-phase ionic collisions | numThreads = 1 everywhere; neutral closed-shell scope; not yet tested on ARM |
| 18 | **Exposing a compute endpoint** | Section 6.7: Origin check, session token, input limits, non-root, LAN-only, real TLS, VPN. **Open: LAN-only or public?** |
| 19 | **Licensing**: shipping WASM or models counts as distribution | occjs under LGPL (not GPL xtb-wasm); axtb 0.2.x (verify the g-xTB NOTICE); ship only the occjs browser entry; include third-party notices; follow chemsim's LGPL pattern. **Add a LICENSE file** (package.json says MIT; the repo has none). ML weights: AIMNet2 MIT (the AIMNet2-2025 weights licence was not checked); ANI code MIT, ANI-1xnr weights per the model card, and our ANI ONNX files are re-implementations that keep the MIT notices; Egret MIT per Rowan's listing (check its LICENSE); **MACE-OFF ASL, non-commercial: never bundle, and not even server-side if your work is commercial**; UMA gated. Load torch checkpoints only from pinned hashes. Unchecked: MACE-OMol25, Avogadro, ChemTube3D/webORA terms, FlowER/React-OT. **Open: commercial use, strict MIT bundle?** |
| 20 | **Bundle weight** (occjs ~34 MB raw; AIMNet2 12 MB; `vite.config.ts` line 26 precaches everything) | Dynamic import; exclude engines and models from precache; cache lazily |
| 21 | **Young dependencies** (axtb from 7 Nov 2026; g-xTB "preliminary"; sci-form-wasm one day old) | Pin versions; cross-check against tblite; g-xTB opt-in |
| 22 | **Roadmap optimism** (charge perception, product alignment, launcher redesign) | Acceptance tests per phase; re-estimate after Phase 0 |

---

## Appendix A. What changed since version 1, and how the conflicts were resolved

Version 1 was written before the dedicated benchmarks reached the author. Changes:
- **Collision outcomes depend on setup.**
  - The thiolate reacts in contact, but missed from 6 Å at 3 kcal/mol for reasons not yet separated.
  - Diels–Alder reacts only in 30–60 kcal/mol head-on shots.
  - HOO• abstracts a bis-allylic H on its own, another false positive.
- **Server speeds were understated.** The PyPI Linux tblite wheel ships reference BLAS. MKL makes 32–101-atom steps 1.5–4.5x faster.
- **The SCF fallback ladder was replaced** by one fixed electronic temperature per trajectory.
- **ML potentials were measured in a browser** (onnxruntime-web). AIMNet2 is an opt-in neutral closed-shell option.
- **Chirally's UFF has a real bug** (frozen pair list).
- **A recommendation, the hardware section, a benchmark box and an endpoint-security section were added.**

Conflicts between version 1 (research side runs) and the dedicated benchmarks:
- **Thiolate.** Both results stand. GFN2 adds near-barrierlessly once S sits over Cβ at 3.5–4 Å (7/7). From 6 Å, 3 kcal/mol, b = 2.37 Å, it missed (0/4). At 15 kcal/mol it connected (3/3). The cause of the misses is a hypothesis to test, not a measured aim effect.
- **HOO•.** "Only with help" was inferred, never measured. The benchmark found 1/3 spontaneous.
- **Diels–Alder.** It "never reacted thermally". It did react in head-on shots at 30 kcal/mol (1/3) and 60 kcal/mol (3/3).
- **MLIPs.** Version 1 said MACE-OFF/Egret were "not measured" and ANI ONNX export failed. The mlip benchmark measured them all and exported ANI-1xnr, ANI-2x, AIMNet2, MACE-OFF23-small and Egret-1S to ONNX.
- **CH₃• + CH₃• "bond in 20 fs"** and **CH₃• + O₂ "C–O in 10–30 fs"** were bond-order threshold artefacts.
- **OH⁻ + CH₃Cl "Tel changes chemistry"** rests on 1 clean 300 K run vs 4 clean 1000 K runs; the other three "300 K" runs switched temperature.

## Appendix B. Measurement scripts, data and provenance (this container)

In the repository these files live under `docs/reaction-playground/`: `rt-bench/xtb` → `bench/xtb`, `rt-bench/mlip` → `bench/mlip`, `rt-bench/browser` → `bench/browser`, `macbench/chirally_sim_bench.py` → `bench/chirally_sim_bench.py`. Not committed (regenerate with the scripts if needed): the ONNX model files, most trajectories (the six shown on the page are in `bench/xtb/traj/`), `.log` files (ignored by git), and the research side-experiment folders (`methods_bench/`, `scripts/`, `sim/`, `coi-test/`).

- **Dedicated xtb benchmark:**
  - scripts in `rt-bench/xtb/scripts/` (`common.py`, `systems.py`, `bench_sp.py`, `bench_md.py`, `react.py`, `scans.py`, `analyze_traj.py`, `with_mkl.sh`);
  - results in `rt-bench/xtb/results/` (`sp_*.json`, `md_*.json`, `reactions_*.json`, `reaction_groups.json`, `traj_analysis.json`, `scans*.json/log`, `steer_*.dat`);
  - animatable trajectories in `rt-bench/xtb/traj/` and `traj/all/` (one frame per 5 fs, with energies, charges, distances and WBOs in each comment line).
  - The DA/HOO/methyl scans are only in `scans.log`; the `scans_da_hoo_methyl_sn2_sn2alpb.json` named in the bench file list does not exist.
  - The bench setup's note that the wheel bundles libgomp is wrong (2a).
  - The xtb summary's "2/4 bounce" for the thiolate undercounts: all four ended separated.
- **Dedicated mlip benchmark:** `rt-bench/mlip/scripts/`, `rt-bench/mlip/onnx/` (ONNX files, sidecars, test vectors), `results/dascan_summary.json`, `reaction_groups.json`, `ort_retime_part1.jsonl`, `ort_retime_part2.json`, `final_timings.json`. The mlip summary's 0.42 eV/Å AIMNet2 thread-variance figure is not in any saved file. Saved files show 0.038 eV/Å (ORT CPU, 4 threads) and 0.069 / 0.134 eV/Å (wasm, 4 threads).
- **Dedicated browser benchmark:** `rt-bench/browser/results/` (`ort_js.jsonl`, `chromium_ort.json`, `chromium_probe.json`, `uff_timings.json`, `uff_topology_demo.json`, `aimnet_wasm_forces_*.json`, `pyodide_bench.json`, `rxproxy_timings.json`); trajectory `rt-bench/browser/traj/uff_collision_gap14A_30kcal.xyz`.
- **Your-hardware benchmark:** `macbench/chirally_sim_bench.py`. Its validation run (`macbench/run_here/chirally_bench_vm.json`) reproduced the dedicated numbers within ~15% (MD 1.22 / 2.90 / 19.3 / 71.8 ms vs 1.06 / 3.07 / 18.9 / 68.6). Known issues and suggested changes are in the 6.0 box.
- **Research side experiments:** `methods_bench/`, `scripts/` (`bench_occ.mjs`, `bench_tblite.py`, ...), `sim/` logs (`A_*`, `C_*`, `D*`, `E_*`, `demoF.py` and `F-*_final.xyz` for CH₃• + O₂), `coi-test/index.html`. Reconciliation helper: `impact.py` (impact parameters, approach times). `hw_clock/rss.py` exists, but its output was not saved.
- **Wheels inspected:** `hw_whl_tblite_linux312_x/` (reference BLAS, needs system libgomp) and `hw_whl_tblite_mac312_x/tblite/.dylibs/` (OpenBLAS 0.3.34, VORTEXM4, plus libomp and libgomp).

**Versions**
- xTB and research stack: tblite 0.8.0, axtb 0.2.0, scine-sparrow 5.2.0, torchani 2.15.1 (torch 2.13.0+cpu; install from the CPU index or pip pulls a 5 GB CUDA build), aimnet 0.2.6, mace-torch 0.3.17 (e3nn 0.4.4; cannot share a venv with fairchem-core 2.26.0), orb-models 0.7.0.
- ONNX and browser stack: onnx 1.23.2, onnxruntime 1.32.0, onnxruntime-web/-node 1.31.1, ase 3.30.0, occjs 0.9.7, Node 22, headless Chromium 158, Pyodide 314.0.8.

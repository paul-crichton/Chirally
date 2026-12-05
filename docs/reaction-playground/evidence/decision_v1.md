# Reaction Playground for Chirally: can we watch reactions happen in real time?

*Decision document, 27 Nov 2026. It draws on the research gathered for this question and on benchmarks run in our build container. "Measured" means a number came from those runs. "Estimate" means a number is reasoning, not measurement. Every other figure cites its source. All speeds come from a shared 4-vCPU 2.1 GHz Xeon, so your hardware will give different numbers.*

---

## Terms used in this document

| Term | Meaning in plain words |
|---|---|
| **SCF** (self-consistent field) | The iterative loop a quantum method runs at every step to settle the electron distribution. If it "fails to converge", that step produces no usable forces. |
| **Electronic temperature (Fermi smearing)** | A numerical setting that spreads electrons over orbitals near the HOMO–LUMO gap so the SCF converges more easily. It is **not** the temperature of the molecules. Here it is always written "electronic temperature", and "temperature" alone means the motion of the atoms. |
| **ALPB** | An implicit water model in xTB. Water is a continuum, not explicit molecules. |
| **GMTKN55 / WTMAD-2** | A large benchmark of chemistry energies and its weighted error score in kcal/mol. Lower is better. The "barrier" subset covers reaction barriers. |
| **NEB / IDPP / IRC** | Methods that compute the minimum-energy path between a known reactant and a known product (NEB), build a starting guess for that path (IDPP), or trace the path down from a transition state (IRC). |
| **Wiberg/Mayer bond order** | A bond strength computed from the electrons (about 1 for single, 2 for double). It is used to draw bonds live. |
| **Multiplicity / uhf** | Spin state: singlet (all electrons paired), doublet (one unpaired), triplet (two), quartet (three). "uhf" is the number of unpaired electrons given to xTB. |
| **NVE / thermostat** | NVE means no heat bath, so total energy is conserved. A thermostat (Bussi, Langevin) adds or removes heat to hold a target temperature. |
| **ZPE** | Zero-point energy, the vibrational energy molecules keep even at 0 K. Experimental ΔH includes it. A raw computed ΔE does not. |
| **Force units** | Forces are given in **kcal/mol/Å** and spring stiffnesses in **kcal/mol/Å²** (1 eV/Å = 23.06 kcal/mol/Å). |

---

## 1. Short answer

**Yes, it can be built, and versions of it already exist.** The engine to use is **GFN2-xTB**, a semi-empirical tight-binding quantum method. It is far cheaper than the DFT that ORCA runs. It needs no bond list, so bonds can form and break wherever the electrons put them. The open-source browser app [neoden/chemsim](https://github.com/neoden/chemsim) already lets you push two molecules together and watch GFN2-xTB dynamics live. Research tools have offered interactive reactive quantum chemistry on the desktop for years:
- [InteraChem](https://www.osti.gov/pages/servlets/purl/1873512) and Narupa/[NanoVer](https://arxiv.org/abs/2606.30678) run live dynamics.
- [SCINE Heron](https://arxiv.org/abs/2406.09541) lets you pull atoms while it continuously re-optimises the structure. That is interactive, but it is not collision dynamics.

**What it costs per step (measured, 1 CPU thread):**
- **In the browser** (occjs WebAssembly, the default engine): **5.5–88 ms per step for 6–48 atoms**.
- **Natively on a server** (tblite/axtb): **1–28 ms per step** for the same sizes.

**What "real time" honestly means.** Reactive dynamics needs a time step of about 0.5 fs, because hydrogens vibrate every ~11 fs. Simulated time per real second = (1000 / ms per step) × 0.5 fs.

| Cost per step | Simulated time per real second | Where we measured this cost |
|---|---|---|
| 1 ms | 500 fs | axtb native, 6 atoms |
| 5.5 ms | 91 fs | **browser**, 6 atoms |
| 10 ms | 49 fs | tblite native, 24 atoms (caffeine) |
| 13 ms | 38 fs | **browser**, 16 atoms |
| 37 ms | 13.5 fs | **browser**, 24 atoms |
| 88 ms | 5.7 fs | **browser**, 48 atoms |

So "real time" means **about 6–90 femtoseconds of chemistry per second of screen time in the browser**, and up to about 500 fs/s natively for very small systems. That is enough to watch bonds vibrate, form and break. It is about a trillion times too slow to wait for an ordinary reaction.

### Two ways the simulation can mislead you

**1. False negatives: real reactions are rare events.** The Eyring equation at 298 K gives the average time one molecule waits to cross a barrier ([Eyring equation](https://en.wikipedia.org/wiki/Eyring_equation); computed). The table assumes the two molecules are already in contact (an encounter complex) and a transmission coefficient of 1.

| Barrier ΔG‡ (kcal/mol) | Molecular waiting time | Screen wait, native (150 fs/s, ~13 atoms) | Screen wait, browser (13.5 fs/s, 24 atoms) |
|---|---|---|---|
| 2 | 4.7 ps | 31 s | 6 min |
| 5 | 0.74 ns | 1.4 hours | 15 hours |
| 10 | 3.4 µs | 266 days | 8 years |
| 15 | 16 ms | ~3,400 years | ~37,000 years |
| 20 | 74 s | ~16 million years | ~170 million years |

Most cosmetic chemistry in water sits at about 15–25 kcal/mol. Reference values below come from bimolecular rate constants, 1 M standard state:
- Ester hydrolysis by OH⁻: ΔG‡ ≈ 18.8 (from k_OH of methyl acetate).
- H-abstraction by peroxyl radicals: ≈ 15.
- Glutathione + acrylamides: ≈ 19–22. This includes thiol ionisation. Acrylates react faster, so for them it is an upper bound.

**In reality, none of these happens by chance in the few picoseconds a playground can show.**

**2. False positives: GFN2-xTB makes some reactions happen instantly that are slow or absent in reality.** Its barriers are often too low. Causes include delocalisation error ([review](https://wires.onlinelibrary.wiley.com/doi/full/10.1002/wcms.1636)) and missing desolvation in implicit water. Our runs showed this directly:
- Thiolate + methyl acrylate reacted in **7 of 7** runs within 0.2 ps, including in ALPB water, against a real ΔG‡ of about 19–22.
- Bare OH⁻ added to methyl acetate in ALPB water in **2 of 3** runs, against a real ΔG‡ of 18.8.
- GFN2-xTB puts the Diels–Alder barrier at about 6.5 kcal/mol against about 26 experimentally.

**For a formulator this is the bigger risk:** *a reaction that happens here instantly may be slow, or absent, in a real formulation.*

**What reacts on its own, and is also fast in reality** (barrierless or nearly so):
- radical–radical recombination on the singlet surface (our runs);
- radical + O₂ on the doublet surface (our runs);
- gas-phase proton transfer to a strong base (our runs);
- Lewis acid–base adducts such as BH₃ + NH₃ (chemsim's test suite, not our runs).

The thiolate Michael addition is barrierless in the **gas phase** (DFT literature). In water, its instant reaction is a GFN2 artefact.

**How existing tools handle rare events.** They bias the simulation:
- the user pulls atoms with a spring (interactive MD);
- molecules are heated and compressed in a shrinking sphere (the [ab initio nanoreactor](https://www.osti.gov/servlets/purl/1293892));
- an artificial force pushes two fragments together ([AFIR](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/67240/Maeda_ChemRec_MS_6427.pdf));
- metadynamics adds a growing bias along a chosen coordinate;
- the path between a known reactant and product is computed (NEB/IRC) and played back.

Chirally has something none of those tools have: **an arrow-pushing engine that already knows which bonds should form and break.** Those arrows are the steering instructions a biased simulation needs. Every steered result must be labelled as steered, so that a "match" is never mistaken for proof (section 5.4).

---

## 2. What the measurements in this container showed

Test machine: a shared 4-vCPU KVM Intel Xeon at 2.1 GHz with AVX2 and AVX-512. Two runs were made:
- **Clean run:** occjs vs tblite head-to-head. A verifier repeated it and agreed within about 20%.
- **Contended run:** the cross-engine comparison. Another job was using 100% CPU, so treat these numbers as **upper bounds**.

Your Proxmox box may lack AVX2 under default settings, and the browser has none anyway. Phase 0 re-measures on your hardware.

### 2a. Speed: ms per energy+gradient step, 1 thread, warm-started SCF

| Engine (where it runs) | Run | 6 atoms | 16 atoms | 24 atoms (caffeine) | 48 atoms | 83–99 atoms | fs per second at 24 / 48 atoms |
|---|---|---|---|---|---|---|---|
| **GFN2-xTB, occjs WASM** (browser engine, timed in Node 22's V8) | clean | 5.5 | 13.0 | 37.1 | 87.8 | 490 (99) | 13.5 / 5.7 |
| **GFN2-xTB, tblite native** | clean | 2.4 | 4.2 | 10.2 | 28.0 | 164 (99) | 49 / 18 |
| GFN2-xTB, tblite native | contended | 2.0 | 3.7 | 12.2 | 67 | 145 (83) | 41 / 7.5 |
| **GFN2-xTB, axtb native** (Rust) | contended | 1.0 | 2.0 | 6.5 | 20.9 | 43.5 (83) | 77 / 24 |
| g-xTB 2.0.1, axtb native | contended | 2.3 | 6.2 | 22.0 | 56 | 130 (83) | 23 / 9 |
| GFN1-xTB, tblite | clean | 2.2 | 5.3 | 14.8 | 45.9 | 264 (99) | 34 / 11 |
| GFN1-xTB, tblite | contended | – | 6.2 | 16.6 | – | – | 30 / – |
| PM6, SCINE Sparrow ⚠ | contended | 3.9 | 2.8 | 13.8 | 90 | 168 (83) | 36 / 6 |
| DFTB3, SCINE Sparrow ⚠ | contended | 0.7 | 1.6 | 9.0 | 71 | 163 (83) | 56 / 7 |
| ANI-1xnr, PyTorch CPU ⚠ | contended | – | 18.3 | 32.2 | 25.4 | 27.4 (83) | 16 / 20 |
| AIMNet2, PyTorch CPU | contended | 16.6 | 18.6 | 37.5 | 27.1 | 47.2 (83) | 13 / 18 |
| OrbMol (OMol25-class ML), CPU | contended | 57 | 117 | 247 | 491 | 985 (83) | 2 / 1 |

⚠ **Noisy rows.**
- PM6 is slower at 6 atoms (3.9 ms) than at 16 (2.8 ms).
- ANI-1xnr is slower at 24 atoms (32.2) than at 48 (25.4).
- Sparrow results conflict: a separate measurement gave PM6 36 ms and DFTB3 29 ms at 49 atoms, against 90 and 71 ms at 48 atoms here. Re-measure before using Sparrow numbers to rule an option in or out.

Whole MD steps with tblite (contended-era physics runs, Python overhead included):
- 8 atoms: 0.7–0.8 ms (about 600 fs/s)
- 13 atoms: 3.0–3.3 ms (about 150 fs/s)
- 22 atoms in ALPB water: 7.5–8 ms (about 64 fs/s)
- 26 atoms in ALPB water: 13 ms (about 37 fs/s)

**ALPB water costs 1.6–1.8x at 15–30 atoms** (15 atoms 1.8 → 3.2 ms, 30 atoms 7.8 → 12.9 ms). It costs almost nothing at about 50 atoms (29 → 30 ms).

What the speed table means:
- **The browser engine is about 2.3–4x slower than native tblite** at the same size: 2.3–3.6x in the clean run, 3.2–4.0x on the verifier's re-run.
  - About 20 atoms or fewer runs at 30+ steps/s, which looks smooth.
  - 24–48 atoms is usable but slow.
  - Around 100 atoms plays about 1 fs per second.
- **The browser numbers are optimistic for reactive events.** The occjs loop made 20 small random displacements (0.005 bohr). The tblite loop ran real 600 K MD. Near bond breaking the SCF needs more cycles, so real reactive steps cost more. The occjs timings ran in Node's V8, which is Chrome's engine but not a Chrome worker. Firefox (SpiderMonkey) and Safari (JavaScriptCore) are unmeasured.
- **axtb vs tblite needs a fair comparison.** Within the contended run, axtb was 1.9–3.3x faster (6.5 vs 12.2, 20.9 vs 67, 43.5 vs 145 ms). Against clean-run tblite it was only 1.3–1.6x faster (6.5 vs 10.2, 20.9 vs 28.0). The true gap lies somewhere in that range.
- **ML potentials carry a fixed overhead of about 13–18 ms** even for tiny systems, so on a CPU they only overtake xTB above roughly 50 atoms. AIMNet2 (13–55 ms over 6–83 atoms) costs about the same as xTB. **OrbMol** was 10–40x slower than GFN2 and is not real-time on a CPU. UMA, another OMol25 model, was not tested because its weights are gated. One expert says UMA costs roughly the same as g-xTB on a CPU ([Computational Chemistry Highlights](http://www.compchemhighlights.org/2025/06/g-xtb-general-purpose-extended-tight.html)), so do not extend OrbMol's slowness to the whole OMol25 class.
- **Threads barely help small molecules.**
  - Native tblite gained at most 1.3x.
  - occjs WASM threads gain about 1.2x according to [xtb-wasm](https://registry.npmjs.org/xtb-wasm).
  - Running several simulations at once with default OpenMP threads on 4 vCPUs slowed each step about 100x. **Pin one thread per simulation.**

### 2b. Robustness: SCF convergence is what breaks

| Case (tblite GFN2) | At the default electronic temperature (300 K) | Fix |
|---|---|---|
| Ethyl acetate + OH⁻, gas phase, 16 atoms | 4–6 of 30 steps failed to converge, 101–162 ms/step | Electronic temperature 3000 K: 0/30 failures, 3.1–5.6 ms/step. **Or** ALPB water: 0/30 failures, 3.7 ms/step |
| Steered SN2 (Cl⁻ + CH₃Br, spring) | Crashed with SCF non-convergence | Completed at electronic temperature 3000 K |

**Smearing changes results, not just the displayed energy.**
- For ordinary molecules the energy shift is tiny: caffeine moved 0.04 kcal/mol between electronic temperatures of 300 K and 3000 K.
- For small-gap encounter complexes it is large: the OH⁻ complex moved 9.5 kcal/mol.
- Fractional occupations also change the **forces**, and can make bond breaking easier. The steered SN2 and spring-pull runs depended on 3000 K smearing.

Any trajectory run with smearing is therefore biased, and should use the lowest electronic temperature that converges (section 5.3).

### 2c. Collision tests: what reacted on its own and what needed steering

All temperatures in this table are the temperature of the atoms unless stated as "electronic temperature".

| Test (cosmetic relevance) | Unsteered result | Steered or biased result | Notes |
|---|---|---|---|
| **CH₃S⁻ + methyl acrylate** (thiol–acrylate sensitisation; cysteine-reactivity proxy as in [OECD TG 442C](https://www.oecd.org/en/publications/2023/07/test-no-442c-in-chemico-skin-sensitisation_g1g507cd.html)) | **Reacted 7 of 7 runs.** S–Cβ bond formed within 150–205 fs in gas phase, ALPB water, and ALPB plus 3 explicit waters. Start distance 4 Å | Not needed | **False positive in water.** Real apparent ΔG‡ ≈ 19–22 kcal/mol (from GSH + acrylamides). Literature blames delocalisation error for low computed barriers ([review](https://wires.onlinelibrary.wiley.com/doi/full/10.1002/wcms.1636)). In the gas phase, barrierless addition agrees with DFT |
| **CH₃• + CH₃•** (radical termination) | Singlet surface: C–C bond in ~20 fs. Triplet: no bond | – | Correct. Products very hot (instantaneous ~4,560 K) because there is no heat bath. The singlet used restricted GFN2 with smearing, and the triplet needs open-shell support |
| **CH₃• + O₂** (first step of autoxidation, L• + O₂) | Doublet surface: C–O bond in 10–30 fs. Quartet: fragments separated | – | Correct. Only ~1/3 of real encounters are on the doublet surface (spin statistics; estimate) |
| **OH⁻ + methyl acetate** (saponification proxy) | Gas phase: OH⁻ **took a proton** from the acetyl CH₃ at 130 fs (wrong channel for solution, but matches gas-phase literature). ALPB, bare OH⁻: carbonyl addition in 2/3 runs within 230–285 fs. ALPB + 3 explicit waters on OH⁻: 0/3 added in 2 ps. Methoxide never left within 1 ps | Full saponification **needs steering** | Bare OH⁻ in ALPB is a false positive: implicit water under-penalises hydroxide desolvation. 3 seeds per condition, so this is an illustration, not statistics |
| **Cl⁻ + CH₃Br**, head-on SN2 | 0/12 shots (5–50 kcal/mol) and 0/4 shots (0.5–30 kcal/mol) reacted. The ion bounced off or rattled in the ion–dipole complex | Spring pull (69 kcal/mol/Å², electronic temperature 3000 K): reacted in ~100–150 fs. Constant pull 11.5 kcal/mol/Å at 300 K: Walden inversion at 366 fs, **1.9 s wall time native** (~5 s in browser; estimate). Pulls of 2.3 and 5.8 kcal/mol/Å did nothing in 1 ps | See SN2 caveats below |
| **Cl⁻ + CH₃Cl** | Formed the complex and rattled at 3.1–5.3 Å for 1.5 ps. No substitution | – | Overall barrier +2.7 to +3.1 kcal/mol above reactants (W1/W2 reference, [source](https://arxiv.org/abs/physics/0011029)). GFN2 scan gives about +0.5 (too low) |
| **Butadiene + ethylene** (Diels–Alder) | Never reacted at 300 K (1 ps), when heated without a box (fragments flew apart), or at 800–1600 K in a 4 Å confining sphere (3 ps) | Steering both forming C–C bonds (30–100 kcal/mol/Å²) gave cyclohexene in 0.7–1.2 ps | GFN2 barrier far too low (section 2d). The failures came from orientation and conformer (s-cis) requirements |

**SN2 caveats.**
- The Cl⁻ + CH₃Br shots are few, perfectly collinear, and use a CH₃Br with no vibrational energy.
- The quoted collision energies are lab-frame. The centre-of-mass energy is about 73% of them (estimate from the masses).
- For Cl⁻ + CH₃Br the gas-phase barrier is near or below the reactant energy (typical for gas-phase SN2; not re-checked for this pair). The failures therefore reflect collision dynamics, such as trapping in the ion–dipole complex and poor energy transfer, more than a thermal barrier.
- For Cl⁻ + CH₃Cl there is a small real barrier (+2.7 to +3.1 kcal/mol), and GFN2 underestimates it (+0.5).

**The conclusion still stands: a playground needs steering as a core feature, not an add-on.**

### 2d. Accuracy: GFN2-xTB energies are qualitative

| Quantity | GFN2-xTB | Reference | Comparison |
|---|---|---|---|
| Diels–Alder barrier | 6.5 kcal/mol (maximum of a relaxed synchronous scan, electronic ΔE‡) | ΔH‡ ≈ 25.8 (Arrhenius Ea 27.5; [source](https://www2.chem.wisc.edu/~nbo7/DIELS.HTM)) | Too low by ~19 kcal/mol or more. A synchronous scan is an upper bound on GFN2's own barrier, so the true GFN2 barrier may be lower still |
| Diels–Alder reaction energy | −67.4 | Textbook ΔH ≈ −39.5 (not ZPE-corrected, not re-verified) | Correcting for ZPE would make the electronic reference a few kcal/mol more negative (estimate). GFN2 is still roughly 20 kcal/mol or more too exothermic |
| Ethylene + H₂ | −51.7 | Textbook ΔH −32.6. With ΔZPE ≈ +9 kcal/mol (estimate from standard tabulated ZPEs), the electronic reference is about −41 to −42 | GFN2 about **10 kcal/mol** too exothermic (estimate) |
| Cyclohexene + H₂ | −45.6 | Textbook ΔH −28.3, similar ZPE correction | GFN2 roughly 8–9 kcal/mol too exothermic (estimate) |

Published barrier errors for GFN2-xTB:
- GMTKN55 barrier WTMAD-2 13.9 ([Rowan](https://benchmarks.rowansci.com/methods/gfn2-xtb)).
- mGSM barrier MAD 8.2 kcal/mol ([review](https://wires.onlinelibrary.wiley.com/doi/full/10.1002/wcms.1493)).

**GFN2-xTB pictures are qualitatively useful. Its numbers are not reliable enough to show as fact.**

### 2e. Bond homolysis needs explicit spin

We stretched ethane's C–C bond to 6 Å. Every closed-shell (singlet) xTB and AIMNet2 run overshot its own radical limit:

| Method | Energy at 6 Å (kcal/mol) | Its own radical limit (kcal/mol) |
|---|---|---|
| GFN2 | 145 | 132.5 |
| g-xTB | 180 | 97.6 |
| AIMNet2 variants | 212–215 | – |

Two exceptions:
- **ANI-1xnr** gave a smooth plateau at 105.6 kcal/mol.
- **ANI-2x** rose to 174 kcal/mol by 2.3 Å and reached 283 at 6 Å, with a non-monotonic curve, so it is unusable for this.

Spin-polarised GFN2 brings GFN2's own radical limit down from 132.5 to 114.8 kcal/mol. **Radical chemistry needs explicit spin settings.**

---

## 3. Options compared

The barrier accuracy column uses "GMTKN55 barrier WTMAD-2" from [Rowan's benchmarks](https://benchmarks.rowansci.com/methods/gfn2-xtb), where lower is better. The high-level DFT reference ωB97M-D3BJ scores 2.38 there.

| Method | Reactive? | Speed (measured, 1 CPU thread, 24 atoms) | Runs in browser? | Licence | Accuracy for barriers |
|---|---|---|---|---|---|
| **GFN2-xTB** (tblite, axtb, xtb; occjs in browser) | **Yes.** Charge, unpaired electrons, optional spin polarisation, ALPB/GBSA water (native/axtb), elements H–Rn | 6.5 ms (axtb, contended), 10.2 ms (tblite, clean), 37 ms (occjs WASM) | **Yes, two routes** (Phase 0 picks one): [@peterspackman/occjs](https://registry.npmjs.org/@peterspackman/occjs) (gas phase only, no documented smearing, open-shell "out of scope for v1" per OCC's README despite a `numUnpairedElectrons` setter) or axtb compiled to WASM as in chemsim (single-threaded; electronic temperature, retry ladder, ALPB) | tblite/axtb LGPL-3.0+. occjs GPL-3.0+ **or** LGPL-3.0+ (choose LGPL). xtb-wasm wrapper GPL-3.0+ (avoid) | Qualitative. Barrier WTMAD-2 13.9; mGSM barrier MAD 8.2 kcal/mol; cyclisation MAE 11.2. Our Diels–Alder: 6.5 vs ΔH‡ ≈ 25.8 |
| GFN1-xTB | Yes | 14.8 ms clean (1.2–1.7x GFN2) | No (needs tblite, which cannot reach WASM per the xtb-wasm README) | LGPL | No advantage over GFN2 here |
| **g-xTB 2.0.1** | Yes; charge and spin; Z = 1–103 | 22 ms (axtb): 2.5–4.7x GFN2 in axtb, 1.1–3x in tblite | Not yet. Possible via axtb 0.2.x in WASM (unproven; chemsim pins axtb 0.1.2 without g-xTB) | axtb 0.2.x: LGPL-3.0+ with the g-xTB authors' permission (verify NOTICE text). Upstream g-xtb GPL-3.0 | Better in general: GMTKN55 WTMAD-2 9.3 vs 25.0 for GFN2 in the [preprint](https://chemrxiv.org/doi/10.26434/chemrxiv-2025-bjxvt). Rowan lists GFN2 at 18.94, so "about half the error" is approximate. Still a "preliminary" release. **Several SCF solutions at stretched bonds**: a warm-started run can follow a wrong one by up to 0.30 Eh (~190 kcal/mol). Closed-shell homolysis overshoot is worse than GFN2's |
| **DFTB3** (Sparrow, DFTB+) | Yes | 9.0 ms (noisy) | No WASM found | Sparrow BSD-3; DFTB+ LGPL; 3ob parameters reportedly CC BY-SA 4.0 (unverified) | 6 kcal/mol MAE on enzyme models ([source](https://arxiv.org/pdf/2208.02289)). SCF failed cold on gas-phase OH⁻ + ester. 3ob-3-1 covers Na, K, Mg, Ca, Zn and halogens. No implicit solvent in Sparrow |
| **PM6/PM7** (Sparrow, MOPAC) | Yes | 13.8 ms (PM6, noisy) | Only [mopac7-wasm](https://registry.npmjs.org/mopac7-wasm) (MOPAC 7: no gradients, RHF only, so unsuitable for MD) | MOPAC Apache-2.0 (since 23.2.3); Sparrow BSD-3 | Barrier MAE ~11–12 kcal/mol ([PeerJ](https://peerj.com/articles/1994)). Converged where DFTB failed |
| **ReaxFF** | Yes, but only within the chemistry its parameter set was fitted to (combustion CHO, CHON-2019, HCONSB...) | Not measured (estimate: well under 1 ms/step for 10–100 atoms) | Yes: [lammps.js](https://registry.npmjs.org/lammps.js) atomify builds; an unvalidated JS ReaxFF ([aryaghan-mutum](https://aryaghan-mutum.github.io/MolecularDynamics/docs)) | LAMMPS GPL-2.0 (the wrapper's MIT label does not cover the binary) | Transfers poorly between chemistries; charge-equilibration problems; unreliable for ionic or solution organic chemistry such as ester hydrolysis |
| **ANI-1xnr** (ML) | Yes, for neutral C/H/N/O; no charge or spin input | 32 ms (overhead-dominated, noisy) | No ready path (ONNX export failed); a hand port is feasible (simple MLPs) | MIT | Trained at GGA level, so barriers are probably too low. Authors: "not intended for in vacuo reactive chemistry". 5.2 Å cutoff, so molecules further apart feel no attraction |
| **AIMNet2-rxn / -NSE** (ML) | rxn: neutral H/C/N/O only. NSE: any charge and spin; no Na or K | ~22 ms; 13–55 ms over 6–83 atoms (**about xTB cost**) | No path found | MIT | rxn: 2.9 kcal/mol MAE on cyclisations vs 11.2 for GFN2 ([arXiv](https://arxiv.org/abs/2507.10400)). **NSE: barrier WTMAD-2 16.58, worse than GFN2's 13.92.** A quoted 1.85 kcal/mol MAD could not be verified |
| **UMA / eSEN / OrbMol / MACE-OMol25** (OMol25 models) | Partly (training set includes reactive structures); charge and spin | OrbMol 247 ms. UMA untested on CPU (gated); one expert says roughly g-xTB cost | No | UMA: gated FAIR Chemistry License. OrbMol: Apache-2.0. MACE-OMol25: licence not checked | Best of the cheap options: barrier WTMAD-2 UMA-S 2.77, OrbMol 3.16. Errors grow several-fold away from the reaction path ([arXiv](https://arxiv.org/abs/2609.29105)) |
| **mlip.js + uPET** ([@peterspackman/mlip.js](https://registry.npmjs.org/@peterspackman/mlip.js)) | Not validated for reactions; **no charge or spin input**, so no ions | Not measured; README says ~2x slower than native, single-threaded | **Yes**: CPU WASM; a WebGPU build is exported, but the README says it makes no use of GPU acceleration (unverified) | BSD-3 (code and weights) | Unknown for reactions. The only browser ML potential found |
| **DPA4_rxn26** ([arXiv](https://arxiv.org/abs/2609.29105)) | Unimolecular, neutral singlet H/C/N/O only | Not measured | No | Unknown | 0.3–0.6 kcal/mol vs its own DFT, but **out of scope for collisions** |
| **MACE-OFF23/24** | No: neutral closed-shell molecules near equilibrium, short-range | Not measured | No | ASL (academic, non-commercial) | Not a reaction engine |
| **Egret-1 / 1t** | No / partly (1t adds transition states) | Not measured | No | MIT | Barrier WTMAD-2 16.87 / 13.41 |
| **UFF** (Chirally today) | **No**: fixed bonds, like Avogadro's default force fields | Sub-ms (TypeScript) | Yes (already shipped) | Yours | None |
| IM-UFF variant ([Jaillet 2017](https://team.inria.fr/nano-d/files/2015/04/jaillet2017im-uff.pdf)) | Looks reactive (weighted bonds re-perceived every step), but has no real barriers | UFF-like | Portable into your TS UFF | Method from a paper | None; a "valence sketch" only |
| GFN-FF | No (topology fixed at start) | – | – | – | – |

**Bottom line.**
- **GFN2-xTB is the only engine that is reactive with no setup, cheap enough for live use, covers every element a formulator uses (Na, K, Si, S, Cl...), and runs in a browser today.**
- **g-xTB** is the accuracy upgrade for **path refinement (NEB)**. For live MD it should be opt-in, because of its SCF-solution jumps and higher cost.
- **OMol25 models** (OrbMol, possibly UMA) are the realistic "refine this path" engines on the server. AIMNet2-rxn helps only for neutral C/H/N/O systems.

---

## 4. Prior art worth borrowing from

| Project | What it is | What to borrow | Licence |
|---|---|---|---|
| **[neoden/chemsim](https://github.com/neoden/chemsim)** | Static browser app running GFN2-xTB (axtb compiled to wasm32-wasip1) in one Web Worker; no COOP/COEP. Two-molecule scenes, spring "hand", thermostat and wall, about 50 tested pairs, BH₃ + NH₃ test, editor up to 100 atoms | The whole architecture: a worker that drops stale requests; DOM-free `md.js`; a curated experiments list with expected products; its **LGPL compliance checklist**; its six WASI shims (axtb needs them because it calls `std::time::Instant`). **Try it before building anything.** It is the cheapest way to see whether this experience is what you want, and its speed-check page measures axtb-WASM on your machines | App MIT; axtb LGPL (pinned 0.1.2) |
| **[axtb](https://pypi.org/pypi/axtb/json)** | Rust GFN2-xTB / g-xTB / GFN-FF; no Fortran or BLAS | SCF restart, SCF retry ladder (electronic temperature, max iterations), Wiberg bond orders, ALPB/GBSA. Very new (first release 7 Nov 2026). Native wheels need an x86-64-v3 (AVX2) CPU | LGPL-3.0+ (0.2.x, all crates) |
| **[SCINE Heron + Sparrow](https://arxiv.org/abs/2406.09541)** | Desktop real-time QM with mouse or haptic pulling; **continuous optimisation, not collision dynamics** | **Mediator/surrogate loop** ([Vaucher et al.](https://arxiv.org/abs/1510.06384)): QC runs flat out in the background while a 60 Hz loop moves atoms on a quadratic model, so the view never stutters. Also a live energy graph, per-atom force arrows, and one-click hand-off to a TS/path search | BSD-3 |
| **[SCINE teaching demos](https://arxiv.org/abs/2011.03256)** | Laptop scenarios: SN2 works with total charge −1 and is "almost impossible" when set neutral; Br⁺ + aniline σ-complexes | Lesson: **charge settings dominate outcomes**, so put charge on the toolbar. Scenario-based teaching | BSD-3 |
| **[InteraChem](https://www.osti.gov/pages/servlets/purl/1873512)** | VR/desktop reactive MD with GFN2-xTB as default "because it is faster" | Strong Bussi thermostat (50 fs) to soak up user-added energy; spherical reflecting wall; spring pull with adjustable stiffness; bonds from Mayer bond orders rounded to half-integers; "atom happiness" cue (ΔN = N_ideal − ΣBO; <0.15 happy, 0.15–0.30 neutral, >0.30 angry) | Free download, licence not stated (ideas only) |
| **Narupa iMD-VR studies** ([1](https://arxiv.org/abs/1902.01827), [2](https://doi.org/10.1126/sciadv.aat2731)) | Students discovered OH + propyne channels with PM6, 5 minutes each | Gaussian or spring pull with a **hard force cap**; mass-weighted centre-of-mass force to throw a whole molecule; **velocity reset on release** (Maxwell–Boltzmann at 0.5×T) | GPL (ideas only) |
| **[NanoVer](https://irl2.github.io/nanover-docs/index.html)** (Narupa successor) | Python iMD server plus XR clients; plugs into any ASE calculator (so tblite) | Message shapes (frame / state / command); `ImdCalculator` for user forces. The browser-lens verifier found **MessagePack over WebSocket** in both the docs' base-protocol page and the 0.1.3039 wheel source (port 38801, 30 Hz frames, native wss). One other docs read reported gRPC. Confirm before writing a client | MIT |
| **[Ab initio nanoreactor](https://www.osti.gov/servlets/purl/1293892)** / [AFIR](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/67240/Maeda_ChemRec_MS_6427.pdf) | Batch reaction discovery: 2000 K Langevin dynamics, a sphere with a periodic "piston"; AFIR pushes fragments together | "Squeeze" and "push A into B" buttons. Not real-time (41,700–132,400 CPU/GPU hours per published run) | Methods |
| **[SAMSON IM-UFF](https://documentation.samson-connect.net/tutorials/uff/im-uff/)** | UFF with weighted bonds and atom types, so bonds form and break smoothly | Optional no-QM "sketch" fallback using your existing TS UFF. Label it "valence building, not prediction" | Free non-commercial (port the published method, not the code) |
| **[Avogadro AutoOpt](https://avogadro.cc/docs/tools/autoopt-tool.html)** | The feature you referenced: continuous minimisation "until dE=0 or Stop" while you drag. Default force fields are non-reactive. Since 2.0 it has an external energy-model protocol (xtb, aimnet2) and a simple MD mode | A "Relax" mode with the same feel. Undocumented: whether it redraws bonds when used with xtb | Open source (BSD-3 reported; not re-verified) |
| **[Molecular Workbench](https://ccl.northwestern.edu/2006/xie2006.pdf)** / [PhET Reactions & Rates](https://phet.colorado.edu/en/simulations/reactions-and-rates) | Rule-based teaching reactions (energy thresholds, Ea plus approach angle) | UI ideas only: a potential-energy diagram synchronised with the particles; heat and cool controls | Next-Gen MW BSD/MIT/Apache; PhET CC BY-NC / GPL |
| **[ChemTube3D](https://www.chemtube3d.com/guides/ChemTube3DGuide.pdf)** / **[webORA](https://webora.chem.byu.edu/)** | Precomputed IRC or DFT trajectories animated in JSmol with 3D curly arrows | Mechanism-playback UI: curly arrows synchronised to bond changes, transition-state frame highlighted | Free to view; content reuse terms not checked (UI ideas only) |
| **[FlowER](https://arxiv.org/abs/2502.12979)** / **[React-OT](https://arxiv.org/abs/2404.13430)** | ML arrow-pushing (mass and electron conserving) / ML transition-state generator (0.4 s) | FlowER could cross-check your arrow engine. React-OT is limited to ≤7 heavy atoms of C/N/O and needs the product as input, so it **cannot predict collisions**. Low priority | Code licences not checked |
| **Tako / Atomli** ([licence](https://atom.li/docs/reference/license/)) | Browser g-xTB/GFN2/MLIP workspace with MD and NEB | Benchmark or reference only; PolyForm Strict forbids reuse | No derivatives |

Recurring lessons across all of these:
- Every real-time reactive tool runs semi-empirical QM (or GPU Hartree–Fock), never DFT, on a CPU.
- Bonds are re-perceived from geometry or bond orders every frame.
- Charge and solvent dominate outcomes.
- MD modes need strong damping, force caps, walls and velocity resets to stay controllable.

---

## 5. Recommended design: the "Reaction Playground"

### 5.1 Engines

| Role | Engine | Why |
|---|---|---|
| Live dynamics (default) | **GFN2-xTB** (in browser: occjs or axtb-WASM, chosen in Phase 0; on server: tblite, then axtb) | Reactive with no setup, covers all relevant elements, measured fast enough for 10–50 atoms |
| Live dynamics, opt-in (server) | **g-xTB** via axtb | Lower general error. But it is 2.5–4.7x slower than GFN2 in axtb, it can jump to a wrong SCF solution at stretched bonds (up to 0.30 Eh, ~190 kcal/mol), and its closed-shell homolysis overshoot is worse than GFN2's. Off by default, with a warning |
| "Refine this path" (on demand, server) | **g-xTB NEB** (primary). **OrbMol** (Apache-2.0) as the higher-level check: about 247 ms per gradient × ~10 images × 100–300 iterations ≈ **4–12 min for 24 atoms** (estimate). UMA if its gated licence is acceptable (CPU speed untested). **AIMNet2-rxn** only for neutral C/H/N/O; of our presets that is only the Diels–Alder | Better barriers. AIMNet2 costs about the same as xTB, but its coverage is narrow. AIMNet2-NSE is **not** recommended for barriers (barrier WTMAD-2 16.58, worse than GFN2) |
| Embedding, spectators, no-QM fallback | Your existing **TS UFF + L-BFGS** (optionally an IM-UFF sketch mode) | Already built; instant |
| Pre-relax before a run | UFF embed, then a short **xTB relaxation of each fragment** | Leftover UFF strain would otherwise heat the system at t = 0 |

Not for the reactive path:
- ANI-2x: energy rises to 174 kcal/mol by 2.3 Å when stretching ethane (283 at 6 Å).
- MACE-OFF, Egret-1, GFN-FF, ReaxFF.
- DPA4_rxn26: unimolecular only.
- mlip.js/uPET: no charge or spin, and unvalidated for reactions. Revisit later for neutral systems only.

### 5.2 Where it runs

```
Chirally (browser)
 ├─ 2D editor ── arrow-pushing engine ── 3D embed (UFF/L-BFGS in chem3d.worker.ts, unchanged)
 ├─ Playground UI (main thread, requestAnimationFrame)
 │    renders interpolated frames, handles drag/launch, energy plot
 ├─ Simulation core (TypeScript, written once): integrator, thermostat,
 │    wall, restraints, user forces, bond perception, product detection
 └─ Engine interface: energyAndGradient(positions) -> {E, gradient, bond orders, SCF info}
        ├── LocalEngine: NEW dedicated Web Worker, spawned lazily
        │      GFN2-xTB WASM (occjs or axtb-WASM, Phase 0 decision)
        └── RemoteEngine: wss://<your-host>/engine  (energy+gradient RPC)
               Python worker on Proxmox: ASE + tblite (then axtb),
               1 thread per session, SCF warm-start kept server-side,
               ALPB, electronic temperature ladder, spin, g-xTB, NEB jobs
```

**One simulation core, two engines.** Both engines answer the same question: *here are the positions, return energy, gradient and bond orders*. The integrator, thermostat, restraints and bond perception live in TypeScript and are written once.
- **v1 RemoteEngine is an energy+gradient RPC.** It is not a server-side MD stream. The server keeps the previous SCF density for warm starts.
- **Latency.** A LAN round trip of about 1 ms (estimate) is small next to the step cost. Over a WAN, tens of milliseconds (estimate) would add directly to every step. So the RemoteEngine is intended for LAN use (Risk 12).
- **NanoVer-style streaming** (server runs the MD, browser receives frames) stays optional for later, for example for long server-side jobs.
- **Capacity.** At one thread per session, a 4-vCPU box serves about 4 concurrent sessions (estimate). Beyond that, queue requests or refuse them politely.

**Dedicated engine worker.** Do **not** put the engine into `src/workers/chem3d.worker.ts`. That worker serves UFF requests with per-request timeouts and fallbacks (`src/app/panels/viewer3d.ts`). A ~25 MB WASM initialisation and ~100 MB of RAM in it would stall or time out UFF jobs. Spawn the engine worker only when the Playground opens.

**Browser engine: decide in Phase 0, from measurements.**

| Criterion | occjs (`@peterspackman/occjs`, LGPL option) | axtb compiled to WASM (chemsim route) |
|---|---|---|
| Availability | npm package; Vite-ready (pass `wasmPath`/`dataPath` explicitly) | Must be built: Rust toolchain plus six WASI shims (copy chemsim's) |
| Threading / browser risk | pthreads build with shared WebAssembly memory. Loaded in headless Chrome without COOP/COEP (measured). **Firefox and Safari untested** | Single-threaded WASI, so no shared-memory risk. Runs in chemsim |
| Speed | 5.5–88 ms for 6–48 atoms (measured in Node V8) | Unmeasured. chemsim's speed-check page measures it. A non-AVX2 native build is 27–52% slower, which hints WASM may be too (inference) |
| Electronic temperature / SCF retry | Not documented | Yes (retry ladder) |
| Implicit water (ALPB) | No (gas phase only) | In the library. **ALPB inside browser MD has not been demonstrated** |
| Open-shell (radicals) | Conflicting evidence: a `numUnpairedElectrons` setter exists and xtb-wasm says "radicals work", but OCC's README says open-shell is out of scope for v1 | Confirm in Phase 0 |
| g-xTB | No | Only with axtb 0.2.x (chemsim pins 0.1.2, which lacks it) |
| Maturity | occjs 0.9.7; energies matched native tblite to 5×10⁻⁶ Eh (measured) | axtb first published 7 Nov 2026 |
| Size | ~34 MB raw / ~9 MB gzip (wasm + data) | Unknown until built |

If occjs fails the Phase 0 tests (Firefox/Safari loading, SCF on anions, radicals), go straight to axtb-WASM, or require the server for those features.

**Self-hosted worker (optional, faster, full feature set).**
- A small Python service: ASE + tblite + websockets + msgpack. Measured footprint: 296 MB environment, ~100 MB RSS.
- Measured **2.3–4x faster than the browser**.
- It is the only path today that combines ALPB water, electronic-temperature control, unpaired electrons with spin polarisation, g-xTB (via axtb), NEB and the ML refiners.
- RPC messages are small. 50 atoms of float64 positions is about 1.2 KB (computed), and the reply is similar.
- Serve it **from the same origin as Chirally behind Caddy/nginx at `/engine` over `wss://`**. An HTTPS page cannot open `ws://` (mixed content), and same origin removes any CORS question.
- On Proxmox, to verify (the verifier could not re-check these claims):
  - The new-VM default CPU type `x86-64-v2-AES` is reported to hide AVX2, which axtb wheels need. Set the VM CPU type to `host` or `x86-64-v3`.
  - Alternatively run the worker in an LXC container, which reportedly sees the host CPU.
  - tblite has no AVX2 requirement, so start with tblite.
- Set `OMP_NUM_THREADS=1` per session.

**Fallback logic.**
- A Settings entry: *Engine: In-browser | Server URL*. On open, Chirally probes the server and silently falls back to the in-browser engine.
- On first use, run a 2-second micro-benchmark and set the atom cap from it. Measured guide for the browser: 20 atoms or fewer is smooth; 24–48 atoms is slow.
- If neither engine is fast enough (an old phone), offer **playback of preset trajectories** recorded on the server, plus the clearly labelled IM-UFF sketch mode.

### 5.3 Simulation core (shared by both engines)

- **Two modes**, as the prior art converges on:
  - **Relax**: continuous minimisation with the xTB gradient, like Avogadro AutoOpt and SCINE. Use it for pulling a nucleophile in by hand. It is more stable than MD. It can still stall on SCF failures or very hard pulls, so it uses the same force cap and SCF fallback as MD.
  - **Collide**: velocity-Verlet MD.
- **MD settings.**
  - Time step 0.5 fs, real hydrogen masses, no bond constraints.
  - Do not use xtb's own defaults (4 fs, H mass ×4, SHAKE on all bonds). They freeze bonds ([xtb docs](https://xtb-docs.readthedocs.io/en/latest/md.html)).
  - Soft spherical reflecting wall.
- **Thermostat staging, so collisions are not damped before they happen.** A Bussi/Langevin thermostat with a 50 fs time constant (InteraChem's choice) would damp a launched 10 kcal/mol relative velocity within roughly 100 fs (estimate). A thermal approach over 5 Å takes 0.6–1.4 ps, which is 44–104 s of screen time in the browser at 24 atoms. Therefore:
  - Launch in the **centre-of-mass frame with zero total momentum**, and remove centre-of-mass drift every step.
  - Run **NVE or a weak thermostat** until the first close contact or the first bond-order change. Then switch the **strong thermostat** on to soak up reaction heat (gas-phase products otherwise reach thousands of kelvin).
  - Start the molecules **about 3.5–4 Å apart**. The thiolate runs started at 4 Å.
  - **Pre-relax each fragment with xTB**, not only UFF.
- **SCF robustness defaults:**
  - **Electronic-temperature ladder:** start at the default (300 K). On failure, retry at 1000 K, then 3000 K. Drop back once the step converges. **Use the lowest electronic temperature that converges.**
  - ALPB water whenever ions are present (server, and axtb-WASM if chosen).
  - Warm-start from the previous density, with an automatic fresh restart on failure.
  - Capped SCF iterations.
  - A "freeze frame and damp" fallback if the SCF still fails.
  - These settings took the OH⁻ + ester case from 4–6/30 failures to 0/30 (measured).
  - Smearing changes forces as well as energies. So the electronic temperature is shown in the bias label, and it is kept at the default for spin comparisons (singlet vs triplet, doublet vs quartet) wherever possible.
- **Energy drift.** Warm starts with loose SCF thresholds make total energy drift, and that will be visible in the energy plot. Use tight thresholds during the NVE approach. Consider **XL-BOMD** (extended-Lagrangian Born–Oppenheimer MD) in Phase 5: it cuts SCF cycles per step and reduces drift.
- **Smooth display.** When steps are slower than the 60 Hz frame rate, interpolate positions between steps, as Luehr et al. did at under 5 MD steps/s ([JCTC 2015](https://pubs.acs.org/doi/10.1021/acs.jctc.5b00419)). SCINE's mediator (a quadratic surrogate built from the latest energy and gradient plus an approximate Hessian from your L-BFGS history) would make Relax-mode dragging smoother still. It is scheduled for **Phase 5**, not Phase 1.

### 5.4 How the user interacts

1. **Draw** two or more molecules in 2D and press *Playground*.
   - The drawing supplies total charge (formal charges) and unpaired electrons (radicals).
   - Both appear as **large, editable toolbar chips**, alongside **multiplicity**, for example "CH₃• + O₂: doublet / quartet".
   - The multiplicity chip is active only when the engine supports open-shell runs (server in Phase 2; browser only if Phase 0 confirms it). Otherwise it is greyed out with an explanation.
2. **3D embed and pre-relax.** UFF embedding, then a short xTB relaxation of each molecule. Place them 3.5–4 Å apart with an aim line.
3. **Drag to steer.**
   - Grab an atom: a spring from cursor to atom, adjustable strength, **hard force cap**.
   - Shift-drag a molecule: mass-weighted centre-of-mass force.
   - On release, reset the grabbed atoms' velocities to Maxwell–Boltzmann at 0.5×T (Narupa).
4. **Collision launcher.**
   - Choose the atom pair to aim, and the impact parameter.
   - Slider for collision energy in kcal/mol. Show both lab-frame and centre-of-mass energy, since they differ.
   - Temperature slider.
5. **Help buttons for rare events:**
   - *Push together*: an AFIR-style constant force between a chosen atom pair. Starting value from our tests: 11.5 kcal/mol/Å (0.5 eV/Å) worked for SN2; 2.3 and 5.8 kcal/mol/Å did not within 1 ps.
   - *Squeeze*: a slowly shrinking wall (a mild nanoreactor piston).
   - *Heat ramp*.
   - *Metadynamics* along a chosen distance (later phase).
6. **Arrow-driven steering**, the feature unique to Chirally:
   - The user draws curved arrows as they already do. The arrow-pushing engine works out the bonds to form and break.
   - **By default, only bonds to form are restrained**, with a soft pull. Pushing bonds apart is opt-in, because it can force homolysis or ionisation artefacts.
   - **Ramp weakly and release early.** Release each restraint once the computed bond order crosses a threshold, then **let the quantum Hamiltonian decide what actually happens**. Starting stiffness from our tests: 69 kcal/mol/Å² (3 eV/Å²) for SN2; 30–100 kcal/mol/Å² for the two Diels–Alder bonds.
   - **Record how much was forced:** the work done by restraints (∫F·dx) and the restraint energy at release.
   - **Label every outcome:**
     - **Spontaneous**: no bias at all.
     - **Assisted**: restraints released before the bond formed, with little work done.
     - **Forced**: the bond formed while a restraint was still pulling.

     Thresholds are tunable starting values. **A "match" under strong restraint is not evidence that the mechanism is right.**
   - Report **"Your arrows predicted X; the simulation produced Y [spontaneous / assisted / forced]."**
   - Examples from our runs:
     - The Diels–Alder steered with both C–C restraints gave cyclohexene in 0.7–1.2 ps. That would be labelled **forced**.
     - In an **unsteered** gas-phase run, OH⁻ took a proton from the acetyl CH₃ instead of adding to the carbonyl. That is the kind of mismatch the panel should surface. Arrow restraints pulling O onto C=O would have forced the addition, which is exactly why the label matters.
7. **Energy readout.** A live plot of potential, kinetic and total energy, instantaneous temperature, plus **work done by the user or restraints**. Label the work "energy you put in", not "barrier".
8. **Energy profile / NEB button.**
   - The reactant is the current 3D structure. The product comes from the arrow-pushing engine, or is captured from the simulation.
   - Before interpolating, build a 3D product with the **same atom order**, aligned to the reactant (Kabsch rotation plus permutation of equivalent hydrogens). Then run IDPP or geodesic interpolation and a GFN2/g-xTB NEB (server preferred; worker possible for small gas-phase systems).
   - Multistep reactions are a **chain of NEBs**. Saponification is addition, then elimination, then proton transfer.
   - **Show a barrier number only after g-xTB or OMol25 refinement, labelled with the level of theory.** A GFN2 NEB still gives a Diels–Alder barrier of about 6.5 against about 26, so with GFN2 alone show the **pathway shape only**.
   - Implicit-solvent NEB gives potential energy, not free energy. Browser NEB is gas phase only (occjs).
   - Animate it ChemTube3D-style, with curved arrows synchronised to bond-order changes.

### 5.5 Live bond detection mapped back to 2D

- Every step, take **Wiberg/Mayer bond orders** from the engine.
  - Add hysteresis (separate thresholds for drawing and erasing a bond) so bonds do not flicker.
  - Round the displayed order to half-integers and scale tube thickness by bond order.
  - Optionally add the InteraChem "happiness" halo for over- and under-valent atoms.
- On a stable change (for example held for a few hundred fs; a tunable starting value), **diff the bond-order matrix** against the start.
  - Turning fractional bond orders into a 2D structure with **formal charges** needs **xyz2mol-style perception with a total-charge constraint**. This is real work, scheduled in Phase 3.
  - Name the product, show it in 2D, and offer *"Send to canvas"*. Atom indices are preserved, so the mapping back to the drawing is direct.
- Compare the result with the arrow engine's predicted intermediate and show match or mismatch, together with the spontaneous/assisted/forced label.

### 5.6 What to show honestly

A persistent status strip:
- **Engine and level**: "GFN2-xTB (semi-empirical), in-browser" or "g-xTB on server".
- **Medium**: "Gas phase" (amber badge) or "Implicit water (ALPB)", plus "+ n explicit waters". Tooltip text:
  - Gas phase **over-reacts anions**.
  - ALPB alone under-penalises hydroxide (measured).
  - Add 3 explicit waters around OH⁻ for saponification.
- **Time scale**: "Simulated 312 fs (3×10⁻¹³ s) · playing at ~40 fs per second".
- **Bias**: "Unbiased", or "Steered (forced): 14 kcal/mol of work added". Also show "electronic temperature 3000 K" whenever smearing was raised. Mark any trajectory produced with help as **biased**.
- **Spin and charge**: always visible.

Disclaimers, one click away:
- **A reaction that happens here instantly may be slow or absent in reality** (examples: thiol–acrylate and OH⁻ + ester in implicit water).
- A reaction you would expect may never happen here on its own: an unreacted collision does not mean "no reaction".
- A reaction you see here may take hours, or years, in a real formulation.
- Barriers at this level are often off by about 8–14 kcal/mol and can be badly too low (Diels–Alder: 6.5 vs about 26).
- **Not a skin-sensitisation, safety or stability prediction. Not a substitute for OECD TG 442C or other validated tests.**
- Nuclei are classical: no tunnelling and no zero-point energy, which matters for proton transfers.
- Gas-phase products are unrealistically hot.
- Electronic smearing shifts energies and forces.

### 5.7 Cosmetic preset "experiments" (each with expected outcome and honesty notes)

| Preset | Phase / engine | Mode and medium | What the user sees | Honesty note |
|---|---|---|---|---|
| BH₃ + NH₃ | 1a, browser | Relax or unbiased collide, gas phase | Lewis adduct | chemsim's canonical test; neutral, closed-shell, low SCF risk |
| Thiolate + methyl acrylate (sensitisation / cysteine reactivity) | 1b, browser (subject to the Phase 0 SCF test); ALPB version in Phase 2 | Unbiased collide, **gas phase** in the browser | S–Cβ bond in ~0.2 ps | **Too fast: an artefact in water.** The reference ΔG‡ of 19–22 kcal/mol comes from GSH + acrylamides, which are less reactive than acrylates, so it is an upper bound for an acrylate and includes thiol ionisation. Only the thiolate reacts. Assuming cysteine pKa ≈ 8.3, the thiolate fraction is about 5% at pH 7.0 (roughly the viable epidermis, where haptenation happens) and 14% at pH 7.5 (DPRA conditions) (computed). Not a sensitisation prediction |
| Cl⁻ + CH₃Br SN2 | 1b, browser (subject to the Phase 0 SCF test) | Push-together, gas phase | Walden inversion within a few seconds | Charge must be −1 (SCINE lesson). The result is **forced**. The 366 fs time reflects the bias, not kinetics |
| CH₃• + CH₃• | 2, server (browser only if Phase 0 confirms open-shell) | Unbiased, singlet vs triplet | Instant bond vs none | Hot product without a bath |
| CH₃• + O₂ (proxy for L• + O₂, autoxidation propagation) | 2, server | Unbiased, doublet vs quartet | Peroxyl radical forms in 10–30 fs. Switch to quartet: no reaction | Spin selection decides the outcome |
| Peroxyl + bis-allylic C–H (H-abstraction) | 3–4, server | Arrow-steered, then NEB | Abstraction only with help | Real ΔG‡ ≈ 15 kcal/mol (from k_p = 62 M⁻¹s⁻¹). Tocopherol traps peroxyls far faster (3.5×10⁶ M⁻¹s⁻¹) |
| OH⁻ + methyl acetate (saponification) | 2–4, server | Gas → ALPB → ALPB + 3 H₂O, then arrow-steered and NEB chain | Gas: proton transfer. Bare OH⁻ in ALPB: too-easy addition. With 3 waters: no addition until steered | Teaches why solvent matters. Real ΔG‡ ≈ 18.8 kcal/mol. Barrier shown only after refinement |

---

## 6. Phased roadmap

Effort figures are **estimates** for one developer who knows the codebase. The research's own 1–2-week MVP estimate covered only the integrator, wall, temperature slider, pull spring and bonds. The phase sizes below are my estimates.

| Phase | What ships | Effort (estimate) | Acceptance test (suggested) |
|---|---|---|---|
| **0. Look, measure, decide** | (a) Play with [chemsim](https://github.com/neoden/chemsim) for an hour. (b) Run chemsim's speed-check page (axtb-WASM speed) in Chrome, Firefox and Safari on your machines. (c) **occjs go/no-go tests**: load in Chrome, Firefox and Safari; SCF convergence over 1 ps of each Phase 1 preset at default settings; whether `numUnpairedElectrons` > 0 gives an energy and gradient matching tblite with uhf (CH₃•, triplet O₂). (d) Check that axtb-WASM exposes electronic temperature, uhf and ALPB. (e) Run the tblite benchmark on the Proxmox box; check CPU model, core count, AVX2 visibility, VM vs LXC | 2–3 days | A written decision, occjs or axtb-WASM, backed by a filled-in table of ms/step at 16/24/48 atoms, SCF failure counts and browser coverage |
| **1a. Engine and Relax** | `Engine` interface; LocalEngine in a **new, lazily spawned worker**; Relax mode with spring drag and force cap; live Mayer bonds; charge chip; BH₃ + NH₃ preset; lazy-loaded engine excluded from the service-worker precache; Licences page | 1–1.5 weeks | BH₃ + NH₃ forms the B–N bond within 10 s on your desktop in all three browsers, with 0 SCF failures and no UFF job timing out while it runs |
| **1b. Collide** | Velocity Verlet with staged thermostat, centre-of-mass launch, wall; collision launcher (lab and centre-of-mass energy); temperature slider; velocity reset on release; *Push together*; energy plot with work readout; honesty strip; thiolate + acrylate and Cl⁻ + CH₃Br presets (gas phase, if Phase 0 SCF tests pass) | 1–1.5 weeks | Thiolate + acrylate forms S–Cβ within 30 s wall time in all three browsers with 0 SCF failures over 5 runs. Cl⁻ + CH₃Br with push inverts within 30 s and is labelled "forced" |
| **2. Proxmox engine server** | Python ASE + tblite energy+gradient RPC, msgpack over wss behind Caddy at `/engine`, 1 thread per session, session cap. ALPB, electronic-temperature ladder, SCF retry. Unpaired electrons and spin polarisation, multiplicity chip, radical presets. Settings toggle with automatic fallback | 1–1.5 weeks | CH₃• + O₂ bonds on the doublet and not on the quartet in 5/5 runs. OH⁻ + methyl acetate in ALPB runs 1 ps with 0 SCF failures. Stopping the server falls back to the browser engine without losing the scene |
| **3. Arrow-driven steering and product mapping** | Arrows become forming-bond restraints (break restraints opt-in); ramp and release on bond order; work and release-energy record; spontaneous/assisted/forced labels; xyz2mol-style perception with total-charge constraint; product sent back to the 2D canvas; "predicted vs simulated" panel | 1.5–2.5 weeks | The Diels–Alder steered by arrows gives cyclohexene labelled "forced". The thiolate adduct comes back to the canvas as the correct enolate with charge −1 |
| **4. Energy profile / NEB and refine** | Same-atom-order product build with Kabsch alignment and hydrogen permutation; IDPP plus GFN2/g-xTB NEB on the server (small gas-phase systems in the worker); NEB chains for multistep reactions; pathway-shape view with GFN2; barrier numbers only after g-xTB/OrbMol refinement; explicit-water helper | 2–3 weeks | The Cl⁻ + CH₃Cl NEB reproduces the GFN2 scan shape. The Diels–Alder barrier appears only after refinement, labelled with level of theory |
| **5. Engine upgrades** | axtb-WASM, if not chosen in Phase 0 (ALPB, smearing and g-xTB in the browser). axtb + g-xTB on the server (opt-in for MD). Mediator surrogate for smooth Relax with bigger systems. XL-BOMD. Metadynamics bias. IM-UFF sketch fallback. Squeeze/AFIR auto-collide | 2–4 weeks | Feature parity without a server on at least one preset in ALPB; total-energy drift visibly reduced |

**Total (estimate): Phases 0–4 about 7–10.5 weeks; with Phase 5, about 9–14.5 weeks.** If Phase 0 shows occjs fails in Firefox or Safari, axtb-WASM work moves into Phase 1 and adds time there (size unknown until chemsim's build is reproduced).

---

## 7. Risks and open questions

| # | Risk / question | How to de-risk |
|---|---|---|
| 1 | **False negatives**: users expect collisions to react, but almost all thermal chemistry needs steering | Make steering, arrows and NEB first-class. Run unbiased presets only for barrierless cases. Show time-scale and bias labels everywhere |
| 2 | **False positives and wrong numbers**: GFN2-xTB makes some slow reactions instant (thiol–acrylate 7/7 and bare OH⁻ + ester 2/3 in ALPB). Barriers are often far too low (Diels–Alder 6.5 vs ~26). Reaction energies are too exothermic (~10 kcal/mol for ethylene hydrogenation after ZPE, estimate) | A permanent "may be slow or absent in reality" disclaimer. Barrier numbers only after g-xTB/OMol25 refinement. Build a small validation set for your target classes (ester hydrolysis, transesterification, Michael additions, lipid autoxidation) and publish the comparison in-app. **Open: which reaction classes matter most to you?** |
| 3 | **occjs may not load in Firefox or Safari** (shared WebAssembly memory without cross-origin isolation; only Chrome tested) | Phase 0 test. If it fails, use axtb-WASM (single-threaded WASI, proven by chemsim) or require the server on those browsers. **Do not enable COOP/COEP for now**, because threads gain only ~1.2–1.3x. If it is ever needed: set the headers in Caddy/nginx (no clash with `public/sw.js`, which arises only with the coi-serviceworker shim), add `crossorigin="anonymous"` to the two PubChem `<img>` tags in `src/app/panels/pubchem.ts` (lines 105 and 139; PubChem sends `Access-Control-Allow-Origin: *`, CORP on a 200 response still unverified), and use `require-corp` because Safari lacks `credentialless` |
| 4 | **The occjs browser engine lacks solvent, electronic-temperature control and confirmed open-shell support** | Phase 0 tests decide the engine. Server for these features (Phase 2). Grey out unsupported options with an explanation. Mark browser presets "gas phase" |
| 5 | **SCF failures** stall or crash the run, especially anions and fast bond breaking | Electronic-temperature ladder (lowest that converges), ALPB, warm restart with fresh-start retry, iteration cap, freeze-and-damp. Log failures per preset. Phase 0 counts failures for every Phase 1 preset |
| 6 | **Smearing biases outcomes**, not only displayed energies (the steered SN2 depended on it) | Lowest converging electronic temperature; show it in the bias label; default value for spin comparisons |
| 7 | **Our timings may not transfer** (contended 2.1 GHz sandbox; browser numbers from Node V8 with small displacements, optimistic for reactive steps; your CPU may lack AVX2 under Proxmox defaults) | Phase 0 benchmark. An in-app micro-benchmark sets the atom cap. Proxmox CPU type `host`/`x86-64-v3`, or LXC (to verify). One thread per session. **Open: CPU model, core count, VM or LXC?** |
| 8 | **Energy blow-up**: pulling pumps energy in; gas-phase products reach thousands of kelvin. **But a strong thermostat also kills launched collisions** | Staged thermostat (NVE/weak until contact, then strong), force caps, velocity reset on release, wall. Show instantaneous temperature |
| 9 | **Confirmation bias in arrow steering**: restraints can force the mechanism the user drew | Forming-bond restraints only by default; weak ramp, early release; record work and release energy; spontaneous/assisted/forced labels |
| 10 | **Solvent realism**: gas phase over-reacts anions; ALPB alone made OH⁻ addition too easy; 3 explicit waters suppressed it | Default to ALPB on the server. One-click "add n waters around ion". Keep systems at 10–60 atoms. Label the medium |
| 11 | **Spin**: the wrong multiplicity gives the wrong chemistry (O₂ quartet vs doublet; closed-shell homolysis overshoots, worst for g-xTB) | Derive unpaired electrons from the drawing; explicit multiplicity chip (active only on engines that support it); spin-polarised GFN2 on the server; radical presets ship with correct settings |
| 12 | **Exposing a compute endpoint** if Chirally is reachable from the internet; WAN latency adds to every RPC step | LAN-only or authenticated `/engine`; wss with a real certificate (self-signed is fragile in Safari); per-session atom and time caps; session limit (~4 on 4 vCPU, estimate). **Open: LAN-only or public?** |
| 13 | **Worker contention**: the engine's ~25 MB init and ~100 MB RAM could starve UFF jobs | Dedicated, lazily spawned engine worker; Phase 1a acceptance test checks UFF jobs still complete |
| 14 | **Licensing**: shipping WASM in the site counts as distribution | Use occjs under LGPL (not xtb-wasm, which is GPL), or axtb 0.2.x (LGPL; **verify the g-xTB NOTICE text**). Ship only the occjs browser entry (the npm package unpacks to ~70 MB including the CLI). Include notices for third-party libraries compiled into the WASM (check OCC's dependency list). Follow chemsim's pattern: separate replaceable `.wasm`, licence texts, exact source link, rebuild instructions. **Chirally's `package.json` says MIT but the repo has no LICENSE file: add one before shipping LGPL notices next to it.** Avoid GPL LAMMPS, MACE-OFF (non-commercial) and Tako code. Check the UMA licence before any use. Unchecked: MACE-OMol25, Avogadro (BSD-3 reported), ChemTube3D/webORA content terms, FlowER and React-OT code licences. Server-only use of LGPL code carries no distribution duty. **Open: must the shipped bundle be strictly MIT, and is any commercial use planned?** If so, get legal advice |
| 15 | **Bundle weight**: occjs is ~34 MB raw / ~9 MB gzip; `vite.config.ts` (line 26) precaches every emitted asset | Dynamic import; exclude engine files from PRECACHE; cache lazily in `sw.js` when the Playground first opens |
| 16 | **Young dependencies** (axtb first released 7 Nov 2026; g-xTB still "preliminary" with SCF-solution jumps at stretched bonds) | Pin versions; cross-check energies against tblite (occjs agreed to 5×10⁻⁶ Eh); start the server on tblite; g-xTB opt-in for MD |
| 17 | **Protocol detail**: NanoVer's wire format (MessagePack over WebSocket per the docs and the wheel source; one docs read said gRPC) | v1 uses your own small msgpack-over-wss energy+gradient RPC, so NanoVer compatibility is optional |
| 18 | **ML speed and portability unknowns** (UMA CPU latency untested; no ONNX/WASM path for AIMNet2 or ANI; mlip.js has no charge or spin) | Keep ML server-side and on demand. Revisit a hand port of ANI-1xnr or mlip.js only if a pure-browser ML engine for neutral systems becomes a goal |
| 19 | **Roadmap optimism** (Phase 3 charge perception and Phase 4 product alignment are real work) | Per-phase acceptance tests; split Phase 1; re-estimate after Phase 0 |

---

### Measurement scripts (this container)

All paths are under `/tmp/claude-0/-home-user-Chemwrite/5d5a62f8-33b9-5dba-bf45-031ea6b93f71/scratchpad/`.

- `methods_bench/`: `bench_tb.py`, `bench_ml.py`, `bench_sparrow.py`, `sn2_scan.py`, `sn2_steer.py`, `ethane_scan.py`
- `scripts/`: `bench_occ.mjs`, `bench_tblite.py`, `sn2_collision.py`, `sn2_spring.py`
- `sim/`: logs for the hydroxide/ester (`A_*`, `A2_*`), thiolate/acrylate (`C_*`, `C2_*`), radical (`D0`, `D2`), Diels–Alder (`E_*`) and scan (`scan_gfn2.log`, `scan_gfn1.log`) runs
- `coi-test/index.html`: the Chrome load test for occjs without cross-origin isolation

Versions: tblite 0.8.0, axtb 0.2.0, scine-sparrow 5.2.0, torchani 2.15.1, aimnet 0.2.6, orb-models 0.7.0, occjs 0.9.7.

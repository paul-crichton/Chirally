# M4 MacBook results (5 Dec 2026)

These runs were made on the target machine, a MacBook Air 15" (Mac16,13). It has an Apple M4 (4 performance and 6 efficiency cores) and 24 GB of memory, runs macOS 27.2, and was on battery with Low Power Mode off. They replace the estimates in `../decision.md` section 6, and correct several collision statistics in section 2c.

## 1. Speed (`benchmark_m4.json`, tblite 0.8.0 PyPI wheel, 1 thread)

| System | Cloud Xeon (reference BLAS) | M4 | Speed-up | Live speed on M4 |
|---|---|---|---|---|
| HO⁻ + CH₃Cl, 7 atoms | 1.06 ms/step | 0.46 | 2.3× | ~1,080 fs/s |
| Butadiene + ethylene, 16 atoms | 3.07 | 1.30 | 2.4× | ~385 fs/s |
| MeS⁻ + acrylate + 5 H₂O, 32 atoms | 18.9 | 6.30 | 3.0× | ~79 fs/s |
| MeS⁻ + acrylate + 14 H₂O, 59 atoms | 68.6 | 20.1 | 3.4× | ~25 fs/s |

- **4 threads are slower** at every size below 59 atoms, and only break even at 59. Keep 1 thread per session.
- **Four concurrent runs** cost 1.5–2× more per run than a single run.
- **Guided Diels–Alder:** 3/3 rings formed, 2.6 s of wall time per 1 ps run.
- **Versus the plan:** the M4 beats its estimate of 1.7–1.9× the Xeon.

## 2. Reproducibility

The original 58-run suite was re-run on the M4 with the same seeds (`ensembles/reactions_all_m4_rerun.json`). **9 of the 49 comparable runs changed outcome.** Reactive MD is chaotic: Intel and Apple BLAS results differ in the last bits, and that grows into different trajectories. The worst case was gas-phase OH⁻ + CH₃Cl with the electronic-temperature fallback ladder: 4/4 substitution in the cloud, 0/4 on the M4. **Outcomes need ensembles, not 3–4 seeds.** The app should present collision results as a fraction of runs.

## 3. 20-seed ensembles (`ensembles/ensembles_m4.json`, GFN2-xTB, NVE, dt 0.5 fs)

| Condition | Result (n = 20) |
|---|---|
| Thiolate + methyl acrylate, placed in contact (4 Å over Cβ), gas | 9 added; 7 still bonded at the end (WBO > 0.5) |
| Same, ALPB water | 8 added; 8 bonded at the end by bond order (6 by distance) |
| Thiolate from 6 Å, 3 kcal/mol, aimed atom-to-atom | 0 |
| Thiolate from 6 Å, 3 kcal/mol, centred shot (impact parameter 0) | 2 added, 0 kept; median closest S···Cβ 4.6 Å |
| HOO• + 1,4-pentadiene, 5 Å, 3 kcal/mol | 7 abstracted within the hold criterion; 12 abstracted by 2 ps |
| Diels–Alder head-on, 30 kcal/mol | 4 first C–C; 4 rings, 2 kept |
| CH₃• + CH₃•, singlet / triplet | 20 / 0 bonded by WBO (the hot singlet bond oscillates, so only 6/20 are under 1.65 Å at the end) |
| OH⁻ + methyl acetate, ALPB, from 4 Å | 11 tetrahedral intermediates |
| OH⁻ + methyl acetate, gas, Tel 1000 K | 15 α-deprotonations, 0 additions |
| OH⁻ + CH₃Cl, ALPB, from 4 Å | 0 |
| OH⁻ + CH₃Cl, gas, Tel 1000 K | 5 SN2 (C–O formed); 3 proton transfers kept; 11 Cl⁻ leaving |

What this changes:
- The thiolate "7/7 in contact" is really about 40%.
- Missing from 6 Å is not mainly an aim effect: centring the shot gave only 2/20.
- HOO• abstraction is a stronger false positive than "1/3".
- Runs at one fixed electronic temperature needed no SCF fallbacks: 4 first-try failures across 240 runs.
- Wall time was 438 s for 240 runs on 4 processes.

## 4. DFT barriers with ORCA 6.1.1 (`orca/`)

Method: r2SCAN-3c NEB-TS (10 images, CPCM(water) for the anions), then ωB97M-V/def2-TZVP single points (RIJCOSX; same CPCM). Energies are electronic ΔE in kcal/mol relative to each reaction's optimised reactant complex. "CI" is the climbing image. For the thiolate and HOO• the TS refinement stalled on SCF convergence after the NEB converged, so the CI is used. Diels–Alder and the ester have true TSs with one imaginary mode (−457 and −161 cm⁻¹).

| Reaction | r2SCAN-3c ΔE‡ | **ωB97M-V ΔE‡** | ωB97M-V ΔE | GFN2-xTB (own path) | Experiment / reference |
|---|---|---|---|---|---|
| MeS⁻ + methyl acrylate, CPCM water | 17.4 (CI) | **16.5** | +0.8 | ~0.1 barrier, −19.7 | ΔG‡ ≈ 19–22 (GSH + acrylamides) |
| HOO• + 1,4-pentadiene (doublet, ⟨S²⟩ 0.75–0.81) | 5.3 (CI) | **15.5** | −12.0 | no barrier, ≈ −27 | ΔG‡ ≈ 13.3 (HOO• + linoleate) |
| Butadiene + ethylene | 12.9 | **20.1** | −49.0 | 5.2, −65.5 | ΔH‡ ≈ 25.8 |
| OH⁻ + methyl acetate, CPCM water | 1.95 | **3.1** | −7.6 | ~no barrier | ΔG‡ ≈ 18.8 |

GFN2-xTB single points at the DFT geometries (`orca/gfn2sp.py`; ALPB for the anions):

| Reaction | Barrier geometry | Product |
|---|---|---|
| Thiolate | +14.5 | −12.6 |
| HOO• | −13.5 | −27.4 |
| Diels–Alder | +7.4 | −68.1 |
| Ester | −3.3 | −24.9 |

Conclusions:
1. **GFN2-xTB's false positives are confirmed.** Its thiolate, HOO• and Diels–Alder barriers are 10–16 kcal/mol below ωB97M-V. Its products are 13–25 kcal/mol too stable. The thiolate adduct is thermoneutral at DFT but −20 in GFN2, which is why gas-phase adducts look stable in GFN2 yet partly fall apart.
2. **Hybrid DFT lands near experiment** for thiolate, HOO• and Diels–Alder. This is electronic ΔE from a complex, so it lacks thermal, entropic and tunnelling corrections. The cheap meta-GGA (r2SCAN-3c) is not enough for H-abstraction (5.3 vs 15.5).
3. **The ester case is an implicit-solvent failure, not only a GFN2 failure.** Even ωB97M-V with CPCM gives a ~3 kcal/mol barrier for OH⁻ addition. Continuum water does not capture hydroxide desolvation. The saponification preset must use explicit waters around OH⁻, which is what the research's 3-water runs suppressed. The "add n waters" helper stays in Phase 3.
4. **Cost on this Mac:** each NEB-TS took 24–65 min at r2SCAN-3c with 4 MPI ranks, and each ωB97M-V/def2-TZVP point took about 1–3 min with 8 ranks. Refinement on the Mac is practical as a background job, not live.

## How ORCA was run on this Mac

The ORCA arm64 build needs Open MPI 4.x. macOS strips `DYLD_LIBRARY_PATH` when ORCA starts `mpirun`, so parallel runs fail with `Library not loaded: libmpi.40.dylib`. Put `orca/mpirun` (a wrapper) first on `PATH` and set `OMPI_ENV` to the conda env that holds Open MPI. Serial runs need nothing extra.

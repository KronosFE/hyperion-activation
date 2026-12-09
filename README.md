# HYPERION Breeder — Activation & Shutdown-Dose (OpenMC R2S)
### Kronos Fusion Energy · design-spec low-activation alloy · package for ACTINV cross-check

A complete, reproducible activation / waste-class / shutdown-dose analysis of the **HYPERION**
compact spherical-tokamak breeder plasma-facing and blanket structure, at the **qualified
low-activation design alloy**, for independent cross-check by **ACTINV** (AvilaLabs). Clean physics
only: material composition + neutron flux + activation inventory + waste class + shutdown dose.

---

## 1. Design point (Tier-2 freeze)

| Quantity | Value |
|---|---|
| Machine | HYPERION spherical-tokamak breeder (D–T), δ = −0.30 |
| Fusion power P_fus | 85.04 MW |
| Neutron source rate S_n | 3.017 × 10¹⁹ n/s (14.06 MeV) |
| Neutron wall loading | 1.885 MW/m² |
| First-wall scalar flux φ_FW | 2.72 × 10¹⁴ n/cm²/s (this model) |
| Exposure | 2 full-power-years |
| Cooling times | shutdown · 1 d · 1 wk · 1 mo · 1 yr · 10 · 100 · 1000 yr |

## 2. Materials — the qualified low-activation alloy (per element, per component)

A single **Cr–Ti–V–W** refractory high-entropy backbone, deliberately **tantalum-, rhenium-,
copper- and molybdenum-free** (Kronos design study, DOI 10.5281/zenodo.24546866). Compositions are
atomic fractions of the SQS cell:

| Component | Alloy | Cr | Ti | V | W | density |
|---|---|---|---|---|---|---|
| First wall | Cr₁Ti₇V₄W₄ (Ti-rich, ductile) | 6.25 | 43.75 | 25.0 | 25.0 at% | 7.70 g/cm³ |
| Blanket structure | Cr₁Ti₇V₄W₄ | 6.25 | 43.75 | 25.0 | 25.0 at% | 7.70 g/cm³ |
| Divertor | Cr₂Ti₄V₄W₆ (W-rich) | 12.5 | 25.0 | 25.0 | 37.5 at% | 9.50 g/cm³ |

**Impurity control (procurement spec, weight-ppm ceilings):** Nb ≤ 5 · Mo ≤ 50 · Co ≤ 10 ·
Ni ≤ 100 · Cu ≤ 10 · Ag ≤ 5 · Zr ≤ 10 · **N ≤ 50** (nitrogen). These are achievable
reduced-activation feedstock limits; the waste class below is stated **conditional on meeting this
impurity spec** — a normal QA / procurement requirement.

## 3. Method (R2S)

OpenMC fixed-source **transport** of a 1-D multi-region slab (first wall 0–2 cm, blanket 2–30 cm,
divertor), 14.06 MeV surface source, 100 batches × 2×10⁵ particles → per-region energy-binned flux
(300-group). Each region is **depleted** for 2 full-power-years at its own local flux on the **full
ENDF/B-VIII.0 depletion chain**, then decayed through the cooling set. The one-group cross sections are
**collapsed from each region's own local spectrum** (the divertor, not resolved in this 1-D slab, uses
the first-wall shape); the blanket spectrum is softer than the first wall, which raises Nb-93(n,γ)→Nb-94,
so per-region collapse is used rather than a single representative spectrum. Per-component classification
uses **U.S. 10 CFR 61 §61.55** (Class A / C / GTCC) on the principal fusion nuclides
(C-14, Ni-59, Ni-63, Nb-94, Tc-99, Sr-90, Cs-137, I-129); IAEA-style residuals are tracked in the
long-lived breakout. **Honest fidelity:** this is an ENDF/B-VIII.0 OpenMC R2S, not FISPACT-II;
nitrogen is carried as a controlled impurity and its C-14 channel is resolved as a sensitivity.

## 4. Result

**Every component classifies at or below Class C at 100 yr — no greater-than-Class-C (GTCC) waste —
with roughly a six-fold margin, and this holds robustly across nitrogen 10–100 wppm.**

| Component | 100-yr Class-C index (N 10–100 wppm) | Class |
|---|---|---|
| First wall | 0.06–0.08 | **Class C** |
| Blanket front | 0.12–0.15 | **Class C** |
| Blanket mid | 0.15–0.17 | **Class C** |
| Blanket back | 0.08–0.09 | **Class C** |
| Divertor | 0.08–0.10 | **Class C** |

The blanket carries the highest index (Nb-94 built up in the softer local spectrum); the worst case,
0.17, still sits ~6× below the Class-C boundary.

The result is a **computed consequence of the copper-, molybdenum-, tantalum- and rhenium-free
composition**: the Class-C index is governed by Nb-94 (trace Nb impurity) with C-14 (trace nitrogen)
second; both sit far below the regulatory boundary. The waste class is **conditional on the stated
impurity spec**; tighter Nb (≤ 1 wppm) and N (≤ 10 wppm) increase the margin further.

**Shutdown dose (contact / self-dose estimate).** From the same inventories we derive the decay-photon
source per region per cooling time and a **contact surface dose rate** (`results/shutdown_dose.csv`).
The dose descends by ~9 orders of magnitude across the cooling set:

| Cooling time | Contact dose rate (µSv/h) | Note |
|---|---|---|
| Shutdown | ~2.5 × 10⁹ – 1.0 × 10¹⁰ | remote handling only (peak: first wall) |
| 1 yr | ~1 – 9 × 10⁷ | still remote-only |
| 10 yr | ~2 – 8 × 10⁴ | |
| 100 yr | ~19 – 37 | approaching hands-on range |
| 1000 yr | ~10 – 27 | low-level residual (Nb-94 photons) |

At shutdown the **first wall** dominates the contact dose; by 100–1000 yr the **blanket** carries the
highest residual (Nb-94 photons built up in its softer local spectrum), with the divertor lower
(tungsten self-shielding). **Honest fidelity:** these are **first-order CONTACT / self-dose
estimates, not a 3-D photon-transport dose map.** Each component is treated as a semi-infinite
homogeneous slab with a uniform volumetric decay-photon source S_v(E); the surface scalar flux is
φ_s(E) = S_v(E) / (2 µ(E)), with µ(E) the material's own total photon attenuation coefficient
(coherent + incoherent + photoelectric + pair, ENDF/B-VIII.0 photon data) supplying self-shielding;
the dose rate is H = Σ φ_s(E)·h(E) with h(E) the ICRP-116 photon fluence-to-effective-dose (AP)
coefficient (the `openmc.data.dose_coefficients` default: `data_source='icrp116'`,
`dose_quantity='effective'`). This is the standard R2S contact/self-dose approximation and **assumes an infinite
uniform source with no geometric attenuation, ducts, streaming or shine** — a bounding surface
estimate, not a room dose map. Decay-heat descends on the standard curve (see `results/`).

## 5. Files

```
README.md                     this file
actinv_problem.json           ACTINV problem definition (materials + flux + schedule + classification)
openmc_deck/                  materials.xml · geometry.xml · settings.xml · tallies.xml
results/                      statepoint.100.h5 (energy-binned flux) · egrid.npy · flux_actinv.json
                              · dep_*_N50.h5 inventories · classC_by_N.csv · designspec_results.json
                              · shutdown_dose.csv (decay-photon source + contact dose per region/cooling)
scripts/                      r2s_design_spec.py · compute_shutdown_dose.py (reproduce)
```

## 6. Reproduce / ingest

```bash
# conda create -n openmc -c conda-forge openmc   (0.16.x)
export OPENMC_CROSS_SECTIONS=/path/to/endfb-viii.0-hdf5/cross_sections.xml
export OPENMC_CHAIN=/path/to/chain_endfb80.xml
python scripts/r2s_design_spec.py         # transport + depletion + waste class
python scripts/compute_shutdown_dose.py   # decay-photon source + contact dose (reads dep_*_N50.h5)
actinv import-flux openmc results/statepoint.100.h5
actinv run actinv_problem.json
```

The transport + depletion + waste-class + shutdown-dose chain runs end-to-end on a single
workstation CPU (no cluster, no GPU); the shutdown-dose back-end is post-processing of the existing
inventories and completes in seconds.

Nuclear data: transport + depletion on **ENDF/B-VIII.0** (full HDF5 library + full depletion chain).

## 7. Related papers

This package accompanies papers in the Kronos Fusion Energy December 2026 Edition ([10.5281/zenodo.24852053](https://doi.org/10.5281/zenodo.24852053)):

| # | Paper | DOI |
|---|---|---|
| 2.28 | Neutron Streaming, Duct and Port Penetrations, and Occupational Dose Around a 14 MeV Compact Spherical-Tokamak Breeder | [10.5281/zenodo.24546835](https://doi.org/10.5281/zenodo.24546835) |
| 2.29 | Component Activation, Waste-Class Routing, and Decommissioning of a Low-Activation Compact Spherical-Tokamak Breeder: No Long-Lived Activity Above Clearance-Relevant Levels | [10.5281/zenodo.24546836](https://doi.org/10.5281/zenodo.24546836) |
| 2.36 | A Neutronics and Activation Digital Twin with Rigorous-Two-Step Shutdown-Dose Mapping for a Compact Spherical-Tokamak Breeder | [10.5281/zenodo.24546851](https://doi.org/10.5281/zenodo.24546851) |
| 2.48 | A Tantalum- and Rhenium-Free Low-Activation Alloy Family for First Wall, Divertor and Direct-Energy-Converter Electrodes: A First-Principles Formation-Energy Study (the alloy composition used here) | [10.5281/zenodo.24546866](https://doi.org/10.5281/zenodo.24546866) |
| 2.111 | An Activation-Product Catalogue of First-Wall and Structural Materials under 14 MeV Loading | [10.5281/zenodo.24613590](https://doi.org/10.5281/zenodo.24613590) |

Each of these activation papers also has its own repository under KronosFE, with its PDF, data and code package:

- [KFE-035 — Neutron Streaming, Duct & Port Penetrations, Occupational Dose](https://github.com/KronosFE/KFE-035-neutron-streaming-and-occupational-dose)
- [KFE-036 — Component Activation, Waste-Class Routing & Decommissioning](https://github.com/KronosFE/KFE-036-activation-waste-and-decommissioning)
- [KFE-043 — Neutronics & Activation Digital Twin](https://github.com/KronosFE/KFE-043-neutronics-activation-twin)
- [KFE-118 — Activation-Product Catalogue of First-Wall & Structural Materials](https://github.com/KronosFE/KFE-118-activation-product-catalogue-first-wall)

*© 2026 Kronos Fusion Energy · released for DD cross-check. Physics only — no BOM, CAD, supplier or IP.*

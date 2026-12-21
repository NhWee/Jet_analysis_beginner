# Feasibility of the E3C/E2C ratio (CMS 2011A MOD)

The goal of the project is α_s from the ratio of the projected three-point to the two-point
energy correlator, as in CMS arXiv:2402.13864. This page is **not** that extraction. No theory
prediction exists yet, and no α_s value is given. It answers one question:

> **Does the ratio E3C/E2C cancel detector effects and the response-model dependence of the
> detector correction, compared with the E2C alone?**

The question comes from [mod_unfolding_followups.md](mod_unfolding_followups.md) §3. There, the
response model was the largest uncertainty of the E2C result (half-rise ratio 0.868 ± 0.036 ±
0.111). The E2C detector correction was a factor of 2–3 at small angle.

**Short answers** (charged particles pT > 1 GeV, anti-kT R = 0.5, 4 jet-pT bins 375–1000 GeV,
perturbative region R_L = 0.05–0.4)

| | E2C shape | **E3C/E2C** |
|---|---|---|
| detector correction, GEANT4 (SIM-reco / SIM-gen − 1, same jets) | +12 to +30% | **−1.4 to −1.9%** |
| generator dependence of the correction, model held fixed (Pythia 8 or CR off vs Pythia 6) | 2.7–4.9% | **≤ 0.3%** (consistent with 0 to ±0.1%) |
| hadronisation (hadron / parton level − 1, Pythia 8, all particles) | −20 to −23% | **+0.7 to +2.0%** |

- **The ratio's values cancel almost everything.** The response-model term falls from 2.7–4.9% to
  ≤ 0.3% in the perturbative region, and from 1.1–4.1% to 0.3–0.7% at 0.01–0.05.
- **The slope does not cancel as well.** α_s is in the slope d(E3C/E2C)/d ln R_L.
  - The detector correction tilts the ratio: the slope moves by +0.021 to +0.038, which is
    11–25% of the slope (0.15–0.21).
  - That tilt depends little on the generator: ≤ 0.005, about ≤ 3% of the slope.
  - Hadronisation moves the slope by −0.018 to +0.027 (up to 15% per bin), with errors of
    0.006–0.011.
- **The normaliser matters.** With the jet pT as normaliser (the CMS convention), the ratio's
  detector correction is −9 to −17% in the perturbative region, and its generator dependence up
  to 2–3%. With the scalar pT sum of the selected charged particles (this repository's
  convention) it is −1.4 to −1.9% and ≤ 0.3%.
- **Generator level:** the slope falls with jet pT in both generators. Within quark jets and
  within gluon jets separately it falls by 15–16% from 405 to 783 GeV. That has the direction of
  α_s running but is larger than one-loop running at μ = pT·R/2 (−8.5%). This is a qualitative
  statement only.
- **Data:** the detector-level ratio is 2.1–2.6% below Pythia 6 SIM-reco in 0.05–0.4. Bin-by-bin
  correction is enough for the ratio values. The slope needs the correction (11–25%), whose own
  model dependence is ≤ 3%.

---

## 1. Definition and sources

Sources are the arXiv TeX files (`arxiv.org/e-print/2402.13864`, v2, and
`arxiv.org/e-print/2201.07800`, v3), read on 2026-12-07.

**CMS arXiv:2402.13864** (`SMP-22-015_temp.tex`, introduction and "Analysis"):
- "A jet with n particles contributes n² entries to the E2C x_L distribution, each having a
  weight E_i E_j / E²". "The entry with j=i adds to the x_L = 0 bin."
- "Similarly, a jet contributes n³ entries to the E3C x_L distribution, with weights
  E_i E_j E_k / E³".
- x_L is "the largest angular distance among the three pair combinations of an E3C triplet",
  with ΔR = √(Δη² + Δφ²).
- The distributions "are normalized to the number of jets in the event sample".
- The particles are "All the neutral and charged particles with pT > 1 GeV". Jets are anti-kT
  R = 0.4 at 13 TeV.
- The ratio "is approximately linear in α_s ln x_L", so the measured quantity is the slope
  "Δ(E3C/E2C)/Δ log x_L" per jet-pT bin. The fit uses x_L < 0.234 ("avoids boundary effects of
  the jet clustering algorithm").
- Theory: NLO + approximate NNLL, renormalisation scale pT^jet R/2. Nonperturbative corrections
  are "in the 5–40% range for the E2C and E3C distributions … they largely cancel in the ratio,
  decreasing to the 0–3% range". The result is α_s(m_Z) = 0.1229 (+0.0040 −0.0050).

**Komiske, Moult, Thaler, Zhu arXiv:2201.07800** (same CMS 2011A data, detector level):
- ENC (their Eq. 2) is written with energy-flow operators and a factor 1/E_jet^N. It contains no
  explicit sum over particles, so the paper does not state how coincident indices are handled.
- On the ratio: "by taking the ratio to the two-point correlator, we can cancel the leading
  non-perturbative contribution and isolate a clean perturbative scaling". Also: "in the absence
  of anomalous dimensions, this ratio would be unity".
- Supplemental Material, LL section: the ratio "largely cancels the hard function H_J". All-hadron
  and charged-only ratios agree, "one piece of evidence for the non-perturbative robustness of
  these ratios". The reason given is that tracks do not change the LL anomalous dimensions, up to
  T_q(1) − T_g(1) ≪ 1.
- They did not correct for detector effects and made no detector or response-model statement
  about the ratio.

**Definition used here** (`jeteec.e3c`):
- E3C(R_L) = Σ_{i,j,k} z_i z_j z_k δ(R_L − max(ΔR_ij, ΔR_ik, ΔR_jk)), over all ordered triples
  including coincident indices (the CMS n³ entries). The E2C is the same with pairs, which is
  exactly the existing E2C of this repository.
- **Coincident terms matter for the E3C, unlike the E2C.** The (i, i, j) terms (weight
  3 z_i z_j (z_i + z_j) per pair) sit at R_L = ΔR_ij, inside the bins. Only (i, i, i) is at 0.
  `contact=False` drops them. The theory prediction must use the same convention. CMS's n³
  entries include them.
- **Normaliser:** z = pT / (Σ pT of the selected particles), as in all of this repository's E2C
  results. Dividing by the jet pT instead multiplies one jet's E2C by f² and its E3C by f³, with
  f = Σ pT / pT_jet. One jet's ratio therefore scales by f. The jet average is a reweighting,
  computed here as the "jet-pT normaliser" variant (corrected reco jet pT at reco level).
  - CMS's normaliser is the jet energy with all particles. For charged particles only, f ≈ 0.6
    fluctuates jet by jet, so the choice is not cosmetic (§4).
- **Ratio:** ⟨E3C⟩ / ⟨E2C⟩ per bin: the jet-averaged distributions, both per jet, divided. Same
  binning as the E2C: 50 log bins in 10⁻³–1, ΔR in pseudorapidity.
- **Slope:** d(E3C/E2C)/d ln R_L from a weighted linear fit over R_L = 0.05–0.4. Weights come
  from the bootstrap error per bin. The upper end is below the jet radius 0.5. CMS stops at
  0.234 with R = 0.4.

## 2. Implementation and checks

`jeteec.e3c.per_jet_histograms`:
- Jets are grouped by multiplicity, and the C(n, 3) triples are evaluated as arrays, in blocks of
  at most 5 × 10⁶ triples (about 0.5 GB).
- The E2C of the same particles comes from the same pass.
- Speed: 20k jets with n ≈ 18 in 1.5 s. The whole study (SIM gen/reco/model, Pythia 8, data)
  takes a few minutes.

Tests (`tests/test_e3c.py`, 6 tests; the full suite is 113 passed, 107 before):
- A three-particle jet computed by hand, with and without contact terms.
- Agreement with an explicit loop over ordered triples on random jets (n = 1 … 13, φ wrapped
  around π), in tight blocks.
- In-bin totals 1 − Σz³ (E3C) and 1 − Σz² (E2C). The distinct-triple total is 1 − 3Σz² + 2Σz³.
- The E2C from the same pass equals `matching.per_jet_hist`.
- The jet-pT normaliser scales the E3C by f³ and the E2C by f².

**Cross-check with the public library** (`src/crosscheck_eec_library.py`, 2026-12-07)

The library is P. Komiske's `EnergyEnergyCorrelators`, PyPI `eec` 0.2.0, the code cited by
arXiv:2201.07800. Its `EECLongestSide` was compared for N = 2 and N = 3.
- **Conventions, from its C++ source** (`EECBase.hh`, `EECLongestSide.hh`):
  - The N = 3 loop runs over i ≥ j ≥ k with symmetry factor 6 / 3 / 1. That is all ordered
    triples, contact terms included.
  - `norm=True` divides pT by the sum over the particles passed in.
  - R_L is the largest of the three distances, from columns (pT, y, φ), with φ wrapped.
  - This is exactly `jeteec.e3c` with `norm="sum_pt"`, `contact=True`. The same (pT, η, φ) were
    given to both, so the coordinate is common.
- **Samples:**
  - toy jets (n = 1–39, φ around π);
  - SIM470 file 0, GEN and reco charged;
  - data file 0, reco charged;
  - Pythia 8 all hadrons (⟨n⟩ = 33) and parton level.
  - pT > 1 GeV, up to 20000 jets each.
- **Result: identical to floating-point precision.**
  - Per jet (500 jets per sample), the largest difference is ≤ 7 × 10⁻¹⁵ of the jet's largest bin.
  - Summed histograms differ by ≤ 1.1 × 10⁻¹³ relative, in every bin, for N = 2 and N = 3.
  - The library's bin edges equal ours (checked by the script).
- **Building it:**
  - The sdist ships a C++ file generated by an old Cython, which does not compile on Python 3.13
    (`longintrepr.h`). Its `setup.py` also imports numpy before declaring it.
  - It builds after `python setup.py cython` with a current Cython, in a separate venv. The
    steps are in the script's docstring.
  - It is therefore not in `requirements.txt`, and the check is not part of `pytest`.
- **A pitfall of the library:** one `EECLongestSide` object accumulates over repeated `compute()`
  calls. A per-jet comparison needs a new object per jet. The first attempt compared running
  sums and showed large spurious differences.

**How large are the contact terms?** (20000 jets, same binning, unweighted linear slope fit; `crosscheck_eec_library.py`)

| | ratio with / without (i,i,j), R_L < 0.01 | 0.01–0.05 | 0.05–0.4 | slope 0.05–0.4 with / without |
|---|---|---|---|---|
| SIM470 GEN, charged hadrons | 0.88 / 0.08 | 1.05 / 0.54 | 1.35 / 1.02 | 0.178 / 0.222 |
| Pythia 8 parton level | 1.00 / 0.02 | 1.05 / 0.27 | 1.30 / 0.73 | 0.176 / 0.240 |

- The contact terms carry 25% (charged hadrons) to 45% (partons) of the ratio in the
  perturbative region.
- Removing them changes the slope by 25–36%. **The theory must use the same convention**
  (§7, item 4).

**Reproduction of earlier inputs:**
- The simplified detector model was rebuilt from the 27 SIM files and reproduces the documented
  calibration exactly. For pT > 16 GeV, ΔR_nn < 0.003 it gives 0.666 (SIM) vs 0.667 (model), and
  2.081 vs 2.081 fakes per jet.
- `unfold_mod.py` was not re-run.

## 3. Generator level

Samples:
- **Pythia 6 Z2:** the matched GEN jets of the 27 MOD SIM files, cross-section weighted.
- **Pythia 8.318 mod2011 preset:** 8 × 50k events nominal (seeds 220000 + 100 i) and 4 × 50k
  with colour reconnection off (seeds 320000 + 100 i).
- **Hadronisation test:** 2 × 50k events with all visible particles (seeds 420000, 420100),
  and 2 × 50k with `HadronLevel:all = off` (seeds 520000, 520100). In the latter the "particles"
  are partons after the shower (including MPI), about 12 per jet with pT > 1 GeV, against 33
  hadrons.
- Charged particles pT > 1 GeV except in the hadronisation test (all particles).
- Errors: Poisson bootstrap, 40 replicas. The tables of this page come from the first run, which
  resampled jets. The default is now resampling events; §3a shows that the errors are the same.

![generator level](../results/figures/eec_e3c_generator.png)

**E3C/E2C, region means** (pT bins 375–450 / 450–550 / 550–700 / 700–1000):

| | R_L < 0.01 | 0.01–0.05 | 0.05–0.4 |
|---|---|---|---|
| Pythia 6 (SIM gen) | 0.861 / 0.870 / 0.887 / 0.909 | 1.007 / 1.033 / 1.067 / 1.107 | 1.333 / 1.349 / 1.363 / 1.383 |
| Pythia 8 | 0.834 / 0.853 / 0.856 / 0.884 | 0.969 / 0.997 / 1.019 / 1.057 | 1.300 / 1.316 / 1.327 / 1.348 |
| Pythia 8 CR off | 0.832 / 0.856 / 0.859 / 0.879 | 0.967 / 1.001 / 1.027 / 1.057 | 1.301 / 1.320 / 1.331 / 1.347 |

The errors are ≤ 0.006.
- The ratio is about 0.85 and flat below the transition: there, free hadrons give E3C ∝ E2C.
- Above the transition it rises with R_L. Near R_L ≈ 0.5 it turns up sharply (jet boundary).

**Slope d(E3C/E2C)/d ln R_L over 0.05–0.4:**

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| Pythia 6 (SIM gen) | 0.1948 ± 0.0006 | 0.1828 ± 0.0007 | 0.1687 ± 0.0007 | 0.1505 ± 0.0012 |
| Pythia 8 | 0.2091 ± 0.0027 | 0.1963 ± 0.0018 | 0.1847 ± 0.0030 | 0.1691 ± 0.0035 |
| Pythia 8 CR off | 0.2091 ± 0.0034 | 0.1945 ± 0.0035 | 0.1843 ± 0.0039 | 0.1791 ± 0.0054 |
| Pythia 8 quark jets | 0.156 ± 0.003 | 0.148 ± 0.004 | 0.140 ± 0.004 | 0.131 ± 0.005 |
| Pythia 8 gluon jets | 0.252 ± 0.003 | 0.239 ± 0.003 | 0.233 ± 0.004 | 0.215 ± 0.006 |
| Pythia 8, all particles, parton level | 0.189 ± 0.004 | 0.172 ± 0.005 | 0.158 ± 0.006 | 0.155 ± 0.007 |
| Pythia 8, all particles, hadron level | 0.201 ± 0.004 | 0.198 ± 0.005 | 0.173 ± 0.005 | 0.137 ± 0.009 |

Quark/gluon tags are the hard parton of `pythia_jets.py`. The quark-jet fraction rises from 0.50
to 0.65 over the bins (6% untagged).

**What the generator level shows**
- **There is a slope, and it falls with pT.** From 405 to 783 GeV the slope falls by 23%
  (Pythia 6) and 19% (Pythia 8).
- **Most of the fall is within each flavour, not the q/g mix.**
  - Quark jets fall by 16%, gluon jets by 15%. Gluon jets have a 1.6 times larger slope.
  - The rising quark fraction adds about 4% to the fall of the mixture.
  - This is the opposite of the E2C half-rise ([mod_unfolding_followups.md](mod_unfolding_followups.md)
    §1), where the whole pT dependence was the q/g mix.
- **Compared with α_s running (qualitative only).**
  - One-loop α_s at μ = ⟨pT⟩·R/2, the CMS scale choice with R = 0.5, falls by 8.5% from 405 to
    783 GeV (0.116 → 0.106 from α_s(m_Z) = 0.118).
  - The generator slopes fall by about twice that. The direction matches running coupling; the
    size is not explained by LL running alone.
  - Higher orders, the slope's own definition (linear in the ratio, not in α_s), and
    nonperturbative effects can all contribute. **Not established.**
- **Pythia 6 vs Pythia 8.** At 0.05–0.4 the values differ by 2.5–2.7% and the slopes by 0.014–0.019 (7–12%).
  Colour reconnection does not move the ratio (≤ 0.3%) and does not significantly move the slope.
- **Hadronisation** (Pythia 8, all particles pT > 1 GeV), hadron / parton − 1:

  | | R_L < 0.01 | 0.01–0.05 | 0.05–0.4 |
  |---|---|---|---|
  | E3C/E2C | −29 / −30 / −30 / −26% | −8.3 / −6.7 / −3.7 / −3.0% | **+1.2 / +0.7 / +1.3 / +2.0%** (± 0.3–0.7) |
  | E2C shape | +200 to +370% | +13 / +9 / +6 / +0% | **−21 / −20 / −23 / −23%** |

  - In the perturbative region the ratio's values change by 1–2%, against 20–23% for the E2C
    shape. This agrees with the CMS statement (0–3% for the ratio).
  - The slope moves by +0.012 / +0.027 / +0.015 / −0.018 (± 0.006–0.011). That is up to 15%
    per bin, with no consistent sign.
  - The transition region 0.01–0.05 (3–8%) shows that the change grows towards the transition.
  - Caveat: the parton level has only about 12 particles per jet, and its slope is not a clean
    "perturbative" reference at pT > 1 GeV.

### 3a. Are the statistical errors right? Event vs jet bootstrap (2026-12-07)

The first version of this page resampled **jets**. In MOD the two leading jets of an event are
both stored. Jets that share an event with another selected jet are 54% of the data, 91% of SIM
and 81% of Pythia 8. A jet bootstrap would underestimate the errors if those jets were
correlated.

**What was done**
- The event bootstrap is now the default (`--bootstrap event`): one Poisson(1) weight per event,
  shared by its jets. The event key is (fn, rn, lbn, evn) in MOD (stored by `sim_particles.py`)
  and `jet_event` in Pythia 8.
  - Only 0–4 events per SIM slice, out of 10⁴–10⁵, have the same key in two files. Resampling
    file by file is therefore enough.
- `--bootstrap jet` reproduces the first version bit for bit.
- Both modes were run with 200 replicas (`--n-boot 200`). The error on an error is then 5%
  instead of 11%.
- `--compare-bootstraps` compares 24 quantities × 4 pT bins: the region values and slopes of
  every table on this page (generator, hadronisation, detector, response model, data).

**Result: the event bootstrap gives the same errors.**

| replicas | geometric mean of error(event) / error(jet), 96 entries | spread of ln(ratio) | spread expected from the replicas alone |
|---|---|---|---|
| 40 | 0.991 ± 0.017 | 0.172 | 0.160 |
| 200 | **0.995 ± 0.007** | 0.071 | 0.071 |

- No entry differs beyond the noise of the error estimate.
- Why: the two jets are back-to-back, and each jet's correlator is normalised by its own pT.
  Their histograms are nearly independent. The pT-hat bias weights are in both bootstraps (each
  replica weight multiplies the event weight).
- The slope central values move by ≤ 0.0025 between the two modes. That is well inside the
  errors, and it comes only from the fit weights (1/σ² per bin, from the bootstrap).

**Are the errors calibrated at all?** Each of the 8 nominal and 4 CR-off Pythia 8 runs is an
independent sample with its own bootstrap error. The spread of the per-run slopes and ratios
around their weighted mean should give χ²/ndf ≈ 1.

| (200 replicas) | slope, χ²/ndf per pT bin | ratio 0.05–0.4, χ²/ndf per pT bin | total |
|---|---|---|---|
| Pythia 8 nominal, 8 runs (ndf 7) | 0.23 / 0.33 / 1.33 / 0.50 | 1.65 / 1.62 / 0.52 / 0.31 | 45.4 / 56 |
| Pythia 8 CR off, 4 runs (ndf 3) | 4.93 / 0.56 / 0.72 / 1.00 | 0.30 / 0.22 / 1.12 / 1.77 | 31.8 / 24 |

- Together: 77.2 / 80, so the bootstrap errors describe the run-to-run spread.
- The slope and the ratio of one run are correlated, so the total is not a strict χ².
- One outlier: the CR-off slope at 375–450 GeV (χ² 14.8 for ndf 3, p ≈ 0.002), among 16
  entries.

**The 2.4σ case of the first version is not a sign of underestimated errors.**
- The first version noted that the same Pythia 8 settings give a charged-particle slope of
  0.169 ± 0.0035 (nominal, 8 runs) and 0.146 ± 0.009 (the 2 all-particle runs, charged subset)
  at 700–1000 GeV. It suggested that the errors might be too small by up to a factor of 2.
- With the event bootstrap and 200 replicas, the pulls are −0.25 / +1.13 / −0.28 / **−2.55**
  over the four pT bins.
- One pull of that size among four has a probability of about 4%. The run-to-run test above
  shows no general underestimate.
- **The earlier "up to a factor of 2" is withdrawn.** The statistical errors are right within
  about 10%.

## 4. Detector effects (MOD SIM, GEANT4)

The same SIM jets are seen as GEN particles and as reco charged PFCs after CHS, both pT > 1 GeV.
- "Reco-jet pT bins": both levels binned in the corrected reco jet pT. This is the
  particle-level detector effect only.
- "GEN-jet pT bins": both levels binned in GEN jet pT.

![detector and response model](../results/figures/eec_e3c_detector.png)

**reco / gen − 1, region means** (reco-jet pT bins; errors ≤ 0.3%):

| | R_L < 0.01 | 0.01–0.05 | 0.05–0.4 |
|---|---|---|---|
| E2C shape | −45 / −50 / −54 / −59% | −3.8 / −1.7 / +2.0 / +8.7% | +12 / +16 / +21 / +30% |
| E3C shape | −45 / −50 / −55 / −60% | −7.8 / −6.8 / −4.6 / −0.3% | +10 / +14 / +18 / +27% |
| **E3C/E2C** | **+0.6 / +0.4 / +0.8 / +0.3%** | **−3.7 / −4.6 / −5.9 / −7.7%** | **−1.4 / −1.6 / −1.7 / −1.9%** |
| E3C/E2C, jet-pT normaliser | −7.4 / −8.4 / −9.1 / −10.1% | −12 / −14 / −16 / −20% | −9.2 / −10.5 / −12.4 / −15.3% |
| **slope shift (reco − gen)** | | | **+0.021 / +0.026 / +0.030 / +0.038** |

In GEN-jet pT bins the numbers are the same within 1–2 points (slope shift +0.023 / +0.029 /
+0.033 / +0.042).

**What this shows**
- **The values cancel.**
  - E2C and E3C each lose 45–60% at R_L < 0.01 and gain 10–30% at 0.05–0.4, both from two-track
    merging and from the renormalisation of the shape.
  - Their ratio changes by < 1% below 0.01 and by 1.4–1.9% at 0.05–0.4.
  - The residual is largest in the transition (4–8%), where the losses of close pairs and of
    close triplets differ.
- **The slope does not fully cancel.** Panel (a): the ratio's correction goes from about −3% at
  R_L = 0.05 to 0 at 0.4. That is a tilt of +0.02 to +0.04 in the slope (11–25%). It grows with
  pT because two-track merging reaches larger R_L in denser, harder jets.
  - **For an α_s fit to the slope, this correction is the important one.**
- **The normaliser.** With the jet pT, the ratio picks up the charged pT fraction f = Σ pT_ch / pT_jet
  of each jet. f is smaller at reco (efficiency, losses) and depends on the jet-energy
  calibration, so the correction is 9–15% instead of 1.4–1.9%.
  - For a charged-particle measurement the scalar Σ pT normaliser is much better.
  - The theory must then predict the ratio with that normaliser (§7).

**The simplified model on this observable.** Model on SIM-gen / GEANT4 SIM-reco − 1, GEN bins:
- E3C/E2C: −0.6% at 0.05–0.4, −1.4 to −1.7% at 0.01–0.05, −1.8 to +1.0% below 0.01.
- E2C shape: +2.7 to +3.2%, −1.0 to −2.6%, and −3.8 to +5.3%.
- The model reproduces the GEANT4 correction of the ratio better than that of the E2C.

## 5. Response-model dependence

This follows [mod_unfolding_followups.md](mod_unfolding_followups.md) §3, with a bin-by-bin
correction instead of an unfolding:
- The simplified detector model (`jeteec.detmodel`, calibrated on SIM) is applied to Pythia 6
  (SIM-gen), Pythia 8 and Pythia 8 CR off.
- For each generator X: C_X = (X + model) / X per bin, binned in GEN-jet pT. For Pythia 8 the
  reco jet pT for the jet-pT normaliser is drawn from the SIM reco/GEN ratios.
- **Term = C_X / C_Pythia 6 − 1.** The same quantity is computed for the E2C shape and for the
  ratio, so the comparison is like for like.
- **Assumption, as in §3 of the followups:** the model's own bin-level error against GEANT4
  (±15–20% for the E2C there) cancels in the difference between generators. It cannot be tested
  without a second GEANT4 generator.

**C_X / C_Pythia 6 − 1, region mean** (± bootstrap of both samples; pT bins as above):

| | R_L < 0.01 | 0.01–0.05 | **0.05–0.4** |
|---|---|---|---|
| E2C shape, Pythia 8 | +4.2 / +1.9 / +0.1 / +2.2% (± 1.8–2.3) | −1.2 / −1.3 / −1.8 / −3.5% (± 0.2–0.3) | **−2.8 / −3.0 / −4.3 / −4.5%** (± 0.2–0.3) |
| E2C shape, CR off | −1.5 / −0.2 / +7.3 / −0.1% (± 2.4–2.9) | −1.1 / −0.9 / −2.1 / −4.1% (± 0.2–0.4) | **−2.7 / −2.7 / −3.9 / −4.9%** (± 0.2–0.4) |
| E3C/E2C, Pythia 8 | +0.1 / −1.2 / −1.0 / −0.3% (± 0.7–0.8) | +0.3 / +0.6 / +0.5 / +0.3% (± 0.1–0.2) | **+0.1 / +0.1 / +0.0 / −0.3%** (± 0.04–0.1) |
| E3C/E2C, CR off | −0.2 / +0.1 / +1.1 / +0.0% (± 0.9–1.0) | +0.5 / +0.7 / +0.6 / +0.4% (± 0.1–0.2) | **−0.0 / −0.0 / +0.1 / −0.2%** (± 0.1) |
| E3C/E2C, jet-pT normaliser, Pythia 8 | +6.2 / +0.9 / −0.6 / +1.9% (± 2–3) | +3.7 / +0.1 / +0.9 / +2.1% (± 0.7–1.5) | +2.3 / −0.4 / +0.5 / +0.3% (± 0.4–0.6) |
| E3C/E2C, jet-pT normaliser, CR off | +5.1 / −1.1 / +5.7 / +4.2% (± 2.5–4.2) | +4.8 / +0.6 / +1.4 / +3.3% (± 0.9–1.8) | +2.9 / −0.7 / +0.2 / +1.9% (± 0.5–0.8) |

- Mean |shift| per bin at 0.05–0.4: E2C shape 2.7–4.9% (per-bin noise 0.5–1.2%), E3C/E2C
  0.2–0.4% (noise 0.2–0.4%). **The ratio's per-bin shift is at the noise level.**
- Below 0.01 the per-bin noise (Pythia 8 statistics) is 3–4% for the ratio and 8–13% for the
  E2C. Neither is resolved there.

**Slope correction (model − gen)** in d(E3C/E2C)/d ln R_L, charged, Σ pT normaliser:

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| Pythia 6 + model | +0.0198 ± 0.0003 | +0.0229 ± 0.0004 | +0.0270 ± 0.0004 | +0.0318 ± 0.0006 |
| Pythia 8 + model | +0.0172 ± 0.0012 | +0.0216 ± 0.0012 | +0.0261 ± 0.0015 | +0.0365 ± 0.0015 |
| Pythia 8 CR off + model | +0.0218 ± 0.0014 | +0.0217 ± 0.0013 | +0.0224 ± 0.0020 | +0.0297 ± 0.0027 |
| **envelope of \|X − Pythia 6\|** | **0.0026** | **0.0013** | **0.0046** | **0.0047** |
| relative to the slope (Pythia 6 gen) | 1.3% | 0.7% | 2.7% | 3.1% |

The model's slope correction on Pythia 6 (+0.020 … +0.032) is close to that of GEANT4 in the same
binning (+0.023 … +0.042). It is about 15–25% smaller at high pT.

**Judgement on the response model**
- Values in 0.05–0.4: **from 2.7–4.9% (E2C shape) to ≤ 0.3% (E3C/E2C)**, a factor of more than
  10. At 0.01–0.05: from 1.1–4.1% to 0.3–0.7%.
- Slope: the detector correction itself is 11–25% of the slope, but its generator dependence is
  **0.7–3.1%** of the slope.
- With the jet-pT normaliser the cancellation is much weaker: up to 2–3% in the values, and a
  slope-correction dependence up to 0.007.
- Same caveats as in the followups: only two alternative Pythia 8 settings, no Herwig or Sherpa,
  and the assumption that the model's non-closure cancels.

## 6. Data

The 3 data files of the earlier pages (284059 jets), reco charged PFCs after CHS, pT > 1 GeV,
binned in corrected jet pT. Compared with Pythia 6 SIM-reco (GEANT4).

**data / SIM-reco − 1, region means:**

| | R_L < 0.01 | 0.01–0.05 | 0.05–0.4 |
|---|---|---|---|
| E3C/E2C | −1.9 / −2.8 / −2.3 / −0.1% (± 0.4–1.5) | −0.1 / −0.7 / −1.2 / −1.9% (± 0.1–0.3) | −2.1 / −2.2 / −2.3 / −2.6% (± 0.1–0.3) |
| E2C shape | −0.4 / −2.2 / −1.8 / −0.3% (± 0.9–4.0) | −6.0 / −6.6 / −6.5 / −8.5% (± 0.2–0.7) | +3.7 / +4.8 / +5.5 / +8.2% (± 0.2–0.8) |

**Slope over 0.05–0.4** (statistical errors only):

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| data, detector level | 0.2187 ± 0.0008 | 0.2067 ± 0.0011 | 0.2004 ± 0.0028 | 0.2062 ± 0.0053 |
| Pythia 6 SIM-reco | 0.2166 ± 0.0005 | 0.2062 ± 0.0007 | 0.1975 ± 0.0007 | 0.1862 ± 0.0009 |
| data, bin-by-bin corrected (Pythia 6 GEN / SIM-reco) | 0.1978 ± 0.0009 | 0.1845 ± 0.0013 | 0.1714 ± 0.0027 | 0.1720 ± 0.0055 |
| Pythia 6 GEN / Pythia 8 | 0.195 / 0.209 | 0.183 / 0.196 | 0.169 / 0.185 | 0.151 / 0.169 |

- **The data agree with SIM-reco as well as the E2C does, or better.** In the perturbative
  region the ratio is a uniform −2.1 to −2.6%; the E2C shape is +4 to +8%.
- **The slope agrees in the first three bins** (differences +0.002, +0.000, +0.003). In
  700–1000 GeV the data are 0.020 ± 0.005 higher (3.7σ, statistics only).
  - In the data the slope does not fall in the last bin. The summed jet weight there is 2.6% of the first bin and the underestimated errors of §3 make this **an observation to follow up, not
    a result**.
- After bin-by-bin correction, the ratio's values are 2.1–2.6% below Pythia 6 and within
  0.5% of Pythia 8 in 0.05–0.4.

**Is bin-by-bin enough?**
- **For the values of the ratio in 0.05–0.4: yes.**
  - The correction is 1.4–1.9%, and its generator dependence is ≤ 0.3%, consistent with zero.
  - Jet-pT migration is included (GEN-binned truth over reco-binned reco).
  - A response matrix would correct a 2% effect whose model dependence is already negligible.
- **For the slope: bin-by-bin is also enough, as the 2D unfolding of §6a shows.**
  - The correction is a tilt of 11–25% of the slope. Bin-by-bin assumes the generator's R_L and
    pT dependence of the ratio.
  - The 2D unfolding with the same response gives the same slopes within 0.0011 (§6a).
- **R_L < 0.05: not needed for α_s.** The ratio there carries the transition and needs a full
  response, like the E2C.

### 6a. 2D unfolding of E2C and E3C, and closure of the slope (2026-12-20)

`src/unfold_e3c.py` unfolds the E2C and the E3C separately: 2D D'Agostini in (jet pT × R_L), the
method of `unfold_mod.py`. The ratio in a gen jet bin is unfolded E3C / unfolded E2C. Both are
sums over the same jets, so the number of jets cancels.

**Response**
- **E2C:** the pair response of `unfold_mod.py` (`matching.pair_response`).
- **E3C: a new triplet response** (`jeteec.e3c.triplet_response`).
  - Same particle matching: same charge, ΔR < 0.05, closest pT, one to one.
  - A gen entry is matched when all of its particles are matched. Its reco image is the entry of
    their partners. Contact terms are included.
  - Tests: diagonal for a perfect detector, and identical to a brute-force loop over all
    ordered triples (with losses, shifts and fakes) to 10⁻¹³.
  - Matched gen weight: 72% for the E3C against 77% for the E2C (SIM170), because a triplet
    needs three matched particles.
- **Four responses**, each with 20 random sub-samples:
  - `geant`: MOD SIM, the nominal response;
  - `p6m`: Pythia 6 + simplified model;
  - `p8m`: Pythia 8 + model;
  - `p8cr`: Pythia 8 CR off + model.
- **Iterations.** The stopping rule of `unfold_mod.py` (first n with p > 0.05 between
  consecutive iterations, event-bootstrap errors) chooses **n = 2 for both E2C and E3C** in the
  data.
- **Slope fit:** as before, R_L 0.05–0.4, with weights from the data-bootstrap error of the
  unfolded ratio.

![2D unfolding](../results/figures/eec_e3c_unfolded.png)

**Closure 1: SIM split.** The response comes from 10 sub-samples, and the pseudo-data and truth
from the other 10. 30 random splits.

| response | n | ratio bias, 0.05–0.4 | slope bias (unfolded − truth) |
|---|---|---|---|
| GEANT4 | 2 | −0.01 / −0.01 / +0.01 / −0.02% (± 0.01–0.02) | +0.0001 / −0.0000 / −0.0001 / +0.0000 (± 0.0002–0.0003) |
| Pythia 6 + model | 2 | +0.01 / −0.00 / −0.02 / +0.04% | −0.0002 / −0.0001 / +0.0001 / −0.0001 (± 0.0001–0.0002) |

- Identical for n = 1 … 8.
- **The method closes on its own generator** to < 0.0003 in the slope (< 0.2%) and < 0.05% in
  the ratio.

**Closure 2: a different truth (stress test).** Pseudo-data of one generator + model are unfolded
with the response of another. The truth slopes differ by 0.014–0.018 (7–12%).

| pseudo-data, response | truth slope | slope bias, n = 2 (± response stat) | ratio bias, 0.05–0.4, n = 2 |
|---|---|---|---|
| Pythia 8, Pythia 6 response | 0.210 / 0.197 / 0.184 / 0.169 | +0.0013 / +0.0011 / +0.0041 / +0.0058 (± 0.0004–0.0008) | +0.06 / +0.06 / −0.13 / −0.11% |
| Pythia 8 CR off, Pythia 6 response | 0.210 / 0.196 / 0.184 / 0.180 | +0.0008 / −0.0015 / −0.0035 / +0.0008 (± 0.0004–0.0007) | −0.07 / +0.12 / −0.16 / +0.01% |
| Pythia 6, Pythia 8 response | 0.195 / 0.183 / 0.169 / 0.151 | −0.0014 / −0.0012 / −0.0044 / −0.0061 (± 0.0019–0.0023) | −0.06 / −0.05 / +0.14 / +0.11% |

- **The slope does not close exactly with a foreign response.**
  - The bias is up to 0.006, which is 0.7–3.6% of the slope.
  - Of the difference between the truth and the prior (Pythia 8 − Pythia 6), the unfolding
    recovers 91 / 92 / 73 / 67%.
  - Without unfolding, the reco-level slope is off by 0.02–0.04.
- **The bias does not shrink with iterations** (n = 1 → 8: +0.0047 → +0.0056 at 700–1000 GeV).
  - Prior dependence would fall as n grows. This bias is therefore a **generator dependence of the
    response itself**. With the same detector model, Pythia 8 and Pythia 6 jets have different
    track densities, so different two-track losses at the same R_L.
  - That is the response-model term, measured here in its own way. Its size agrees with the
    shift of the unfolded data below.
- The ratio values close to ≤ 0.2% in every case.

**Data, unfolded** (GEANT4 response, n = 2, charged pT > 1 GeV):

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| **slope, 2D unfolded** | **0.1976** | **0.1857** | **0.1723** | **0.1745** |
| statistical (event bootstrap of data, 100) | 0.0009 | 0.0015 | 0.0024 | 0.0052 |
| response statistics (sub-samples, 50) | 0.0005 | 0.0005 | 0.0007 | 0.0008 |
| response model: p8m − p6m / p8cr − p6m (common prior) | +0.0048 / +0.0001 | −0.0007 / +0.0030 | −0.0047 / +0.0033 | −0.0053 / −0.0022 |
| iterations, n = 3 − n = 2 | +0.0001 | +0.0001 | −0.0002 | +0.0021 |
| **systematic (response model ⊕ iterations ⊕ response stat)** | **0.0048** | **0.0030** | **0.0048** | **0.0058** |
| bin-by-bin, same response | 0.1973 | 0.1856 | 0.1719 | 0.1734 |
| Pythia 6 (SIM gen) / Pythia 8 / Pythia 8 CR off | 0.195 / 0.210 / 0.210 | 0.183 / 0.197 / 0.196 | 0.169 / 0.184 / 0.184 | 0.151 / 0.169 / 0.180 |

The ratio values at 0.05–0.4 are 1.305 / 1.319 / 1.331 / 1.347 (± 0.001–0.003). The response-model
shift of the values is ≤ 0.27%.

**What this shows**
- **The slope closes on its own generator. With another generator, the residual is 0.7–3.6% of the
  slope, and it is a response-model effect, not a prior effect.**
  - The response-model term of the unfolded data slope is 0.0030–0.0053 (1.6–3.0% of the slope).
  - That is close to the bin-by-bin estimate of §5 (0.0013–0.0047, 0.7–3.1%).
- **Bin-by-bin was enough.** The 2D unfolding and bin-by-bin with the same response agree within
  0.0011 in the slope.
  - The jet-pT migration and the R_L migration that the matrix handles do not change the slope
    beyond this.
- **Iterations:** the slope is stable from n = 2 onwards (≤ 0.0004), except 700–1000 GeV
  (+0.0021 per step at first, within its statistical error of 0.005).
- **The data slope falls less with pT than the generators.**
  - From 405 to 783 GeV it falls by 0.023 (12%), against 0.045 (23%) for Pythia 6 and 0.041
    (20%) for Pythia 8.
  - In the first three bins the data are 0.002–0.004 above Pythia 6. In 700–1000 GeV they are
    0.024 above, which is 3.0σ (statistical ⊕ the systematics above).
  - This is the high-pT observation of the detector-level comparison in §6, now at particle
    level.
  - The remaining systematics are evaluated in §6b.

### 6b. Systematic uncertainties of the unfolded ratio and slope (2026-12-21)

`src/unfold_e3c_syst.py` applies the systematic sources of the E2C unfolding
([mod_unfolding_results.md](mod_unfolding_results.md)), with the same sizes, to E2C and E3C
**together**. Their correlation in the ratio is therefore kept. Each shift is applied to the
nominal unfolded ratio (GEANT4 response, n = 2) and propagated to the slope with the same fit
weights. The E2C unit-area shape gets the same treatment, for comparison.

**Sources**
| source | variation |
|---|---|
| tracking efficiency | 3% of reco tracks (pT > 1 GeV) removed at random, responses rebuilt. 3% as in CMS arXiv:2402.13864 |
| **dense-core tracking** (new) | 3% of the reco tracks that have another track within ΔR < 0.01 removed, responses rebuilt. CMS quotes its 3% for mismodelling "in the dense core of the jets". A random loss does not move close pairs selectively, this variant does |
| jet pT resolution | reco jet pT pulled 10% further from the GEN jet pT |
| jet energy scale | data jet pT × (1 ± 3%), the larger shift kept |
| prior | Pythia 6 truth reweighted per gen jet bin to the Pythia 8 R_L shape (smoothed), keeping the Pythia 6 jet-pT spectrum: the definition of unfold_mod.py |
| response model | envelope of the data unfolded with Pythia 8 / CR-off + model responses vs Pythia 6 + model, common prior (§6a) |
| iterations | n → n + 1 |
| jets lost below 375 GeV | GEN 450–550 jets reconstructed one bin lower vs in their own bin, times their share (proxy of unfold_mod.py), first bin only |
| response statistics | resampling of the 20 response sub-samples |

The stress-test bias of §6a is not added. With the detector model fixed, it measures the
generator dependence of the response, which the response-model term already is.

**Shifts of the slope** d(E3C/E2C)/d ln R_L (pT bins 375–450 / 450–550 / 550–700 / 700–1000):

| source | slope | ratio values, 0.05–0.4 | E2C shape, 0.05–0.4 (comparison) |
|---|---|---|---|
| tracking efficiency (3%) | −0.0004 / −0.0006 / −0.0007 / −0.0009 | +0.07 / +0.08 / +0.08 / +0.10% | −0.8 / −0.9 / −0.9 / −1.1% |
| dense-core tracking (3%) | −0.0012 / −0.0014 / −0.0016 / −0.0017 | +0.08 / +0.09 / +0.10 / +0.11% | −1.0 / −1.1 / −1.4 / −1.6% |
| jet pT resolution (+10%) | +0.0002 / +0.0005 / +0.0005 / +0.0004 | ≤ 0.02% | +0.0 / +0.2 / +0.2 / +0.3% |
| jet energy scale (±3%) | −0.0019 / −0.0022 / +0.0002 / −0.0048 | +0.15 / −0.11 / +0.14 / −0.11% | −0.9 / −0.6 / +0.4 / −0.4% |
| prior (Pythia 6 → 8 R_L shape) | +0.0002 / −0.0012 / +0.0015 / −0.0002 | ≤ 0.06% | +0.1 / −0.1 / +0.4 / −0.0% |
| **response model** | **+0.0048 / +0.0030 / −0.0047 / −0.0053** | −0.27 / −0.22 / +0.19 / +0.08% | +1.9 / +1.7 / +0.7 / +0.7% |
| iterations (n → n+1) | +0.0001 / +0.0001 / −0.0002 / +0.0021 | ≤ 0.03% | ≤ 0.1% |
| jets lost below 375 GeV | +0.0006 / – / – / – | +0.07% | +0.2% |
| response statistics | 0.0005 / 0.0005 / 0.0007 / 0.0008 | 0.02–0.04% | 0.1–0.2% |
| **total systematic** | **0.0054 / 0.0043 / 0.0053 / 0.0077** | **0.34 / 0.28 / 0.28 / 0.21%** | 2.5 / 2.3 / 1.9 / 2.1% |
| statistical (event bootstrap) | 0.0009 / 0.0015 / 0.0024 / 0.0052 | 0.1–0.2% | |

**Result** (charged particles pT > 1 GeV, Σ pT normaliser, R_L 0.05–0.4, ± stat ± syst):

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| **slope, data unfolded** | **0.1976 ± 0.0009 ± 0.0054** | **0.1857 ± 0.0015 ± 0.0043** | **0.1723 ± 0.0024 ± 0.0053** | **0.1745 ± 0.0052 ± 0.0077** |
| relative uncertainty | 2.8% | 2.4% | 3.4% | 5.4% |
| data − Pythia 6 (σ) | +0.0022 (+0.4) | +0.0026 (+0.6) | +0.0036 (+0.6) | +0.0237 (+2.5) |
| data − Pythia 8 (σ) | −0.0121 (−2.2) | −0.0110 (−2.4) | −0.0114 (−2.0) | +0.0059 (+0.6) |
| data − Pythia 8 CR off (σ) | −0.0119 (−2.2) | −0.0098 (−2.1) | −0.0117 (−2.0) | −0.0051 (−0.5) |

Slope fall, slope(700–1000) / slope(375–450): data **0.883 ± 0.027 ± 0.051**, Pythia 6 0.772,
Pythia 8 0.804, CR off 0.857. Each systematic is applied coherently to both pT bins. The
response-model term takes the larger variant per bin, which is conservative.

![systematics](../results/figures/eec_e3c_unfolded_syst.png)

**What this shows**
- **The ratio's systematics are an order of magnitude smaller than the E2C shape's.** In
  0.05–0.4 the values have 0.2–0.3% against 1.9–2.5%, with the same sources and sizes.
  - Tracking, dense-core tracking and JES each move the E2C shape by about 1%. They move the
    ratio by ≤ 0.15%.
- **The slope is known to 2.4–3.4% (5.4% at 700–1000 GeV).** The response model dominates
  (0.003–0.005), then the JES (up to 0.005 at high pT).
  - The dense-core tracking variant is the largest tracking term (0.0012–0.0017, 0.6–1.0%).
    The random loss gives 0.0004–0.0009.
  - Statistics matter only at 700–1000 GeV.
- **Prior: the definition matters.**
  - With the E2C definition (Pythia 8 R_L shape, Pythia 6 jet spectrum) the prior term is
    ≤ 0.0015.
  - Using the raw Pythia 8 truth as prior instead gives −0.0113 in 375–450 GeV only (shown in
    the JSON as a reference, not in the total). That comes from its jet-pT spectrum, not its R_L
    shape: the Pythia 8 sample's gen underflow bin holds every jet down to the 300 GeV generation
    cut, while in SIM it holds only jets that fluctuated above the 375 GeV reco cut. The bin next
    to the underflow takes the migration.
  - A jet-pT-spectrum prior systematic needs a Pythia 8 sample selected like SIM (reco pT
    > 375 GeV). It is left out here, as it was for the E2C.
- **Comparison with the generators, with full uncertainties:**
  - **Pythia 6 agrees in the first three bins** (0.4–0.6σ). At 700–1000 GeV the data are 2.5σ
    higher (it was 3.0σ without the systematics).
  - **Pythia 8 is 2.0–2.4σ above the data in the first three bins**, and agrees at
    700–1000 GeV.
  - The slope fall of the data (0.883 ± 0.058) is between 1.9σ (Pythia 6) and 0.5σ (CR off)
    from the generators. The generators' statistical errors on their fall (about 0.02) are not
    included.
  - **A smaller slope fall in data than in the generators is not established.**
- **For α_s**, the slope must be known better than about the size of its running across the pT
  range. The slope falls 12% in data and about 9% from one-loop running (§3). Per-bin
  uncertainties of 2.4–5.4% leave room for that, but the response model has to come down for a
  precise extraction (§7).

## 7. Verdict and what α_s needs

**Verdict, region by region** (charged pT > 1 GeV, Σ pT normaliser):

| | E2C shape | E3C/E2C |
|---|---|---|
| detector correction, R_L < 0.01 | 45–60% | < 1% |
| detector correction, 0.01–0.05 | 2–9% | 4–8% |
| detector correction, 0.05–0.4 (values) | 12–30% | 1.4–1.9% |
| detector correction, 0.05–0.4 (slope) | – | 11–25% of the slope |
| **response-model term, 0.01–0.05** | 1.1–4.1% | **0.3–0.7%** |
| **response-model term, 0.05–0.4 (values)** | 2.7–4.9% | **≤ 0.3%** (consistent with 0) |
| **response-model term, slope** | – | **0.7–3.1% of the slope** (bin-by-bin); **1.6–3.0%** (2D unfolded data, §6a) |
| slope closure, foreign response (2D unfolding) | – | 0.7–3.6% of the slope |
| **all systematics, unfolded data (§6b)** | 1.9–2.5% (values, 0.05–0.4) | **0.2–0.3% (values); 2.4–3.4% of the slope, 5.4% at 700–1000 GeV** |
| hadronisation, 0.05–0.4 (values) | 20–23% | 1–2% |
| hadronisation, slope | – | up to 15% per bin (± 5%) |

"The ratio reduces the response-model dependence from 2.7–4.9% to ≤ 0.3% in the perturbative
region (0.05–0.4), and from 1.1–4.1% to 0.3–0.7% in the transition (0.01–0.05). For the slope,
which carries α_s, the term is 0.7–3.1%." These numbers come from bin-by-bin corrections with the
simplified detector model held fixed. They are not from an unfolding. The cancellation of the
model's own error is assumed.

**What the theory prediction must match** (to discuss with the professor):
1. **√s = 7 TeV, anti-kT R = 0.5, |η_jet| < 1.9, jet pT bins 375–450–550–700–1000 GeV**
   (corrected reco jet pT for the data; GEN jet pT after correction). Mean jet pT 405 / 489 / 603 / 783 GeV.
2. **Charged particles, pT > 1 GeV.** This needs either:
   - a calculation on tracks: the track-function formalism, whose LL scaling of the ratio equals
     that of all hadrons up to T_q(1) − T_g(1) (arXiv:2201.07800, Supplemental Material). Beyond
     LL, track functions are needed; or
   - a measurement with all particles. That needs neutral hadrons and photons, whose detector
     effects in MOD were large (the R_L ≈ 0.3 second maximum, [mod_sim_results.md](mod_sim_results.md)).
     The present SIM study is for charged particles only.
3. **Normalisation:** z = pT / Σ pT of the selected particles (this repository) or pT / pT_jet
   (CMS). They differ jet by jet (the ratio scales by f = Σ pT_ch / pT_jet).
   - Here the Σ pT choice cancels the detector far better (1.4–1.9% vs 9–15%).
   - Whether a calculation exists or can be made for the Σ pT normaliser on tracks is a question
     for the theorists.
4. **Contact terms included** (all n³ ordered triples, as CMS and the public `eec` library).
   The (i, i, j) terms sit inside the bins. They are 25–45% of the ratio at 0.05–0.4, and
   dropping them changes the slope by 25–36% (§2). A prediction with a different convention is
   not comparable.
5. **Observable:** the ratio per bin and its slope d(E3C/E2C)/d ln R_L, with a fit range below
   the jet radius. CMS used x_L < 0.234 for R = 0.4; the analogue for R = 0.5 is about 0.29.
   - CMS fixes the theory normalisation freely per pT bin, using "only the shape effects". With
     that convention the absolute ratio cancels and only the R_L shape (slope) matters.
6. **Nonperturbative corrections** for this selection (charged, 7 TeV, R = 0.5), from at least
   two generators. Here, Pythia 8 changes the ratio's values by 1–2% but the slope by up to 15%
   per bin, so the slope needs this correction as much as the detector one.
7. **Scale choice and q/g composition:** μ = pT R/2 as CMS. The quark fraction rises from 0.50
   to 0.65 (Pythia 8), and the slope of gluon jets is 1.6 times that of quark jets. A PDF-based
   q/g fraction enters the prediction.

**What else is needed before an extraction**
- A smaller response-model term: it dominates the slope uncertainty (0.003–0.005). It needs a
  second simulated generator (Herwig/Sherpa + the simplified model) or a second full simulation.
- A jet-pT-spectrum prior systematic, with a Pythia 8 sample selected at reco pT > 375 GeV (§6b).
- 2011-specific JES/JER values. ±3% and +10% are round numbers taken over from the E2C.
- More Pythia 8 statistics, and Herwig/Sherpa if they can be made available, for the hadronisation
  and response terms.
- The highest pT bin of the data: unfolded slope 0.1745 ± 0.0052 ± 0.0077 against Pythia 6 0.151
  (2.5σ with all systematics).

## 8. Limitations
- §4–§6 use bin-by-bin corrections. The response-model term there is the generator dependence of
  a bin-by-bin correction. The E2C numbers (2.7–4.9% at 0.05–0.4) are therefore not identical
  to the followups' term (1.4–3.6% at 0.1–0.5 after unfolding), but the E2C and the ratio are
  compared in the same way. §6a repeats the slope with a 2D unfolding and agrees.
- The systematics of the 2D unfolding (§6b) use the sizes of the E2C analysis. These are not
  2011-specific values (JES ±3%, JER +10%, tracking 3%). The dense-core variant is one choice of
  "dense" (ΔR < 0.01). There is no jet-pT-spectrum prior term.
- The simplified detector model's validity for the ratio rests on the SIM comparison (−0.6% in
  0.05–0.4). Its non-closure is assumed to cancel between generators.
- Only charged particles. The CMS measurement uses all particles.
- Statistical errors: event bootstrap (40 replicas; the tables are from the jet bootstrap, which
  gives the same errors, §3a). Calibrated against the spread of independent Pythia 8 runs.
- Hadronisation off in Pythia 8 keeps MPI partons. The parton level has about 12 particles per
  jet.
- The fit range 0.05–0.4 was chosen before looking at the results. It was not optimised and
  approaches the jet radius.

## Reproduction

```bash
# inputs (as in mod_unfolding_followups.md) + the hadronisation runs
python src/download_mod.py CMS:3 SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 SIM1400:2 SIM1800:2
python src/sim_particles.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --data-files 3 --workers 2                  # 1 min
for i in 0 1 2 3 4 5 6 7; do s=$((220000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag nominal_s$s; done
for i in 0 1 2 3; do s=$((320000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag croff_s$s \
      --set "ColourReconnection:reconnect = off"; done
for s in 420000 420100; do python src/pythia_jets.py --n-events 50000 --seed $s \
    --tag allp_had_s$s --all-particles; done
for s in 520000 520100; do python src/pythia_jets.py --n-events 50000 --seed $s \
    --tag allp_nohad_s$s --all-particles --set "HadronLevel:all = off"; done
python src/response_model.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz --stage model --workers 3
python src/e3c_feasibility.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
    --p8cr data/interim/pythia_jets/croff_s32*.npz \
    --had data/interim/pythia_jets/allp_had_s*.npz --nohad data/interim/pythia_jets/allp_nohad_s*.npz \
    --data-files 3 --workers 3
python src/unfold_e3c.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
    --p8cr data/interim/pythia_jets/croff_s32*.npz --data-files 3 --workers 3   # §6a, about 40 min
python src/unfold_e3c_syst.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
    --p8cr data/interim/pythia_jets/croff_s32*.npz --data-files 3 --workers 4   # §6b, about 40 min
# §3a: the same with --bootstrap jet, and both with --n-boot 200, then
python src/e3c_feasibility.py --compare-bootstraps              # 40 replicas
python src/e3c_feasibility.py --n-boot 200 --compare-bootstraps # 200 replicas
```

- Timings in this container (4 cores): the all-particle Pythia runs take about 4–5 min each,
  the model stage about 40 min. `e3c_feasibility.py` takes a few minutes and caches each input
  file in `data/interim/e3c/`.
- Outputs: `results/tables/e3c_feasibility.json`, `.npz`, and the two figures.
- Bootstrap seeds come from the input file names.

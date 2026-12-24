# Follow-ups to the charged-EEC unfolding (CMS 2011A MOD)

[mod_unfolding_results.md](mod_unfolding_results.md) unfolded the charged EEC (pT > 1 GeV) of
CMS 2011A jets to particle level and found that the half-rise R_L·⟨pT⟩ is roughly fixed. This page
answers three questions left open there.

1. [Why does the unfolded half-rise still fall by 13% from 409 to 783 GeV?](#1-why-the-half-rise-falls-with-pt)
2. [How does the detector-level result compare with arXiv:2201.07800, which used the same data?](#2-comparison-with-arxiv220107800-detector-level)
3. [How much does the result depend on the response model?](#3-response-model-dependence)
   This was the largest uncertainty not yet evaluated.

**Short answers**
- (1) **The quark/gluon mix.** Gluon jets have about twice the half-rise R_L·⟨pT⟩ of quark jets
  (4.6–5.4 vs 2.3–2.6 GeV). The gluon fraction falls with pT.
  - The half-rise of each flavour is flat or slightly rising with pT. Holding the mix fixed
    removes the whole fall in both generators.
  - The fixed 1 GeV particle threshold contributes ≤ 0.004 to the ratio, which is nothing.
- (2) **No numbers of that paper are public.** Only statements in its text can be compared.
  - Those statements agree with our detector-level curve in 500–550 GeV: R_L² scaling below the
    transition, and the transition near R_L ~ 10⁻².
  - Their normaliser (jet pT²) puts 23% more weight below R_L = 0.01 than ours (Σ pT of the
    selected particles).
- (3) **The response-model uncertainty is large for the half-rise but small for the shape.**
  - A simplified detector model is measured on the SIM jets and validated against GEANT4. It is
    then applied to Pythia 8 and the data are unfolded again with that response.
  - With 16 × 50k events per Pythia 8 setting, the term is 2.2–5.0% at R_L < 0.01, ≤ 1.1% at
    0.01–0.1, and 1.7–3.4% at 0.1–0.5. On the half-rise it is up to 0.11 GeV, and 0.017 on the
    700–1000 / 375–450 ratio.
  - On the ratio, both generator shifts are within 1σ of the statistical noise of the response
    (±0.015 and ±0.023), so the term there is at the level that statistics can resolve.
  - An earlier estimate with 4 × 50k CR-off events gave 0.105 on the ratio. That was mostly a
    statistical fluctuation (about 2.3σ from what the 12 added runs imply).
  - Conclusions: the fixed R_L·pT scale is **kept**. The ratio is 0.868 ± 0.036 ± 0.040, against
    1.92 for a fixed angle. The small-angle excess over Pythia 8 keeps its size (17–21%) at
    2.0–2.5σ per pT bin (2.0–3.5σ without this term).

```bash
# inputs: the 27 SIM files and 3 data files of mod_unfolding_results.md
python src/sim_particles.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --workers 2                      # charged particles per SIM jet, 2 min
for i in 0 1 2 3 4 5 6 7; do s=$((220000 + 100 * i))     # Pythia 8 nominal, 8 x 50k events
  python src/pythia_jets.py --n-events 50000 --seed $s --tag nominal_s$s; done
for i in 0 1 2 3; do s=$((320000 + 100 * i))             # Pythia 8, colour reconnection off
  python src/pythia_jets.py --n-events 50000 --seed $s --tag croff_s$s \
      --set "ColourReconnection:reconnect = off"; done
# more statistics for the response-model term only (s23*, s33*; the E3C pages use s22*, s32*)
for i in $(seq 0 7); do s=$((230000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag nominal_s$s; done
for i in $(seq 0 11); do s=$((330000 + 100 * i))
  python src/pythia_jets.py --n-events 50000 --seed $s --tag croff_s$s \
      --set "ColourReconnection:reconnect = off"; done
python src/halfrise_study.py --pythia data/interim/pythia_jets/nominal_s22*.npz \
    --sim-files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 SIM1400:2 SIM1800:2
python src/compare_2201_07800.py --data-files 3
python src/response_model.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s2[23]*.npz \
    --p8cr data/interim/pythia_jets/croff_s3[23]*.npz --workers 2
```

Each Pythia 8 run takes about 7 min and 1.6 GB. Generation runs in blocks of 10k events with seeds
`seed`, `seed+1`, ..., so the runs are spaced 100 apart.

---

## 1. Why the half-rise falls with pT

### Setup
The test is done at generator level, where no detector is needed.
- **Samples.** Pythia 8.318: 8 × 50k events, mod2011 preset (`pythia_jets.py`). Pythia 6 Z2: the
  matched GEN jets of the 27 MOD SIM files.
- **Observable.** The same EEC as the unfolding: charged particles, pairs i < j with weight
  2 z_i z_j (z over the selected particles), unit-area shape. Half-rise as in `analyze_mod.py`,
  times the mean jet pT of the bin. Jets are binned in generator jet pT.
- **Errors.** Poisson jet bootstrap, 40 replicas, fixed seed per input file. Differences between
  rules use the same replica on both sides. The jets are the same, so most of the noise cancels.

**Hypothesis (a): the particle threshold.** A fixed pT > 1 GeV cut removes a larger momentum
fraction z in a 409 GeV jet than in a 783 GeV jet, so it is not scale invariant. The test uses
thresholds of 0 / 0.5 / 1 / 2 GeV and a threshold proportional to the jet, pT > pT_jet / 409. The
proportional threshold equals 1 GeV at the ⟨pT⟩ of the first bin.
- "0" is 0.2 GeV for Pythia 8, which is the particle floor of the generator script. For Pythia 6
  it is truly 0.

**Hypothesis (b): the quark/gluon mix.** Jets are tagged by the hard parton.
- Pythia 8: the closer of the two outgoing partons of the 2 → 2 process, within ΔR < 0.5.
- Pythia 6: `hard_pid` of the MOD SIM files.
- About 6% of jets in Pythia 8 and 0.4% in Pythia 6 have no parton within reach. They are
  dropped from the q/g split and the fixed-mix mixture.
- The **fixed-mix counterfactual** recombines the mean quark-jet and gluon-jet EECs of every bin
  with the quark/gluon jet fractions of the 375–450 GeV bin.

### Result

![half-rise study](../results/figures/eec_halfrise_study.png)

**Ratio of half-rises R_L·⟨pT⟩, 700–1000 over 375–450 GeV** (charged particles):

| | Pythia 6 Z2 (SIM gen) | Pythia 8.318 |
|---|---|---|
| pT > 1 GeV, all jets (nominal) | **0.917 ± 0.006** | **0.889 ± 0.026** |
| pT > 0 / 0.5 / 2 GeV, change from nominal (paired) | +0.001 / +0.001 / −0.002 (±0.000) | +0.000 / +0.000 / −0.000 (±0.001) |
| pT > pT_jet / 409, change from nominal (paired) | +0.003 ± 0.000 | +0.004 ± 0.001 |
| quark jets only | 1.009 ± 0.006 | 1.029 ± 0.030 |
| gluon jets only | 1.045 ± 0.012 | 1.073 ± 0.065 |
| **q/g mix fixed at 375–450**, change from nominal (paired) | **+0.102 ± 0.005** | **+0.118 ± 0.023** |
| q/g mix fixed, ratio | 1.019 ± 0.007 | 1.007 ± 0.028 |

**Half-rise R_L·⟨pT⟩ [GeV] by flavour**, pT > 1 GeV (375–450 / 450–550 / 550–700 / 700–1000):

| | quark jets | gluon jets | quark-jet fraction |
|---|---|---|---|
| Pythia 6 Z2 | 2.30 / 2.30 / 2.30 / 2.32 | 4.60 / 4.64 / 4.68 / 4.80 | 0.557 / 0.586 / 0.638 / 0.704 |
| Pythia 8.318 | 2.43 / 2.50 / 2.58 / 2.50 | 5.06 / 5.12 / 5.13 / 5.43 | 0.525 / 0.564 / 0.604 / 0.664 |

The statistical errors of the half-rises are 0.01–0.04 GeV (Pythia 6) and 0.02–0.3 GeV
(Pythia 8). The quark-jet fraction is known to ±0.001 (Pythia 6) and ±0.005 (Pythia 8).

**Conclusions**
- **(a) is excluded as the cause.** Any fixed threshold between 0 and 2 GeV changes the ratio by
  ≤ 0.002, and the jet-proportional threshold by +0.003–0.004. That is ≤ 4% of the 0.08–0.11
  deficit from 1 in the generators.
  - Reason: the half-rise is set by the hardest pairs. Particles below 2 GeV carry little of the
    z_i z_j weight near the transition.
- **(b) accounts for all of it.** With the q/g mix of the first bin, the ratio becomes 1.019 ± 0.007
  (Pythia 6) and 1.007 ± 0.028 (Pythia 8).
  - The mix change explains 0.102 of the 0.083 deficit in Pythia 6 (the mix-fixed ratio is 2.7σ
    above 1) and 0.118 of the 0.111 deficit in Pythia 8.
  - Mechanism: gluon jets have about twice the half-rise R_L·⟨pT⟩ of quark jets in both
    generators. The quark fraction rises from 0.53–0.56 to 0.66–0.70 over the pT range, which
    pulls the mixture toward the quark value.
  - Each flavour alone is constant or rising slightly (quark +1 to +3%, gluon +4 to +7%). This is
    a composition effect, not a violation of R_L·pT scaling within a jet type.
- **Data.** The unfolded data ratio is 0.868 ± 0.036 ± 0.036 (before the response-model term of
  section 3). The generators predict 0.917 and 0.889 from the q/g change alone.
  - The data's slightly larger fall is not significant: 0.868 vs 0.917 is −0.05 ± 0.05.
  - The q/g fractions of the data cannot be measured here (no tagging). The statement "the data
    fall is the q/g mix" is therefore **an inference from two generators, not a measurement**.

**Caveats**
- The hard-parton tag is a leading-order notion. Radiation can make the jet's leading parton
  differ from the tagged one. Both generators use a similar but not identical definition
  (MOD's `hard_pid` vs the ΔR < 0.5 match here).
- The factor of two between gluon and quark jets is a property of the half-rise definition. That
  definition uses the R_L where the small-angle side reaches half of the maximum, and gluon jets
  have a broader maximum. It is not a statement about Casimir scaling of the peak position.

---

## 2. Comparison with arXiv:2201.07800 (detector level)

### Are their numbers public? No (checked 2026-12-01)

| where | result |
|---|---|
| arXiv source (`arxiv.org/e-print/2201.07800`) | TeX, bbl and figure PDFs/PNGs only. No data files. The supplement is part of the TeX. |
| HEPData | No record. Search for `arXiv:2201.07800` gives 0 results, and `hepdata.net/record/ins2014077` returns 404. |
| INSPIRE (record 2014077) | No HEPData or Zenodo link, and no data attachments. Only the figure PNGs. |
| code cited in the paper (`github.com/pkomiske/EnergyEnergyCorrelators`) | Code only (C++ EEC library with a Python wrapper). The README mentions no result files. |
| Zenodo (search "Komiske energy correlators") | MOD jet datasets (inputs) and unrelated EEC records. No record with this paper's histograms in the part of the listing that could be read. |
| PRL supplement page (journals.aps.org) | Not reachable from this container (proxy refused the host). The arXiv TeX already contains the supplemental material. |

- **Consequence.** The figures were **not digitised**. The comparison is limited to what the paper
  states in words.
- The figure's axis label (text of `figs/EEC_cha.pdf`) is "Normalized EEC". The paper does not
  say how it is normalised.

### What the paper does (from the TeX)
- **Selection.** Anti-kT R = 0.5 jets with pT ∈ [500, 550] GeV and |η| < 1.9. Charged particles
  from PFCs, CHS, PFC pT > 1 GeV. Not unfolded.
  - It does not say whether the jet pT is JEC-corrected, or which quality cut is applied.
- **Definition (their Eq. 2).** ENC(R_L) with weights E_1 ⋯ E_N / E_jet^N, using "the standard
  longitudinally-boost-invariant transverse momentum pT as the energy coordinate and
  ΔR = √(Δy² + Δφ²)".
  - For N = 2 the weight is pT_i pT_j / pT_jet², in rapidity.
- **Statements with numbers.**
  - "at R_L ∼ Λ_QCD / pT^jet ∼ 10⁻², there is a clear break in the scaling behavior"
  - "Below this, we observe a nearly perfect R_L dσ/dR_L ∝ R_L² scaling"
  - "For R_L ≳ 0.5 … an artifact of the jet clustering algorithm"

### The same selection here
`compare_2201_07800.py`, 3 data files (23053 jets with corrected pT in 500–550 GeV, 16229 with
uncorrected pT), detector level, 50 log bins in 10⁻³–1. Shapes are unit area in d log R_L.

![2201.07800 selection](../results/figures/eec_mod2011_2201_07800.png)

| jet pT selection | angle | normaliser | slope at R_L = 1.2–4 × 10⁻³ | half-rise R_L | maximum within 5% | ratio to ours: R_L < 0.01 / 0.01–0.1 / 0.1–0.5 |
|---|---|---|---|---|---|---|
| corrected | η | Σ pT, selected (**this repository**) | 2.05 | 0.0072 | 0.022–0.078 | 1 / 1 / 1 |
| corrected | y | Σ pT, selected | 2.04 | 0.0072 | 0.022–0.078 | 0.998 / 1.000 / 1.000 |
| corrected | y | **jet pT² (paper)** | 2.08 | 0.0061 | 0.017–0.059 | **1.234 / 0.988 / 0.953** |
| uncorrected | η | Σ pT, selected | 2.00 | 0.0070 | 0.019–0.068 | 1.094 / 0.996 / 0.992 |
| uncorrected | y | jet pT² | 2.06 | 0.0060 | 0.017–0.051 | 1.361 / 0.979 / 0.945 |

**Agreement with the text (qualitative only)**
- The slope below the transition is 2.0–2.1 in every variant. This matches "R_L dσ/dR_L ∝ R_L²".
- The transition: the curve rises until R_L ≈ 0.02 (start of the flat maximum), and the
  half-rise is at R_L ≈ 0.006–0.007. Both are consistent with an order-of-magnitude "~10⁻²".
- The shape falls steeply above R_L ≈ 0.5, the jet radius.
- **Nothing more can be compared** without their numbers.

**What the conventions do**
- **Rapidity vs pseudorapidity: negligible.** At most 0.2% (charged PFCs with pT > 1 GeV are
  nearly massless).
- **Normaliser: large.** Dividing by the jet pT² instead of the scalar sum of the selected
  charged pT is the same as weighting each jet's EEC by f² = (Σ pT_ch / pT_jet)².
  - Jets whose charged particles carry more of the jet pT also have more small-angle weight.
    Their extra weight raises R_L < 0.01 by **23%** and lowers 0.1–0.5 by 5%.
  - Any shape comparison with the paper's figure must use their normaliser, or the 23% will look
    like a physics difference.
  - Unit-area normalisation does not remove this, because it is a jet-by-jet reweighting.
- **Corrected vs uncorrected jet pT** selects different jets. The JEC factor is 1.056 on average
  there (data file 0), so the uncorrected cut has a mean corrected pT of 551 GeV instead of 522 GeV.
  This adds 9% at small angle. The paper does not state which pT it used.

---

## 3. Response-model dependence

The nominal response is Pythia 6 Z2 + CMS GEANT4, the only simulated generator in MOD. CMS
(arXiv:2402.13864) names the generator dependence of the response as its largest uncertainty
(2–10%) and evaluates it by unfolding again with other generators. That needs a second simulated
generator. Here one is built: a **simplified detector model** measured on the same SIM jets
(`jeteec.detmodel`, driver `response_model.py`) and applied to Pythia 8.

### The simplified model
It is measured from charged GEN particles (pT > 0.5 GeV) and charged reco PFCs after CHS
(pT > 0.3 GeV) of the 27 SIM files, with the matching of the unfolding (same charge, ΔR < 0.05,
closest pT), and cross-section weights.

| ingredient | parametrisation |
|---|---|
| efficiency | ε(pT_gen, ΔR_nn, n₀.₀₁, GEN-jet pT bin). ΔR_nn is the distance to the nearest other charged GEN particle. n₀.₀₁ is the number of them within ΔR < 0.01. 13 × 12 × 6 × 6 cells, coarser cells below 30 particles |
| calibration | ε and the fake rate are scaled until the model's own output, measured with the same matching, gives the SIM tables. Converged in 3 iterations: measured ε for pT > 16 GeV, ΔR_nn < 0.003 is 0.666 (SIM) vs 0.667 (model), and fakes per jet are 2.081 vs 2.081 |
| resolution | joint residuals (ln pT ratio, angular shift towards and across the nearest neighbour), resampled in the same (pT, ΔR_nn, coarse n₀.₀₁) cell. The residual partner is the angularly closest reco particle |
| fakes | Poisson per jet, mean per GEN-jet bin. Each fake is drawn from the measured fakes: 52% had a reco neighbour within 0.05 and are placed next to a modelled particle of similar pT, the rest relative to the jet axis |
| jet pT (Pythia 8 only) | reco/GEN jet-pT ratio drawn from the SIM jets in the same GEN-pT pool. Jets below 450 GeV use the 450–550 pool, because SIM jets with GEN pT < 450 GeV are biased by the reco > 375 GeV cut |

**Measured detector features** (SIM, cross-section weighted):
- Efficiency for isolated tracks rises from 0.79 (0.5–1 GeV) to 0.97 (> 16 GeV).
- With a neighbour within ΔR < 0.002, it falls with pT, to 0.63 above 48 GeV.
- At pT > 16 GeV and ΔR_nn < 0.003, it falls with the number of neighbours within 0.01:
  0.75 / 0.68 / 0.62 / 0.56 / 0.48 for 1 / 2 / 3 / 4–5 / ≥ 6.
- About 2.1 fakes per jet above 1 GeV (12.5% of reco tracks, 6.4% of their pT).

**How the model got here: three findings, each from a failed validation**
1. With ε(pT, ΔR_nn) only, R_L < 0.01 was 1.38 × SIM-reco in the top bin. The efficiency
   depends on the local density at fixed ΔR_nn (above), which was then added.
   - Losses of a close pair are nearly independent: at ΔR < 0.002 (SIM1000), both survive
     with probability 0.27 against 0.25 for independent losses.
2. **The measured efficiency is not a true efficiency.** Closest-pT matching within 0.05 also
   finds accidental partners. A model that applies the measured ε and is then measured the same
   way counts them twice. For pT > 16 GeV, ΔR_nn < 0.003 that gave 0.630 against 0.504 in SIM
   (one file). Hence the calibration.
3. **Crosswise matches.** For two close tracks, closest-pT matching can pair them crosswise.
   The residual is then about the size of the pair separation, while the reco pair keeps its
   separation. Resampling such residuals independently destroyed close pairs: a dip to 0.82 at
   R_L ≈ 0.005–0.01.
   - Residuals are now taken to the angularly closest partner, in the frame of the nearest
     neighbour. On two test files the dip went from 0.82–0.84 to 0.91–0.97 before calibration.

### Validation: the model on SIM-gen against SIM-reco (same jets)

![response model](../results/figures/eec_mod2011_response_model.png)

Panel (a). Model / SIM-reco, charged EEC pT > 1 GeV, mean over bins (reco pT bins
375–450 / 450–550 / 550–700 / 700–1000):

| | R_L < 0.01 | 0.01–0.1 | 0.1–0.5 |
|---|---|---|---|
| no detector (SIM-gen / SIM-reco) | 1.94 / 2.23 / 2.57 / 3.19 | 1.00 / 0.98 / 0.94 / 0.88 | 0.89 / 0.86 / 0.82 / 0.77 |
| **model (calibrated)** | **0.97 / 0.94 / 0.96 / 1.01** | **0.98 / 0.98 / 0.99 / 0.99** | **1.06 / 1.07 / 1.08 / 1.08** |
| not calibrated | 1.04 / 1.03 / 1.07 / 1.15 | 0.99 / 0.99 / 0.99 / 0.99 | 1.04 / 1.04 / 1.04 / 1.03 |
| without fakes | 0.96 / 0.95 / 0.98 / 1.05 | 1.03 / 1.03 / 1.03 / 1.03 | 0.98 / 0.98 / 0.98 / 0.98 |
| without smearing | 1.19 / 1.19 / 1.21 / 1.35 | 0.97 / 0.97 / 0.97 / 0.96 | 1.04 / 1.05 / 1.05 / 1.05 |
| ε(pT) only | 1.23 / 1.36 / 1.51 / 1.79 | 0.97 / 0.97 / 0.97 / 0.95 | 1.04 / 1.02 / 0.99 / 0.94 |

- **Reproduced:** the detector effect itself (a factor of 2–3 at small angle) is reproduced to
  6% or better in the region means at R_L < 0.01, to 2% at 0.01–0.1 and to 8% at 0.1–0.5.
- **Not reproduced, bin by bin** (panel a):
  - The model is 13–17% low at R_L ≈ 0.005–0.01, just where the half-rise sits.
  - It is up to 15–20% high at R_L ≈ 1.5–3 × 10⁻³.
  - It is 10–25% high above R_L ≈ 0.3, where fakes far from other tracks dominate.
  - These deviations average out in the region means. They do not average out for the half-rise.
- **Consequence:** the simplified model **cannot replace GEANT4**. The data unfolded with
  Pythia 6 + model instead of Pythia 6 + GEANT4 change by +3 to +8% at R_L < 0.01 and −6 to −8%
  at 0.1–0.5. The half-rise ratio moves from 0.868 to 1.05.
  - The model is used only for the **difference between generators with the detector model held
    fixed**: Pythia 8 + model minus Pythia 6 + model. To first order its own errors cancel in
    that difference.
  - That they cancel is an **assumption**. It cannot be tested here, because there is no second
    GEANT4 generator.

### Second responses and the re-unfolding
Responses are built exactly as in `unfold_mod.py` (pair level, same binning, 20 sub-samples):
- **Pythia 6 + model:** the 27 SIM files, with the real SIM reco jet pT.
- **Pythia 8 + model:** 16 × 50k events, nominal Monash settings (seeds `nominal_s22*` and
  `nominal_s23*`).
- **Pythia 8 CR off + model:** 16 × 50k events with `ColourReconnection:reconnect = off`, as a
  hadronisation-side variation (`croff_s32*` and `croff_s33*`).
- The `s23*` / `s33*` runs were added only to reduce the response noise of this term. The
  E3C pages ([e3c_feasibility.md](e3c_feasibility.md)) use the first 8 + 4 runs (`s22*`, `s32*`)
  and are unchanged.

**Iterations.** The CMS stopping rule chooses n = 3 for all three model responses (χ²(n = 2) = 285 /
610 / 655 for 200 bins) and n = 2 for the nominal. To compare like with like, the term uses
n = 2 for all. The n = 3 results are listed below.

**Prior.** At n = 2 the result still depends on the prior (stress test in
mod_unfolding_results.md). The raw Pythia 8 truth also carries its statistical noise. With
4 × 50k events, the truth half-rise of the CR-off sample was not monotonic (2.87 GeV at 550–700,
2.94 GeV at 700–1000); with 16 × 50k it is 2.96 and 2.93 GeV.
- The prior dependence is already a separate systematic. The term therefore uses the Pythia 8
  responses with the Pythia 6 + model prior, so that **only the response changes**.

| data unfolded with (n = 2) | half-rise R_L·⟨pT⟩ [GeV] | ratio 700–1000 / 375–450 |
|---|---|---|
| Pythia 6 + GEANT4 (nominal) | 2.844 / 2.785 / 2.749 / 2.468 | 0.868 |
| Pythia 6 + model | 2.573 / 2.544 / 2.504 / 2.707 | 1.052 |
| Pythia 8 + model, its own prior | 2.677 / 2.577 / 2.607 / 2.820 | 1.053 |
| Pythia 8 CR off + model, its own prior | 2.641 / 2.533 / 2.571 / 2.772 | 1.050 |
| **Pythia 8 + model, Pythia 6 + model prior** | 2.641 / 2.566 / 2.578 / 2.818 | 1.067 |
| **Pythia 8 CR off + model, Pythia 6 + model prior** | 2.640 / 2.533 / 2.558 / 2.733 | 1.035 |
| n = 3 (rule), own prior: Pythia 6 / Pythia 8 / CR off + model | – | 1.076 / 1.090 / 1.069 |

**Response-model term = envelope of |(Pythia 8 variant + model) − (Pythia 6 + model)|**, common
prior, n = 2:

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| Pythia 8: shape shift R_L < 0.01 / 0.01–0.1 / 0.1–0.5 | −5.0 / −0.3 / +2.2% | −3.2 / −0.1 / +1.6% | −1.4 / −0.5 / +1.4% | −1.3 / −1.1 / +3.3% |
| CR off: shape shift | −4.3 / −0.2 / +2.1% | −0.4 / −0.7 / +1.8% | −2.3 / −0.7 / +2.0% | −0.3 / −0.8 / +2.6% |
| **term, mean \|shift\|/shape** (smoothed) | 5.0 / 1.0 / 2.3% | 3.3 / 0.7 / 1.7% | 2.7 / 0.8 / 1.8% | 2.2 / 1.1 / 3.4% |
| half-rise shift Pythia 8 / CR off [GeV] | +0.068 / +0.067 | +0.022 / −0.011 | +0.074 / +0.055 | +0.111 / +0.027 |
| **term on the half-rise [GeV]** | **0.068** | **0.022** | **0.074** | **0.111** |
| statistical noise of the Pythia 8 / CR-off response [GeV] | 0.022 / 0.028 | 0.023 / 0.030 | 0.028 / 0.021 | 0.038 / 0.052 |

- **Smoothing.** Per R_L bin, the ratio of the two unfolded shapes is smoothed with the degree-4
  polynomial of the stress test (`smooth_ratio`), weighted by the response-resampling error of
  the Pythia 8 response.
  - The raw per-bin |difference| also contains that noise. It gives 3.2–5.7% at R_L < 0.01 and is
    kept in `results/tables/response_model_combined.json` as an upper bound.
- **On the ratio.** The shift is +0.015 ± 0.015 for Pythia 8 and −0.017 ± 0.023 for CR off (±
  the statistical noise of that response, from 50 resamples of its 20 sub-samples). The term is
  **0.017**.
  - Both shifts are within 1σ of zero, so a generator dependence of the ratio is **not
    resolved** at this statistics. The term is the size statistics can exclude, not a measured
    effect.
  - A more conservative choice, |shift| plus the response noise (about 0.04), would make the
    ratio's systematic 0.054 instead of 0.040. The conclusions below hold either way.
- **History: why 16 runs.** With 8 + 4 runs (the first version of this page) the CR-off shift was
  −0.105 ± 0.045 and the term was 0.105.
  - If the 16-run shift is the run-weighted average, the 12 added CR-off runs imply about
    +0.01 (inferred, not unfolded separately). Against the first 4 runs (noise ±0.045 and
    about ±0.026) that is a 2.3σ difference, so the first value was most likely a fluctuation of
    a small sample.
  - The response noise is now ±0.015 / ±0.023 (it was ±0.020 / ±0.045). It scales with
    1/√(number of runs) as expected.
- **Why the half-rise reacts so strongly.** The shapes move by at most 5% in any region, but the
  half-rise moves by up to 0.11 GeV (4%). The half-rise is where the rising edge crosses half of
  the maximum. A few-% tilt of the edge moves that crossing by a comparable fraction, and the
  ratio of two such crossings doubles the effect.

### Effect on the results

| | before | **with the response-model term** |
|---|---|---|
| half-rise R_L·⟨pT⟩ [GeV] (± stat ± syst) | 2.84 ± 0.02 ± 0.10 / 2.79 ± 0.02 ± 0.05 / 2.75 ± 0.04 ± 0.09 / 2.47 ± 0.10 ± 0.07 | 2.84 ± 0.02 ± **0.12** / 2.79 ± 0.02 ± **0.06** / 2.75 ± 0.04 ± **0.11** / 2.47 ± 0.10 ± **0.13** |
| ratio 700–1000 / 375–450 | 0.868 ± 0.036 ± 0.036 | 0.868 ± 0.036 ± **0.040** |
| unfolded / Pythia 8, R_L < 0.01 | 1.21 ± 0.06 / 1.17 ± 0.07 / 1.18 ± 0.08 / 1.20 ± 0.10 | 1.21 ± 0.09 / 1.17 ± 0.08 / 1.18 ± 0.09 / 1.20 ± 0.10 |

**Do the conclusions hold?**
- **The fixed R_L·pT scale: kept.** 0.868 ± 0.054 (total) against 1.92 for a fixed angle is
  more than 19σ.
  - The fall below 1 (−0.13 ± 0.05) is 2.5σ, as before the response-model term (2.6σ).
  - Pythia 6 (0.917) and Pythia 8 (0.889) are within 0.9σ. Section 1 explains their fall by the
    quark/gluon mix.
  - The detector-level growth (ratio 1.38) is a detector effect, as before.
- **17–21% more small-angle weight than Pythia 8.318: the size is kept, the significance is
  lower.**
  - Per pT bin, the excess is 2.5 / 2.1 / 2.1 / 2.0σ (it was 3.5 / 2.4 / 2.3 / 2.0σ). With the
    raw per-bin envelope instead of the smoothed term, the errors are 0.09 / 0.08 / 0.09 / 0.11.
  - The Pythia 8-like response moves the small-angle region down by 1–5%. The direction is
    toward Pythia 8, but the shift is far smaller than the 17–21%.
  - The pT bins share most systematics, so their significances cannot be combined as
    independent.
- **The agreement with Pythia 6 Z2 at small angle** (0.97–1.00) is unchanged within the larger
  error.

### With all 18 data files (2026-12-24)

`unfold_mod.py --data-files 18` (1,690,984 jets), same SIM, responses and Pythia 8 charged tables.
- The response-model term was **not** recomputed. It is taken from above as √(0.040² − 0.036²) =
  0.017 on the ratio.
- The stopping rule now picks n = 3 for the charged EEC (n = 2 with 3 files) and n = 4 for all PFCs.
  Closure over 30 half splits holds in every bin (half-rise |unfolded − truth| ≤ 0.014 ± 0.04 GeV).

| | 3 files | **18 files** |
|---|---|---|
| half-rise R_L·⟨pT⟩ [GeV] (± stat ± syst, without the response-model term) | 2.84 ± 0.02 ± 0.10 / 2.79 ± 0.02 ± 0.05 / 2.75 ± 0.04 ± 0.09 / 2.47 ± 0.10 ± 0.07 | 2.830 ± 0.007 ± 0.102 / 2.761 ± 0.012 ± 0.065 / 2.696 ± 0.023 ± 0.080 / 2.511 ± 0.048 ± 0.091 |
| ratio 700–1000 / 375–450 | 0.868 ± 0.036 ± 0.040 | **0.887 ± 0.017 ± 0.024** (0.017 before the response-model term) |
| unfolded / Pythia 8, R_L < 0.01 (± total, without the response-model term) | 1.21 / 1.17 / 1.18 / 1.20 | 1.22 ± 0.06 / 1.19 ± 0.06 / 1.18 ± 0.06 / 1.20 ± 0.07 |
| unfolded / Pythia 6, R_L < 0.01 | 0.99 / 0.97 / 0.98 / 1.00 | 1.00 / 0.99 / 0.98 / 1.00 |

- **The ratio is consistent with the 3-file value** (difference +0.019; the samples overlap, so
  this is only indicative) and its statistical error halved.
- **The fall below 1 is now 3.8σ** (−0.113 ± 0.030; it was 2.5σ). Pythia 6 (0.917) is 1.0σ away
  and Pythia 8 (0.889) 0.1σ. Section 1 attributes the fall to the quark/gluon mix.
- The ratio's systematic (0.017 ⊕ 0.017) is now as large as its statistical error. The JES row
  (−0.08 / +0.07 GeV per bin) dominates the per-bin half-rise systematic.
- The small-angle excess over Pythia 8 (18–22%) and the agreement with Pythia 6 are unchanged.
  Their errors are systematic-dominated (statistics already small with 3 files).
- The committed figures of mod_unfolding_results.md stay the 3-file ones; the 18-file run
  rewrites them locally.

### Limitations of the simplified model
- **No dependence on η, on the neighbour's pT or charge, or on pileup** beyond what the SIM
  average contains. Efficiency depends only on pT, ΔR_nn, n₀.₀₁ and GEN-jet pT.
- **Losses are independent given the cell.** The correlation of the losses of a close pair
  (0.27 vs 0.25 at ΔR < 0.002) is not modelled.
- **Fakes** are resampled as a population. Their correlation with specific tracks is only the
  near/far split, and their rate depends on GEN-jet pT only, not on the generator's
  multiplicity.
- **The model is measured and calibrated on Pythia 6 jets.** Where Pythia 8 populates the cells
  differently (density, pT), the model follows the cell values. Effects outside the cells do not
  carry over.
- **Bin-level non-closure against GEANT4** of up to −17% / +20% near the half-rise and +10–25%
  above R_L = 0.3. The term assumes that this non-closure cancels in the generator difference.
- **Only two alternative generator settings** (Pythia 8 Monash, Pythia 8 CR off), with 16 × 50k
  events each. Their response noise (±0.015 and ±0.023 on the ratio) is as large as the shifts,
  so the ratio's term is a statistical bound. Herwig or Sherpa were not used.
- **Jet pT for Pythia 8** is smeared with SIM ratios from GEN pT ≥ 450 GeV for all jets below 550 GeV.

### Reproduction
| check | value |
|---|---|
| tests | `python -m pytest -q tests`: 107 passed (88 before this page) |
| inputs re-made in this container | data: 284059 jets, half-rise 2.94 / 3.25 / 3.67 / 4.57 GeV, data/Pythia 8 0.58 / 0.91 / 1.32. Pythia 8 mod2011: 14785 jets (n_eff 5840), ⟨pT⟩ 447.7. Pythia 8 charged, 4 × 50k: ⟨n⟩ 17.9–18.2 |
| `unfold_mod.py` | half-rise 2.844 / 2.785 / 2.749 / 2.468 GeV, ratio 0.868 ± 0.036 ± 0.036: identical to mod_unfolding_results.md |
| `response_model.py` | numbers above (measurement 8 min, calibration 4 × 8 min, validation 10 min, responses and unfolding about 40 min, 3 workers). Adding the 20 runs `s23*`/`s33*` later: generation 27 min with 4 in parallel, then only their responses and the unfolding are recomputed (cached stages reused). The nominal χ²(n = 2) here is 112.7, not 107.9, because this script draws its own 100 bootstrap replicas (seed 2026, a different sequence). n = 2 is chosen either way |

Outputs: `results/tables/response_model_summary.json` (validation, unfolding, differences) and
`results/tables/response_model_combined.json` (the term and the updated numbers).

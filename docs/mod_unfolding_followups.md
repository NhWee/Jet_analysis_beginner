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
- (3) See [section 3](#3-response-model-dependence).

```bash
# inputs: the 27 SIM files and 3 data files of mod_unfolding_results.md
python src/sim_particles.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --workers 2                      # charged particles per SIM jet, 2 min
for i in 0 1 2 3 4 5 6 7; do s=$((220000 + 100 * i))     # Pythia 8 nominal, 8 x 50k events
  python src/pythia_jets.py --n-events 50000 --seed $s --tag nominal_s$s; done
for i in 0 1 2 3; do s=$((320000 + 100 * i))             # Pythia 8, colour reconnection off
  python src/pythia_jets.py --n-events 50000 --seed $s --tag croff_s$s \
      --set "ColourReconnection:reconnect = off"; done
python src/halfrise_study.py --pythia data/interim/pythia_jets/nominal_s22*.npz \
    --sim-files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 SIM1400:2 SIM1800:2
python src/compare_2201_07800.py --data-files 3
python src/response_model.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
    SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
    --p8cr data/interim/pythia_jets/croff_s32*.npz --workers 2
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

(filled in below)

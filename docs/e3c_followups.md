# Follow-ups to the E3C/E2C slope (CMS 2011A MOD)

[e3c_feasibility.md](e3c_feasibility.md) measured the slope d(E3C/E2C)/d ln R_L of charged particles
(pT > 1 GeV, Σ pT normaliser, contact terms included) with all 18 data files (§6c) and turned it into
an effective Pythia 8 shower coupling (§9). This page checks points left open there.

- **A.** Does the conclusion depend on the fit range (R_L 0.05–0.4)?
- **B.** Pythia 8 prefers a coupling of 0.127 from the slope and about 0.133 from the ratio's value.
  Is that significant, and what causes it?
- **C.** Can the quark/gluon composition effect be seen in the data?
- **E.** Is the jet-to-jet spread of Σ pT / pT_jet in the data like that of Pythia or that of Herwig?
  Not decided: no generator describes the whole spectrum, and the preferred one depends on the range (E3, E4).
- **F.** Why do data and SIM differ at f > 0.9? Mostly because the jet energy correction is 1.2–1.6% larger in data; 15–30% remain unexplained.
- **G.** Does that JEC difference change the E3C/E2C slope? No: +0.12% combined in the realistic case, at most 0.9% in any bin in the worst case.
- **D.** Can a calculation normalised to the jet pT be converted to the Σ pT normaliser, and how much does that depend on the generator?
  Above 450 GeV, Pythia 6 and Pythia 8 differ by less than 1.8% of the slope (D7). Against Herwig 7 the formal verdict is "not resolved": the size differs by about 2%, the shape shows no difference (D9).

An exploratory α_s(m_Z) extraction from the shape of the same ratio is in [alphas_extraction.md](alphas_extraction.md); it ended without a value.

> The coupling on this page is `TimeShower:alphaSvalue` of Pythia 8, a generator parameter. It is
> **not** α_s(m_Z) and is not to be compared with CMS arXiv:2402.13864.

---

## A. Fit range

### A1. Ranges and criteria, fixed before looking at any result (2026-12-24)

This section was committed before the slopes of any other range were computed (see `git log`).

**Why.** The nominal upper end is close to the jet radius (0.5).
- CMS arXiv:2402.13864 (TeX source, read again on 2026-12-24): "Only the perturbative region is used;
  the x_L < 0.234 selection avoids boundary effects of the jet clustering algorithm". The text
  gives no lower end.
- With R = 0.5 instead of 0.4 the same fraction of the jet radius is 0.234 × 0.5 / 0.4 = 0.29.

**Ranges.** The R_L bins are 50 log bins in 10⁻³–1, and a bin is in the fit if its centre is inside.
The nominal "0.05–0.4" therefore covers the bin edges 0.048–0.380. All ranges are given by bin edges.

| name | bin edges | bins | purpose |
|---|---|---|---|
| **N** | 0.048–0.380 | 15 | nominal (§6c, §9) |
| U331 | 0.048–0.331 | 14 | upper end |
| **U288** | 0.048–0.288 | 13 | upper end, **the CMS analogue** (main alternative) |
| U219 | 0.048–0.219 | 11 | upper end |
| U166 | 0.048–0.166 | 9 | upper end, a third of the jet radius |
| L063 | 0.063–0.380 | 13 | lower end |
| L083 | 0.083–0.380 | 11 | lower end |
| L110 | 0.110–0.380 | 9 | lower end |
| B063 | 0.063–0.288 | 11 | both ends |
| B083 | 0.083–0.288 | 9 | both ends |

**For every range:** the data slope with statistical error, all systematic rows of §6b–§6c recomputed
in the same range, the difference to Pythia 6 and Pythia 8, the linear fit's χ² and the curvature, and
the effective coupling. The nominal range stays the nominal one whatever the result.

**Differences between ranges** use the same data. Their errors come from the shared event bootstrap
(statistics), and from each systematic shift applied to both ranges (systematics).

**Criteria.**
1. "Pythia 6 agrees, Pythia 8 is above the data":
   - *holds* if Pythia 6 is within 2σ in all four pT bins, Pythia 8 is above the data in all four, and
     at least two of these differences are ≥ 2σ (stat ⊕ syst). The nominal result fulfils this (2.6 and 2.3σ).
   - *weakened* if the signs are the same but fewer than two bins reach 2σ.
   - *fails* if Pythia 6 is off by more than 2σ in a bin, or Pythia 8 is not above the data in a bin.
2. "Slope to 2–4%, coupling to about 3%": *holds* if the slope error is ≤ 5% in every bin and the
   combined coupling error is ≤ 4%.

### A2. Starting point reproduced (2026-12-24)

- Detector-model calibration: 0.666 / 0.667 and 2.081 / 2.081 (SIM / model), as documented.
- `unfold_e3c.py` and `unfold_e3c_syst.py` with 18 files give the slopes, errors, systematic rows and
  generator differences of §6c exactly, and rewrite the committed figures byte for byte.
- The responses used here come from a faster implementation (`src/jeteec/fastresp.py`). On one SIM
  file they agree with the original functions to 1e-14 (relative).

### A3. Result for criterion 1: Pythia 6 against Pythia 8

Pulls (data − generator) / (stat ⊕ syst) for 375–450 / 450–550 / 550–700 / 700–1000 GeV. Data errors
only, as in §6c.

| range | data slope | data − Pythia 6 (σ) | data − Pythia 8 (σ) | criterion 1 |
|---|---|---|---|---|
| **N** 0.048–0.380 | 0.1962 / 0.1877 / 0.1749 / 0.1581 | +0.2 / +1.3 / +1.1 / +1.1 | −2.6 / −2.3 / −1.8 / −1.4 | holds |
| U331 | 0.1931 / 0.1842 / 0.1729 / 0.1556 | −0.1 / +0.8 / +1.0 / +0.8 | −3.4 / −2.4 / −1.7 / −1.2 | holds |
| **U288** (CMS analogue) | 0.1904 / 0.1831 / 0.1699 / 0.1541 | −0.5 / +0.4 / +0.4 / +0.6 | −4.0 / −2.2 / −2.0 / −1.4 | holds |
| U219 | 0.1870 / 0.1814 / 0.1692 / 0.1486 | −0.9 / −0.1 / +0.1 / −0.4 | −4.2 / −1.1 / −0.8 / −1.8 | weakened |
| U166 | 0.1843 / 0.1808 / 0.1666 / 0.1505 | −1.0 / −0.4 / −0.3 / −0.6 | −3.8 / −1.5 / −0.5 / −1.9 | weakened |
| L063 0.063–0.380 | 0.2008 / 0.1903 / 0.1771 / 0.1599 | +0.6 / +1.6 / +1.7 / **+2.4** | −1.7 / −1.5 / −2.0 / −1.3 | **fails** |
| L083 0.083–0.380 | 0.2046 / 0.1937 / 0.1803 / 0.1622 | +0.6 / **+2.9** / **+2.2** / **+2.1** | −0.9 / −2.1 / −2.1 / −1.3 | **fails** |
| L110 0.110–0.380 | 0.2091 / 0.1967 / 0.1830 / 0.1699 | +1.0 / **+2.5** / +1.8 / **+2.0** | −0.8 / −1.3 / −1.9 / **+0.3** | **fails** |
| B063 0.063–0.288 | 0.1944 / 0.1845 / 0.1711 / 0.1550 | +0.2 / +0.8 / +0.9 / +1.1 | −2.7 / −1.3 / −2.5 / −0.8 | holds |
| B083 0.083–0.288 | 0.1965 / 0.1863 / 0.1734 / 0.1555 | +0.2 / +1.7 / +1.4 / +0.9 | −1.3 / −2.0 / −3.1 / −0.8 | holds |

![range scan](../results/figures/eec_e3c_fit_range.png)

- **Lowering the upper end** to the CMS analogue (0.288) keeps the conclusion.
- **Raising the lower end while keeping 0.380 does not keep it.** Pythia 6 is then too low by more than 2σ in
  one to three bins. Pythia 8 stays above the data in every bin except the last one of L110.
- What survives in all ranges but L110 is "Pythia 8 is above the data". "Pythia 6 agrees" depends on the range.
- **The ratio is not a straight line in ln R_L.** The nominal fit has χ²/ndf = 872/13, 185/13, 45/13 and 34/13
  (statistical errors only). The slope is an average over the range, not a constant of the data.
- The data curve upwards more than Pythia 6 in the nominal range: curvature +0.0165 ± 0.0061, +0.0120 ± 0.0070,
  +0.0104 ± 0.0060, +0.0131 ± 0.0107 against +0.0074, +0.0019, +0.0006, −0.0037. That is 1.4–1.6σ per bin.
  It goes with the pattern above, but no cause was tested. The upper ranges end near the jet radius, where a boundary
  effect is possible (hypothesis).

### A4. Result for criterion 2: precision and effective coupling

8 template runs per coupling value. The nominal range gives 0.1270 ± 0.0040, the value of §9, and the per-bin values of §9.

| range | slope error, per bin | effective coupling, 4 bins | minus nominal | criterion 2 |
|---|---|---|---|---|
| N 0.048–0.380 | 2.6 / 2.0 / 3.2 / 4.4% | 0.1270 ± 0.0040 (3.2%) | – | holds |
| U331 0.048–0.331 | 2.4 / 2.1 / 3.1 / 4.9% | 0.1263 ± 0.0039 (3.1%) | −0.0006 ± 0.0009 | holds |
| U288 0.048–0.288 | 2.1 / 2.4 / 3.5 / 5.0% | 0.1253 ± 0.0040 (3.2%) | −0.0012 ± 0.0021 | fails |
| U219 0.048–0.219 | 2.3 / 4.6 / 5.8 / 5.8% | 0.1225 ± 0.0056 (4.6%) | −0.0026 ± 0.0049 | fails |
| U166 0.048–0.166 | 2.9 / 4.0 / 6.0 / 7.1% | 0.1215 ± 0.0067 (5.5%) | −0.0045 ± 0.0055 | fails |
| L063 0.063–0.380 | 3.4 / 2.5 / 3.0 / 3.1% | 0.1285 ± 0.0043 (3.3%) | +0.0013 ± 0.0015 | holds |
| L083 0.083–0.380 | 4.7 / 1.9 / 2.9 / 4.5% | 0.1293 ± 0.0044 (3.4%) | +0.0021 ± 0.0026 | holds |
| L110 0.110–0.380 | 3.9 / 2.5 / 3.9 / 6.7% | 0.1301 ± 0.0051 (3.9%) | +0.0034 ± 0.0048 | fails |
| B063 0.063–0.288 | 2.8 / 3.1 / 3.4 / 5.0% | 0.1268 ± 0.0046 (3.7%) | +0.0003 ± 0.0024 | holds |
| B083 0.083–0.288 | 4.5 / 2.3 / 3.2 / 8.0% | 0.1283 ± 0.0044 (3.4%) | +0.0011 ± 0.0032 | fails |

- Three ranges miss the 5% slope limit in the last pT bin only: U288 (5.01%), L110 (6.7%) and B083 (8.0%). U288 misses
  it by a hair; the criterion was fixed beforehand, so it is still counted as failed. U219 and U166 miss both limits.
- The coupling error is 3.1–3.9% in all ranges that reach at least 0.288, so "about 3%" holds there. It grows to 4.6% and
  5.5% when the upper end drops to 0.219 and 0.166.
- **The coupling does not depend significantly on the range.** The largest shift is −0.0045 ± 0.0055, and every shift is within
  1σ of zero (shared bootstrap and systematics). It rises steadily as the range moves to larger R_L, from 0.1215 to 0.1301.
- All ranges prefer a coupling below the default 0.1365. The distance is 2.4σ in the nominal range and 1.3σ in L110.

### A5. Conclusion

- "**Pythia 8 is above the data**, and prefers a smaller shower coupling, about 0.127" survives the range check, with
  less significance at large R_L.
- "**Pythia 6 agrees**" holds for the nominal range and for a lower upper end. It fails when the fit starts at
  R_L ≥ 0.063 and ends at 0.380. It must be quoted together with the range.
- "Slope to 2–4%, coupling to about 3%": the coupling part holds for upper ends ≥ 0.288. The slope part holds in the
  first three pT bins there; the last bin has 3.1–8.0%.

Reproduce: `python src/e3c_fit_range.py` (inputs: see [Reproduction](#reproduction)).

---

## B. Value against slope

### B1. Criterion, fixed before the errors of the value were computed (2026-12-24)

- a_value is the coupling for which the Pythia 8 templates reproduce the mean ratio over R_L 0.05–0.4,
  a_slope the one for the slope (§9 of [e3c_feasibility.md](e3c_feasibility.md)). Both get statistical, systematic, and
  template errors.
- Their difference is formed inside every data replica, systematic shift, response sample and template
  replica, so its error contains all correlations.
- **Significant** means |a_value − a_slope| ≥ 2σ for the four pT bins combined. Below that, the
  mismatch counts as not established and the candidate causes are listed only briefly.

### B2. Result: 1.8σ, not significant by the criterion

| | 375–450 | 450–550 | 550–700 | 700–1000 | 4 bins |
|---|---|---|---|---|---|
| a_value | 0.1319 ± 0.0028 | 0.1335 ± 0.0032 | 0.1341 ± 0.0040 | 0.1336 ± 0.0041 | **0.1330 ± 0.0030** |
| a_slope (§9) | 0.1251 ± 0.0043 | 0.1276 ± 0.0033 | 0.1277 ± 0.0051 | 0.1278 ± 0.0072 | **0.1270 ± 0.0040** |
| a_value − a_slope | +0.0068 ± 0.0024 | +0.0059 ± 0.0032 | +0.0064 ± 0.0066 | +0.0058 ± 0.0069 | **+0.0062 ± 0.0034** |
| pull | +2.9 | +1.9 | +1.0 | +0.8 | **+1.8** |

![value and slope](../results/figures/eec_e3c_value_slope.png)

- The errors contain statistics, all systematic rows, template statistics and the linear/quadratic difference. The
  largest one is the response model.
- **The mismatch is not established.** Two caveats, both against reading this as "no mismatch":
  - The first pT bin alone gives 2.9σ, and all four bins have the same sign and size.
  - The combination uses the more conservative of two bin-to-bin correlations, as §9 does: every systematic with the same sign
    in all bins (±0.0033). With the signs as found, which change from bin to bin for the response model, the
    data error is ±0.0014 and the difference would be above 3σ. Which one is right is not known.
- The size does not depend on the range: +0.0060 to +0.0091 in the ten ranges of part A, 1.1–1.9σ each.

### B3. Candidate causes, briefly

- **Contact terms (i, i, j): the value gets its coupling dependence from them.**
  - Without them, the mean ratio of the Pythia 8 templates hardly changes with the coupling
    (d ln value / d ln a = −0.01 / +0.01 / +0.04 / +0.08). The contact part alone has −0.61 to −0.73.
    a_value is therefore a statement about the contact terms.
  - In the data the distinct triples are lower than in Pythia 8 by 0.023–0.028 (1.0–1.8σ) and the contact terms are higher
    by 0.026–0.033 (1.1–2.5σ). The two nearly cancel in the sum. No single coupling does both.
  - The slope without contact terms gives 0.1317 ± 0.0056. That is closer to a_value, but also within 1σ of 0.1270.
- **Quark/gluon fraction: not a cause.** Changing it by 0.05 moves a_value by 0.004–0.005 and a_slope by 0.003–0.004, in the same
  direction. Removing the difference would need a change by −0.45 or more in every pT bin, which is not plausible.
- **Normalisation to the jet pT instead of Σ pT: no answer possible.** The central values then agree (a_value 0.1285 / 0.1279 / 0.1274 /
  0.1258, a_slope 0.1268 / 0.1248 / 0.1278 / 0.1284). But the 3% jet energy scale enters the value directly, and a_value has an
  error of ±0.023–0.030, about four times the mismatch. The data are corrected bin by bin here, with the main errors only.
- **Fit range: not a cause** (B2).
- **Hadronisation: not tested further**, because the mismatch is not established. The contact terms measure how the energy is shared
  between hadrons, so hadronisation remains a plausible hypothesis.

### B4. Pythia 6 in value and slope together

| data − generator, value | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| Pythia 6 | −0.028 (−7.0σ) | −0.030 (−7.4σ) | −0.031 (−6.5σ) | −0.031 (−7.7σ) |
| Pythia 8 | +0.005 (+1.2σ) | +0.003 (+0.6σ) | +0.005 (+0.9σ) | +0.003 (+0.7σ) |

- **Pythia 6 matches the slope but not the value.** Its ratio is 2.2–2.3% too high in every bin.
- **Pythia 8 matches the value but not the slope** (−2.4 / −1.9 / −1.6 / −1.3σ, here with the Monte Carlo error included).
- Neither generator describes both. "Pythia 6 agrees with the data" is a statement about the slope only.

---

## C. Quark/gluon composition in the data

### C1. Groups and criterion, fixed before unfolding any group (2026-12-24)

- Known at this point: generator-level quark fractions from 3 Pythia 8 runs. They rise by about
  0.3 from |η| < 0.5 to 1.5–1.9, and do not differ between the leading and the second jet.
- **Main comparison: |η| < 0.5 against 1.0–1.9.** Cross-checks: 0–0.5 against 1.5–1.9, 0–1.0 against 1.0–1.9.
- **Detectable** means that the expected composition effect is ≥ 3 times the expected error (data statistics ⊕
  non-cancelling systematics) for the four pT bins combined. Otherwise part C stops there.
- Each |η| group gets its own response, because the tracking efficiency depends on |η|.
- A composition effect is claimed only if the difference has the predicted sign and size, and if the
  flavour-fixed differences between the groups in both generators are small compared with it.

### C2. What the generators predict

All 27 SIM files (Pythia 6, `hard_pid`) and 8 Pythia 8 runs (hard-parton tag), generator level. "Composition" is the
difference that two groups have when both are built from the same quark-jet and gluon-jet correlators
and differ only in the quark fraction.

| quark fraction | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| Pythia 6, \|η\| < 0.5 | 0.461 | 0.491 | 0.555 | 0.640 |
| Pythia 6, 1.0–1.5 | 0.662 | 0.707 | 0.772 | 0.841 |
| Pythia 6, 1.5–1.9 | 0.799 | 0.830 | 0.880 | 0.928 |
| Pythia 8, \|η\| < 0.5 | 0.453 | 0.487 | 0.529 | 0.611 |
| Pythia 8, 1.0–1.5 | 0.600 | 0.664 | 0.726 | 0.801 |
| Pythia 8, 1.5–1.9 | 0.735 | 0.790 | 0.842 | 0.917 |

|η| < 0.5 minus 1.0–1.9:

| | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| quark fraction, Pythia 6 / 8 | −0.242 / −0.185 | −0.247 / −0.207 | −0.237 / −0.218 | −0.210 / −0.201 |
| slope, Pythia 6: total | +0.0215 ± 0.0016 | +0.0203 ± 0.0017 | +0.0225 ± 0.0023 | +0.0198 ± 0.0036 |
| slope, Pythia 6: composition | +0.0228 | +0.0223 | +0.0218 | +0.0189 |
| slope, Pythia 6: quark jets only | −0.0046 ± 0.0022 | −0.0022 ± 0.0024 | −0.0034 ± 0.0026 | −0.0004 ± 0.0039 |
| slope, Pythia 6: gluon jets only | +0.0023 ± 0.0026 | −0.0015 ± 0.0030 | +0.0095 ± 0.0045 | +0.0079 ± 0.0068 |
| slope, Pythia 8: composition | +0.0178 | +0.0197 | +0.0218 | +0.0194 |
| half-rise [GeV], Pythia 6: total | +0.52 ± 0.03 | +0.51 ± 0.03 | +0.38 ± 0.04 | +0.32 ± 0.05 |
| half-rise [GeV], Pythia 6: composition | +0.52 | +0.50 | +0.41 | +0.32 |

- **In Pythia 6 the composition explains the whole difference between the groups**, for the slope and for the half-rise. What
  remains at fixed flavour is small (quark jets −0.0032 ± 0.0013, gluon jets +0.0029 ± 0.0018 for the
  slope, four bins combined).
- Pythia 8 agrees within its larger errors (quark jets −0.0072 ± 0.0038, gluon jets −0.0059 ± 0.0050).
- **Leading against second jet is useless for this**: the quark fractions differ by at most 0.03 (Pythia 6) and
  0.01 (Pythia 8), and the composition effect on the slope is ≤ 0.0023. The flavour-fixed difference is larger than that.

### C3. Data with the original Pythia 8 runs: not sensitive enough (superseded by C5)

Each |η| group is unfolded with its own response. "Coherent": each systematic acts on both groups
together. "Independent": tracking, jet pT scale and resolution act on each group separately.

| four pT bins combined | data | expected from composition, Pythia 6 / 8 | expected / error |
|---|---|---|---|
| **slope, 0–0.5 vs 1.0–1.9 (main)** | **+0.013 ± 0.001 (stat) ± 0.010** | +0.022 / +0.019 | **2.2 / 1.9** |
| slope, 0–1.0 vs 1.0–1.9 | +0.012 ± 0.001 ± 0.006 | +0.019 / +0.016 | 3.1 / 2.6 |
| slope, 0–0.5 vs 1.5–1.9 | +0.019 ± 0.003 ± 0.021 | +0.032 / +0.030 | 1.5 / 1.4 |
| half-rise [GeV], main, coherent | +0.26 ± 0.13 | +0.48 / +0.49 | 3.6 / 3.7 |
| half-rise [GeV], main, independent | +0.23 ± 0.24 | +0.46 / +0.49 | 1.9 / 2.1 |

- **The main comparison misses the criterion (≥ 3), so part C stops here: no composition effect is claimed.**
- The half-rise passes only if the scale and tracking errors cancel completely between the groups. This is not known,
  so it does not count as a detection. Its value is 2.0σ from zero and 1.7σ below the expectation in that case.
- All four pT bins of the main comparison have the predicted sign: +0.0175 / +0.0111 / +0.0056 / +0.0136. The
  combined value agrees with the prediction (0.9σ) and with zero (1.3σ).

**What limits it is the simulation, not the data.**
- The statistical error of the data is 0.001. The tracking rows cancel to ≤ 0.0002, and the jet energy scale row is 0.002–0.004.
- The response-model row is 0.008–0.015. It is the data unfolded with Pythia 8 or CR-off responses, from
  8 and 4 runs of 50,000 events, now split by |η|. The Monte Carlo statistical error of these shifts is 0.004–0.008
  (Pythia 8) and 0.005–0.011 (CR off), so the row is only 0.0–2.2 times its own error.
- More Pythia 8 events for these responses could therefore make the test possible. The central values would not move, because they use
  the GEANT4 response. Whether the row really shrinks is not known until it is done.

### C4. More Pythia 8 events for the response model: plan fixed before running (2026-12-25)

- **Sample:** 24 default runs (`s22*`, `s23*`, `s24*`, 8 each) instead of 8, and 24 CR-off runs (`s32*` 4, `s33*` 12, `s34*` 8)
  instead of 4, each with 50,000 events. The size is final: no runs are added after looking at the result.
- **What changes:** only the response-model row of the |η| groups, and the Pythia 8 prediction (24 default runs). The central
  values, the statistics and the other rows must stay identical. Parts A and B keep the original runs.
- **Rules, as before:** the main comparison is the slope of |η| < 0.5 against 1.0–1.9, four pT bins combined. It is *detectable* if the
  composition effect expected from Pythia 6 and from Pythia 8 is both ≥ 3 times the error, with tracking,
  jet pT scale and resolution treated as independent between the groups.
- **An effect is claimed** only if it is detectable, the data difference is ≥ 2σ from zero, and it is within 2σ of both predictions.
- The half-rise and the other two group pairs are cross-checks and cannot replace the main comparison.

### C5. Result with 24 + 24 runs: the effect is seen, at 3.1σ

| slope, four pT bins combined, independent errors | data | expected from composition, Pythia 6 / 8 | expected / error | data − expected |
|---|---|---|---|---|
| **0–0.5 vs 1.0–1.9 (main)** | **+0.0145 ± 0.0047 (3.1σ)** | +0.0224 / +0.0189 | **4.8 / 4.0** | −1.7σ / −0.9σ |
| 0–1.0 vs 1.0–1.9 | +0.0116 ± 0.0045 (2.6σ) | +0.0195 / +0.0165 | 4.3 / 3.7 | −1.8σ / −1.1σ |
| 0–0.5 vs 1.5–1.9 | +0.0265 ± 0.0078 (3.4σ) | +0.0326 / +0.0287 | 4.2 / 3.7 | −0.8σ / −0.3σ |

Main comparison per bin: +0.0175 ± 0.0039 / +0.0111 ± 0.0071 / +0.0056 ± 0.0083 / +0.0136 ± 0.0175.

![quark/gluon split](../results/figures/eec_e3c_qg_split.png)

- **All rules of §C4 are met.** Jets at small |η| have a steeper E3C/E2C slope than jets at larger |η|, with the sign and
  size expected from their larger gluon fraction. The three group pairs share jets and are not independent confirmations.
- At fixed flavour the generators leave −0.0039 ± 0.0015 (quark jets) and +0.0027 ± 0.0019 (gluon jets) in Pythia 6, and −0.0032 ± 0.0027 and
  −0.0023 ± 0.0029 in Pythia 8. This is small compared with the composition effect.
- The response-model row of the main comparison went from +0.0080 / +0.0089 / −0.0121 / −0.0150 to −0.0007 / +0.0054 / −0.0061 / −0.0149.
  Most of the earlier row was Monte Carlo noise, except in the last bin.

**How solid it is**
- **The evidence comes mostly from the first pT bin** (4.5σ, weight 0.64). The other three bins together give +0.0092 ± 0.0080 (1.2σ).
- The weights are 1/error², so they changed with the new errors. The per-bin values did not change, but the combined value moved from
  +0.0129 to +0.0145. With the weights of C3 the result is +0.0129 ± 0.0061 (2.1σ, expected / error 3.6 / 3.1), and the
  rules are still met. With equal weights it is +0.0119 ± 0.0082 (1.5σ, 2.6 / 2.4), and they would not be.
- Adding the remaining Monte Carlo error of the response-model row gives ±0.0051 (2.9σ).
- The half-rise has the predicted sign but confirms nothing: +0.20 ± 0.24 GeV against +0.45 (independent errors).
- One more row than planned changed: the prior row also uses the Pythia 8 shape (≤ 0.0013 before, ≤ 0.0008 now).
  Statistics and all other rows are identical.
- This is a consistency test. It is not a measurement of the quark fraction, and an |η| effect that both generators miss
  would look the same.

**Limitations.** The simplified detector model has no η dependence. SIM jets are grouped by reconstructed
|η|, Pythia 8 jets by generated |η|.

---

## D. Converting the normaliser: jet pT to Σ pT

### D1. Definitions and criteria, fixed before any conversion factor was computed (2026-12-25)

**Why.** The measurement uses z = pT / Σ pT (selected charged particles). Existing calculations divide by the jet or total energy
([e3c_feasibility.md](e3c_feasibility.md) §7, item 3). If the conversion between the two can be taken from a generator, and
depends little on which one, such a calculation could still be used. The target for the theory error is about 2.6% of the slope
(3.2% on the shower coupling times d ln slope / d ln a = 0.82).

This is a generator study. It is not a theory calculation and not an α_s extraction.

**Conversion factor**, per R_L bin and jet-pT bin, generator level, charged pT > 1 GeV, contact terms included:

> C(R_L) = (E3C/E2C with Σ pT) / (E3C/E2C with jet pT)

**The jet pT is the same quantity in both generators** (checked on particles before computing any C):

| | Pythia 6 (MOD SIM, GEN) | Pythia 8 (`pythia_jets.py`) |
|---|---|---|
| jet pT | matched GEN jet; equals the vector sum of all stored GEN particles, ratio 1.00000 ± 0.00000 (SIM170) | anti-kT jet of all visible particles, equal to their vector sum |
| neutral particles | included (γ 28%, K0L 4.2%, n 6.3% of the jet pT) | included (27%, 4.3%, 6.3%) |
| neutrinos | not included | not included |
| K0S, Λ | decayed: mass peaks of 0.58 K0S → ππ and 0.26 Λ → pπ per jet | decayed: 0.62 and 0.24 |
| particle threshold in the jet pT | none | pT > 0.2 GeV |

- The 0.2 GeV threshold lowers the jet pT by 0.07% (measured on Pythia 6). As a check, Pythia 6 is also evaluated
  with this threshold.
- MOD SIM jets are selected at reconstructed pT > 375 GeV, so the bin 375–450 GeV lacks jets that were reconstructed too low.
  Check: the same loss is imitated one bin higher (450–550 GeV, reconstructed pT > 450 GeV) and the change of C is quoted.
  If that change is as large as the Pythia 6–8 difference in the first bin, the first bin cannot be attributed to the generator.

**Two versions of the slope**, never mixed. With the jet pT the whole ratio is multiplied by about f = Σ pT / pT_jet ≈ 0.6, so
the slope shrinks with it even if the shape is unchanged.
1. *With size*: slope of C · R_jet.
2. *Shape only*: every ratio is divided by its own plain mean over the bins of the fit range before the fit. CMS leaves the size
   of the theory free in each pT bin and uses only the shape.

**Generator dependence.** C of generator A is applied to the jet-pT ratio of generator B, and the slope is compared with B's own
Σ pT slope: δ(A→B) = slope(C_A · R_jet,B) / slope(R_Σ,B) − 1. All ordered pairs of Pythia 6 (27 SIM files), Pythia 8 default (8 runs)
and Pythia 8 CR off (4 runs).

**Coupling dependence.** C of the default coupling is applied to the jet-pT ratios of the templates × 0.8–1.2 (§9, 8 runs each).
The converted templates replace the true ones in the fit of the effective coupling. The bias is the difference of the two results,
for the unfolded data and for true couplings of × 0.8–1.2.

**Quark/gluon.** C for quark and for gluon jets, and the shift of the converted slope when the quark fraction assumed in C is wrong by 0.05.

**Fit ranges:** N (0.048–0.380) and U288 (0.048–0.288) of part A, and no others. The fit weights are the bootstrap errors of the
unfolded data ratio (§9), the same for every curve.

**Errors.** Event bootstrap, 200 replicas. Both normalisers use the same event weights, so their correlation is kept.

**Verdict**, separately for the two versions and the two ranges, from the largest |δ| over the four pT bins and all pairs:

| largest \|δ\| | verdict |
|---|---|
| ≤ 0.9% (a third of 2.6%) | conversion error negligible |
| 0.9–2.6% | usable, but needs an error term |
| > 2.6% | method not suitable |

- The same is done with the upper limit \|δ\| + 1.96 σ. If it falls in a worse class, the verdict is quoted as "not resolved" between the two.
- A pair with \|δ\| < 2σ in a bin is called "not distinguished" there, and the limit is given.
- The largest of many noisy numbers is biased upwards. The mean over the four pT bins with the weights of §9 (0.26 / 0.46 / 0.19 / 0.09)
  is quoted next to it. It does not decide the verdict.
- The coupling bias is judged against the total error of the measurement, 0.0040.

**Known beforehand:** f ≈ 0.6; the jet-pT couplings of part B3; the slopes of §3 and §9. Not known: C itself or its slope in any sample.

**Limitation known beforehand.** Pythia 6 and Pythia 8 both use string hadronisation. Their difference can be smaller than the real model
dependence.

### D2. Inputs reproduced (2026-12-25)

- Fit weights: rebuilt from the GEANT4 response of the 27 SIM files and the 18 data files, without the detector model. The data slope
  comes out as 0.1962 ± 0.0004 / 0.1877 ± 0.0005 / 0.1749 ± 0.0013 / 0.1581 ± 0.0026, as in §6c. They are therefore the weights of §9.
- Σ pT slopes: Pythia 8 0.2097 / 0.1965 / 0.1846 / 0.1680, identical to §9. Pythia 6 0.1952 / 0.1831 / 0.1687 / 0.1502 with these
  weights; with its own weights it agrees with §3 to 0.0006.
- GEN jet pT = vector sum of all GEN particles holds for every one of the SIM jets used (checked to 10⁻³ while running).
- C from the separate implementation `jeteec.e3c` with `norm="jet_pt"` agrees to 4 × 10⁻¹⁵ (one run, first pT bin).

### D3. Result with the rules of §D1

![normaliser conversion](../results/figures/eec_e3c_norm_conversion.png)

**What the conversion does.** C rises from about 1.42 to 1.50 over the fit range, so it is not only a change of size.

| effect of C on the slope, range N | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| Pythia 6, slope with jet pT | 0.1072 | 0.0993 | 0.0917 | 0.0819 |
| Pythia 6, slope with Σ pT | 0.1952 | 0.1831 | 0.1687 | 0.1502 |
| with size, Pythia 6 | +82.1 ± 0.9% | +84.4 ± 1.0% | +83.9 ± 1.4% | +83.4 ± 2.0% |
| with size, Pythia 8 | +79.4 ± 2.5% | +77.7 ± 2.8% | +77.4 ± 4.0% | +93.5 ± 7.8% |
| **shape only**, Pythia 6 | +23.8 ± 0.6% | +25.3 ± 0.7% | +24.6 ± 0.9% | +24.2 ± 1.3% |
| **shape only**, Pythia 8 | +22.3 ± 1.7% | +20.8 ± 1.9% | +20.5 ± 2.8% | +31.0 ± 5.4% |

Even with a free size, a jet-pT calculation cannot be compared directly with the Σ pT slope: the shape changes by about 24%.

**Generator dependence δ(A→B)**, in % of the slope, range N, with size. The reverse directions agree with the opposite sign.

| | 375–450 | 450–550 | 550–700 | 700–1000 | mean | χ²/4 (p) |
|---|---|---|---|---|---|---|
| Pythia 8 → Pythia 6 | +0.6 ± 1.2 | −1.3 ± 1.5 | −0.9 ± 2.2 | +7.6 ± 3.5 | +0.05 ± 0.95 | 6.0 (0.20) |
| CR off → Pythia 6 | +3.1 ± 2.5 | −2.5 ± 2.3 | +5.0 ± 2.7 | −5.3 ± 4.0 | +0.1 ± 1.4 | 7.8 (0.10) |
| CR off → Pythia 8 | +2.3 ± 2.5 | −1.1 ± 2.5 | +5.3 ± 3.2 | −11.3 ± 4.5 | +0.1 ± 1.4 | 10.1 (0.04) |

| | largest \|δ\| | + 1.96 σ | verdict by the rule |
|---|---|---|---|
| N, with size | 11.3% | 20.1% | not suitable |
| N, shape only | 12.3% | 21.1% | not suitable |
| U288, with size | 7.5% | 18.0% | not suitable |
| U288, shape only | 8.8% | 19.3% | not suitable |

- **By the rule fixed in §D1 the verdict is "not suitable" in all four cases. The test had no power to give another answer.** If the true
  differences were zero, the largest of these |δ| would have a median of 5–6% and would exceed 2.6% with a probability of 97–99.5%
  (bootstrap replicas centred on zero). The rule used the largest of 24 noisy numbers without checking their expected errors first.
- **The data of this section therefore do not show that the method fails, and do not show that it works.** Pythia 6 and Pythia 8 are not
  distinguished in the first three bins; 95% limits \|δ\| < 3.0 / 4.2 / 5.2%. The last bin has 2.2σ and a limit of 14.5%.
  Pythia 8 default → CR off has 2.5–2.8σ in the same bin and with the same sign, so the default runs are the outlier there. No other entry reaches 2σ, and none does in U288.
- The mean over the bins is compatible with zero: Pythia 8 → 6 +0.05 ± 0.95% with size and +0.24 ± 0.95% for the shape (95% limits 1.9 and 2.1%).
  Bins with opposite signs cancel in it.

**Coupling dependence.** Effective coupling of the data from the templates × C(default), minus the one from the true Σ pT templates:

| in units of 10⁻⁴ | 375–450 | 450–550 | 550–700 | 700–1000 | mean |
|---|---|---|---|---|---|
| N, with size | +4 ± 16 | +11 ± 17 | +11 ± 21 | −112 ± 55 | **−2 ± 11** |
| N, shape only | +12 ± 12 | +14 ± 13 | +12 ± 17 | −82 ± 40 | **+4 ± 9** |
| U288, with size | −7 ± 19 | +21 ± 21 | −5 ± 24 | −40 ± 55 | **+3 ± 13** |
| U288, shape only | +4 ± 14 | +22 ± 16 | −0 ± 19 | −27 ± 40 | **+9 ± 10** |
| N, with size, C of Pythia 6 | +22 ± 14 | −10 ± 14 | +2 ± 16 | −25 ± 36 | **−1 ± 9** |

- The mean bias is not distinguished from zero; its 95% limit is 0.0024 with size and 0.0022 for the shape (N), against a total error of 0.0040.
- For true couplings × 0.8 and × 1.2 the mean bias is −0.0019 ± 0.0016 and +0.0036 ± 0.0013 with size, and 0.0000 ± 0.0012 and +0.0013 ± 0.0011 for the shape.

**Quark/gluon.** C differs strongly between the flavours, but the mixture hardly matters.
- It raises the slope of quark jets by 97 ± 1% and of gluon jets by 74 ± 1% (Pythia 6, with size; shape only 36% and 16%; Pythia 8 agrees within errors).
- A quark fraction wrong by 0.05 changes the converted slope by ≤ 0.3% in every bin (Pythia 6: −0.04 to −0.28% with size, −0.07 to +0.13% for the shape).
- The inclusive C applied to pure quark or pure gluon jets of Pythia 6 is wrong by +2.1 ± 0.3% and −0.4 ± 0.2% (mean over the bins, with size).

**Checks.**
- Jet pT with the 0.2 GeV threshold of Pythia 8: ≤ 0.2%.
- Imitated loss of low-reconstructed jets (18% of the jets, 450–550 GeV): −1.3 ± 0.2% with size, −1.6 ± 0.2% for the shape.
  This is not smaller than the Pythia 6–8 difference in the first bin. By §D1 **the first bin cannot be attributed to the generator.**
- Errors: the 8 single default runs scatter as the bootstrap says (χ² 9.3 / 7.9 / 2.2 / 6.4 for 7 each).

### D4. Added after seeing D3: C averaged over the five couplings

This does not change the verdict. It uses the 40 template runs instead of 8: the five couplings are symmetric around the default, so a
linear dependence of C on the coupling cancels in the mean.

| δ in %, range N | 375–450 | 450–550 | 550–700 | 700–1000 | mean |
|---|---|---|---|---|---|
| mean C → Pythia 6, with size | +2.4 ± 0.7 | −0.2 ± 0.7 | −0.0 ± 1.0 | +0.1 ± 1.6 | +0.5 ± 0.5 |
| mean C → Pythia 6, shape only | +2.6 ± 0.7 | −0.2 ± 0.7 | +0.1 ± 1.0 | −0.0 ± 1.6 | +0.6 ± 0.5 |

- **The 7.6% of the last bin disappears** (+0.1 ± 1.6%). It was mostly a fluctuation of the 8 default runs.
- In the bins 450–550 and 550–700 GeV the 95% limits are 1.7% and 2.0%, inside "usable with an error term". In the last bin it is 3.2%, still open.
- The first bin has +2.4 ± 0.7% (3.5σ). The imitated selection loss has the same sign and gives 1.3–1.6%. Whether it explains all of it
  is not known, because the lost jets are not in the MOD files.
- U288 gives the same picture (+2.6 ± 0.8 / −0.1 ± 0.9 / −0.3 ± 1.1 / +0.7 ± 1.9 with size; limits 1.9% and 2.5% in the two middle bins).
- Coupling bias for the data with this C: **−0.0009 ± 0.0004 with size, −0.0003 ± 0.0003 for the shape** (N), and −0.0009 ± 0.0005 and −0.0002 ± 0.0003 (U288).
  With size the bias is about 10 ± 4% of the distance between the true coupling and the one at which C was made. It is about a quarter of the
  total error of 0.0040 and could be removed by iterating C. For the shape no bias is seen.

### D5. Conclusion of D3–D4 (generator dependence superseded by D7)

- **The conversion is a large correction**: it raises the slope by about 80%, or 24% if only the shape is used.
- **Its generator dependence is not established at the level that was asked for.** The formal verdict is "not suitable", from a test that could not
  have passed. The better, later estimate gives limits of 2% (N) and 2.5% (U288) between Pythia 6 and Pythia 8 for 450–700 GeV, with nothing distinguished from zero.
  It is a reason to repeat the test, not a result that replaces the verdict.
- **The coupling dependence is not a problem** at the present precision, least of all for the shape.
- **A decisive test needs more events.** Scaling the errors of D3: about 70 default runs instead of 8 bring the last bin to 1.2%, enough to separate 2.6%.
  Reaching 0.9% in every bin would take several hundred runs or a sample biased to high pT. The criterion should then be a joint test (χ²
  or the mean with its limit), with the expected power computed beforehand, and the reconstructed-pT selection of the first bin must be matched.

**Limitations**
- **Pythia 6 and Pythia 8 both use string hadronisation.** Their difference can be smaller than the real model dependence, so even a perfect agreement would be
  only a lower bound. A cluster model (Herwig) is the test that matters most.
- Herwig 7.3.0 and Sherpa 3.0.0 exist as conda-forge packages for linux-64, and the channel can be reached from this environment (package index read on
  2026-12-25). Nothing was installed or run.
- C converts only the normaliser. It starts from a calculation for *charged particles with pT > 1 GeV* divided by the jet pT. The step from
  all particles to these is not included and was not tested.
- CR off has only 4 runs. Its errors are the largest.
- This is a generator study. It is not a theory calculation and not an α_s extraction.

### D6. More Pythia 8 runs: plan and criteria fixed before running (2026-12-25)

**Sample.** 62 new default runs of 50,000 events: `s230000`–`s230700`, `s240000`–`s240700` (the runs of §C4) and `s250000`–`s254500`, steps of 100.
- The verdict uses **only these 62 runs**, because the first 8 (`s22*`) and their 2.2σ in the last bin are already known. All 70 together are quoted next to it.
- The number is final. No runs are added after looking at the result. Pythia 6, the fit weights, both ranges and both versions stay as in §D1.
- C of a new run has not been looked at. (The runs of §C4 were used before for the Σ pT slope of the |η| groups only.)

**Quantity.** δ(Pythia 8 → Pythia 6) in the three bins 450–550, 550–700 and 700–1000 GeV, and their mean m with the weights of §9 (0.46 / 0.19 / 0.09,
renormalised). The combined slope or coupling is made with such weights, so m is the error that a wrong C would cause there.
- **The first bin is not in the verdict.** Pythia 6 lacks the jets with reconstructed pT < 375 GeV: 47% at the threshold, 5% at 413 GeV, below 2% above 428 GeV
  (read off one bin higher). It is quoted, and tested with 430–450 GeV, where the loss is small, in both generators.

**Verdict**, for each version and range:

| condition | verdict |
|---|---|
| \|m\| + 1.96 σ ≤ 0.9% | negligible |
| ≤ 2.6% | usable, but needs an error term |
| \|m\| − 1.96 σ > 2.6% | not suitable |
| otherwise | not resolved |

- The bins must agree with each other: if the χ² of the three δ around their inverse-variance mean has p < 0.05 (2 degrees of freedom), or one bin has
  \|δ\| − 1.96 σ > 2.6%, "negligible" and "usable" are replaced by "not resolved". This prevents a cancellation from passing.
- The overall verdict is the worst of the four cases (not suitable, then not resolved, usable, negligible).

**Expected power**, from the replicas of D3 with the Pythia 8 part scaled by 8/62 (their scatter only, not their central values):

| | σ per bin, 450–550 / 550–700 / 700–1000 | σ of m | chance of \|m\| + 1.96 σ ≤ 2.6% if the truth is 0 / 1 / 2 / 2.6% |
|---|---|---|---|
| N | 0.7 / 1.0 / 1.5% | 0.52% | 99.8 / 87 / 21 / 2.5% |
| U288 | 0.8 / 1.1 / 1.7% | 0.61% | 98 / 75 / 17 / 2.5% |

- The agreement condition lowers the first number by up to 5 points per case.
- "Negligible" cannot be reached: 1.96 σ is already 1.0–1.2%.
- **D5 was too optimistic about the last bin.** Its error also has a Pythia 6 part (0.9–1.0%), which more Pythia 8 runs do not reduce. The bin alone
  will reach about 1.5%, not 1.2%.

**Also quoted, without deciding the verdict:** the coupling bias with C of the 62 runs, and CR off (still 4 runs) against them. String hadronisation in both generators remains the main
limitation: a good result would only cover the differences between Pythia 6 and Pythia 8.

### D7. Result with the 62 new runs: usable, but needs an error term (2026-12-25)

All 62 runs were made, none failed, none was added or dropped, and the rules of §D6 were applied unchanged.

**Verdict quantity**, δ(Pythia 8 → Pythia 6) in %, statistical errors:

| case | 450–550 | 550–700 | 700–1000 | mean m | \|m\| + 1.96 σ | p (bins agree) | verdict |
|---|---|---|---|---|---|---|---|
| N, with size | −0.04 ± 0.68 | +0.93 ± 0.91 | −1.58 ± 1.27 | +0.02 ± 0.51 | 1.02 | 0.27 | usable with an error term |
| N, shape only | +0.10 ± 0.68 | +1.11 ± 0.91 | −1.48 ± 1.26 | +0.17 ± 0.51 | 1.17 | 0.25 | usable with an error term |
| U288, with size | +0.49 ± 0.80 | +1.56 ± 1.08 | −1.42 ± 1.46 | +0.54 ± 0.59 | 1.70 | 0.26 | usable with an error term |
| U288, shape only | +0.61 ± 0.80 | +1.75 ± 1.07 | −1.35 ± 1.45 | +0.67 ± 0.59 | 1.83 | 0.23 | usable with an error term |

**Overall: usable with an error term.** This replaces the "not established" of §D5 for Pythia 6 against Pythia 8, above 450 GeV and for the weighted mean only.
- No difference is seen. The limits are 1.0–1.2% (N) and 1.7–1.8% (U288), against a target of 2.6%.
- It does not hold bin by bin: in the last bin alone \|δ\| + 1.96 σ is 4.0–4.3%, and in 550–700 GeV 2.7–3.9%.
- An error term equal to the largest limit (1.8%), added in quadrature to a theory error of 2.6%, gives 3.2%.

**Quoted without deciding**
- **All 70 runs:** m = +0.01 ± 0.50 / +0.15 ± 0.50 / +0.37 ± 0.59 / +0.50 ± 0.60% (order of the table), same verdicts. The last bin is
  −0.4 to −0.8 ± 1.3–1.5%. The +7.6 ± 3.5% of §D3 was not confirmed by the new runs.
- **First bin (375–450 GeV):** +0.75 to +1.17 ± 0.53–0.64%, at most 2.2σ, and it contains the selection loss of Pythia 6. For 430–450 GeV, where the loss is small:
  +0.6 / +0.8 ± 1.2% (N) and −0.2 / 0.0 ± 1.4% (U288).
- **Size of the conversion** (mean of the four bins): +79.8 ± 0.6% / +22.2 ± 0.4% (N, with size / shape), +83.5 ± 0.8% / +25.2 ± 0.5% (U288).
- **Coupling bias** at the coupling of the data: −0.0004 ± 0.0008 / 0.0000 ± 0.0007 (N), −0.0007 ± 0.0011 / −0.0002 ± 0.0008 (U288), below the
  measurement error of 0.0040. If the true coupling were at the edge of the scan (0.164), the version with size would be biased by +0.0034 ± 0.0012 (N); the shape by
  +0.0009 ± 0.0009.
- **CR off (4 runs) against the 62 runs:** mean −0.1 to −1.1 ± 1.3–1.4%. This does not reach a limit of 2.6% in every case, so colour reconnection is not settled.
- **Quark / gluon jets only:** means within 0.6 ± 0.8% / 0.5 ± 0.4% (N) and 0.4 ± 1.0% / 0.2 ± 0.5% (U288).
- **Errors:** the scatter of the 62 single runs agrees with their errors (χ² summed over the four bins 220–227 for 244 degrees of freedom; lowest single p 0.04 of 16).

**What this does not show.** Pythia 6 and Pythia 8 both use string hadronisation, so 1.8% covers only the difference between these two and is not a full model
uncertainty. The next test is a cluster model (Herwig 7), with the same criterion. The other limitations of §D5 are unchanged: the step from all particles to charged
particles with pT > 1 GeV is not included.

### D8. Herwig 7: plan and criteria fixed before C of Herwig is computed (2026-12-26)

**Why.** Pythia 6 and Pythia 8 share the string hadronisation (§D7). Herwig 7.3.0 has a different parton shower (angular ordered), cluster
hadronisation, its own underlying-event model and its own tune.

**Sample.** 48 runs of 50,000 events, `herwig_s410000`–`s414700`, steps of 100 (`src/herwig_jets.py`), with the default tune and its PDF sets (CT14lo, CT14nlo).
Process, energy, p̂T cut and bias, particle and jet selection and flavour tag are those of the Pythia 8 runs. The number is final.
- Checked with technical runs (another PDF set, not used further): the same particle species are stable as in Pythia 8 (K⁰_L stable; K⁰_S and Λ decayed), no neutrinos,
  weights positive and below 1, momentum conserved. Only event counts, weights and the flavour fraction of these runs were looked at, not E2C, E3C or C.

**Quantity.** δ(Pythia 8 → Herwig) with all 70 default runs and δ(Pythia 6 → Herwig): the error made when C of a Pythia version is used and Herwig is the truth. Mean m
over 450–1000 GeV, the verdict table and the agreement condition are those of §D6, for both references, both ranges and both versions.
**The overall verdict is the worst of the eight cases.**

**Expected power**, with Pythia 8 runs standing in for Herwig (replica scatter only):

| | σ of m | chance to pass 2.6% if the truth is 0 / 1 / 2% |
|---|---|---|
| N | 0.47–0.48% | 100 / 92 / 24% |
| U288 | 0.57–0.60% | 98 / 76 / 17% |

"Negligible" can hardly be reached. A true difference of 3.5–3.8% would be called "not suitable" in half of the cases.

**Also quoted, without deciding:** the slopes of Herwig against the data, quark and gluon jets separately and the quark fraction, the first pT bin, the coupling bias with C of Herwig,
and the scatter of the single runs.

**What a difference would mean.** Shower, hadronisation, underlying event and tune all change together. The test measures the total difference and cannot name its cause.

### D9. Result with Herwig 7: not resolved; the size differs by about 2%, the shape shows no difference (2026-12-27)

All 48 runs were made, without failures or warnings, and none was added. Rules of §D8, unchanged. δ in %, statistical errors:

| C of → truth Herwig | case | 450–550 | 550–700 | 700–1000 | mean m | \|m\| + 1.96 σ | p (bins agree) | verdict |
|---|---|---|---|---|---|---|---|---|
| Pythia 8 | N, with size | +2.16 ± 0.92 | +3.37 ± 1.32 | −0.89 ± 1.85 | +2.10 ± 0.70 | 3.47 | 0.17 | not resolved |
| Pythia 8 | N, shape only | +0.30 ± 0.91 | +1.48 ± 1.30 | −2.57 ± 1.81 | +0.26 ± 0.69 | 1.60 | 0.19 | usable with an error term |
| Pythia 8 | U288, with size | +2.05 ± 1.07 | +3.78 ± 1.42 | −3.41 ± 2.32 | +1.83 ± 0.80 | 3.39 | 0.030 | not resolved |
| Pythia 8 | U288, shape only | +0.20 ± 1.07 | +1.90 ± 1.40 | −5.01 ± 2.28 | +0.01 ± 0.79 | 1.55 | 0.035 | not resolved |
| Pythia 6 | N, with size | +2.35 ± 0.90 | +2.62 ± 1.25 | −0.34 ± 1.77 | +2.09 ± 0.67 | 3.41 | 0.34 | not resolved |
| Pythia 6 | N, shape only | +0.36 ± 0.87 | +0.55 ± 1.21 | −2.11 ± 1.74 | +0.11 ± 0.65 | 1.37 | 0.40 | usable with an error term |
| Pythia 6 | U288, with size | +1.84 ± 1.11 | +2.27 ± 1.39 | −2.54 ± 2.25 | +1.42 ± 0.79 | 2.97 | 0.16 | not resolved |
| Pythia 6 | U288, shape only | −0.12 ± 1.07 | +0.23 ± 1.36 | −4.25 ± 2.21 | −0.53 ± 0.77 | 2.04 | 0.19 | usable with an error term |

**Overall: not resolved** (the worst of the eight cases).
- **With size: not resolved in all four cases.** C of either Pythia gives a slope about 2% too large for Herwig (3.0σ and 3.1σ for N, 2.3σ and 1.8σ for U288). The upper limits, 3.0–3.5%, are
  above the target of 2.6%. The conclusion of §D7 for this version does not carry over to cluster hadronisation.
- **Shape only: usable in three of four cases.** All four means are compatible with zero and all four limits (1.4–2.0%) are below 2.6%. The fourth case fails only the agreement
  condition (p = 0.035), because of the last bin (−5.0 ± 2.3%).
- **The errors are larger than planned:** 0.65–0.80% for m instead of 0.47–0.60%. Pythia 8 runs were too optimistic a stand-in, so the pass probabilities of §D8 were too high.

**Added after seeing the result: where the 2% comes from.** (`--stage herwig-posthoc`)
- The level of C (mean over the fit range) is 1.7–2.4% higher in both Pythia versions than in Herwig, in every pT bin, with errors of 0.1%. This is a clear difference, unlike that of the shape.
- With f = Σ pT / pT_jet, the jet-pT ratio carries the weights f³ / f². If f did not depend on the rest of the jet, the level of C would be ⟨f²⟩ / ⟨f³⟩.
  This predicts +2.1 to +2.3% (Pythia 8) and +1.5 to +2.0% (Pythia 6); found are +1.7 to +2.0% and +1.8 to +2.4%.
- The mean of f is nearly the same (within 0.5% of Herwig for Pythia 8, 0.9% for Pythia 6). **The spread is not:** the rms of f is 0.188–0.192 in Herwig, 0.173–0.175 in Pythia 8 and 0.177–0.179 in Pythia 6.
- So the size of the conversion depends on how much the charged fraction varies from jet to jet. That quantity was then studied in data, without a decision (part E).

**Quoted without deciding**
- **Slope of Herwig** (N, with size): 0.1815 / 0.1689 / 0.1606 / 0.1430 ± 0.0010–0.0016, against 0.1962 / 0.1877 / 0.1749 / 0.1581 in the data: 7–10% lower. Pythia 6 gives 0.1952 / 0.1831 / 0.1687 / 0.1502.
  The default Herwig tune does not describe the measured slope.
- **Coupling bias with C of Herwig:** with size +0.0030 ± 0.0010 (N) and +0.0029 ± 0.0012 (U288), close to the measurement error of 0.0040; shape +0.0002 ± 0.0008 and +0.0001 ± 0.0010.
- **First pT bin** (Pythia 8 → Herwig, no reconstruction selection in either): +2.1 ± 0.8% / 0.0 ± 0.8% (N, with size / shape), +2.8 ± 0.9% / +0.8 ± 0.9% (U288), the same picture.
- **Quark fraction:** Herwig 0.54–0.68, Pythia 8 0.52–0.67, Pythia 6 0.56–0.70. For gluon jets alone the offset with size is +1.9 to +2.5 ± 0.5–0.6%, for quark jets +0.3 to +0.7 ± 0.8–1.1%.
- **Single runs:** χ² summed over the bins 192–211 for 188 degrees of freedom (p ≥ 0.12).

**What to use.** If a jet-pT calculation has to be converted, use the shape only, with an error term of about 2%. This recommendation follows from the numbers above, but the formal
verdict stays "not resolved". A decision needs a new sample with its own plan, not more runs added to this one.

**Limits of this test.** One tune and one shower (angular ordered) of Herwig. Shower, hadronisation, underlying event and tune change together, so the cause of the wider f distribution is not
known. The step from all particles to charged particles with pT > 1 GeV is still not included.

---

## E. Jet-to-jet spread of Σ pT / pT_jet in the data

### E1. Why, what, and what the detector allows (2026-12-27; the f spectrum of the data had not been looked at)

**Why.** §D9: with f = Σ pT / pT_jet (charged particles, pT > 1 GeV), the size of the conversion follows ⟨f²⟩ / ⟨f³⟩, and the f distribution is wider in Herwig than in
Pythia. If the data prefer one of them, the 2% ambiguity of the size could shrink.

**Truth values** (generator level, weighted mean over 450–1000 GeV as in §D6). κ = ⟨f³⟩ / (⟨f²⟩⟨f⟩) and r = rms / mean do not change if all f are scaled by a constant.

| | κ | r | mean f |
|---|---|---|---|
| Pythia 8 | 1.1376 ± 0.0003 | 0.2800 ± 0.0003 | 0.6183 |
| Pythia 6 | 1.1439 ± 0.0003 | 0.2872 ± 0.0003 | 0.6181 |
| Herwig 7 | 1.1589 ± 0.0004 | 0.3058 ± 0.0005 | 0.6202 |

**Unfolding the moments is not precise enough.** A two-dimensional (jet pT, f) iterative unfolding was tested with SIM as pseudo-data (`--stage mc`):
- Expected systematic error of κ: 2.1% to 3.0%, against differences of 1.3–1.9% between Herwig and the Pythias. The largest parts are tracking efficiency (1.4–1.9%), jets that lose
  many tracks (1.0–1.4%) and the neutral response (1.0–1.4%).
- Closure: κ within 0.2% for pseudo-data like Pythia 6 or Herwig, but −0.8% (r: −3.9%) for pseudo-data like Pythia 8.
- The unfolded moments are therefore quoted, but **they decide nothing**.

### E2. Test and criteria, fixed before looking at the data (2026-12-27)

**Forward fit.** The reconstructed f spectra of the data (450–550, 550–700, 700–1000 GeV, bins of 0.04 in f, each normalised) are compared with each generator behind the detector.
The generator is SIM reweighted at GEN level in f and the number of charged particles, so every jet keeps its GEANT4 response. Detector uncertainties are nuisance parameters with a Gaussian prior:

| nuisance | 1 σ |
|---|---|
| tracking efficiency | 3% of the tracks lost at random (arXiv:2402.13864, as in the slope analysis) |
| dense-core tracking | 3% of the tracks with a neighbour within ΔR < 0.01 lost |
| jets with many lost tracks | 3% of the jets lose half of Σ pT. Not from a CMS source, a deliberately harsh choice |
| jet pT resolution | 10% wider (arXiv:1107.4277: data broader than simulation by 10% in the central region) |
| neutral response | everything except the charged particles × (1 ± 3%). arXiv:1607.03663 quotes 3% as a typical variation of the single-pion response |
| jet energy scale | ± 3%, as in the slope analysis |

An additional model error per bin is included, one part independent between bins, one part correlated over 0.15 in f and coherent over the pT bins. Its size is an assumption.

| configuration | independent / correlated error | change |
|---|---|---|
| nominal | 2% / 3% | |
| larger model error | 5% / 5% | |
| nuisance priors × 2 | 2% / 3% | |
| nuisances free per pT bin | 2% / 3% | |
| core only | 2% / 3% | 0.2 < f < 1 |

**Criteria**
- A generator **describes** the data if p(χ²) > 0.05 in the nominal configuration.
- A generator is **disfavoured** if its χ² is more than 9 above the best one **in every configuration**.
- If no generator describes the data, the preference is only relative and does not justify a smaller error for the conversion.
- Also quoted: x, the position between Pythia (0) and Herwig (1) of a mixture fitted to the data.

**Expected separation** (`--stage expected`; each generator in turn as data, data statistics). Smallest Δχ² over the configurations:

| truth ↓, tested → | Pythia 6 | Pythia 8 | Herwig 7 |
|---|---|---|---|
| Pythia 6 | – | 7.0 | 12.3 |
| Pythia 8 | 6.1 | – | 33.1 |
| Herwig 7 | 13.9 | 43.2 | – |

- Herwig can be separated from both Pythias in every configuration. Pythia 6 and Pythia 8 cannot be separated in all of them.
- The error of x is 0.08–0.29.

**Limits known beforehand.** The only full detector simulation is the one of Pythia 6; reweighting in f and the particle number does not change other features of the jets. The first pT bin (375–450 GeV) is not used,
as in §D6. SIM and data may differ in pileup.

### E3. Result: no generator describes the spectra; Herwig is disfavoured by the criterion (2026-12-27)

571,754 jets of the 18 data files. The rules of §E2 were applied unchanged. χ² (nuisances fitted):

| configuration | bins | Pythia 6 | Pythia 8 | Herwig 7 | x, Pythia 8 (0) → Herwig (1) |
|---|---|---|---|---|---|
| nominal | 72 | 123.1 (p = 0.0002) | 102.3 (p = 0.011) | 172.0 (p = 4·10⁻¹⁰) | 0.14 ± 0.08 |
| larger model error | 72 | 45.9 | 39.1 | 62.1 | 0.16 ± 0.13 |
| nuisance priors × 2 | 72 | 120.2 | 97.6 | 168.8 | 0.12 ± 0.08 |
| nuisances free per pT bin | 72 | 109.8 | 99.2 | 155.3 | 0.17 ± 0.08 |
| core only (0.2 < f < 1) | 57 | 107.5 | 88.5 | 110.0 | 0.20 ± 0.16 |

- **Described (p > 0.05, nominal): none.**
- **Disfavoured in every configuration: Herwig 7** (Δχ² 21–71). Pythia 6 is not (6.8 with the larger model error).
- As fixed in §E2, the preference is therefore only relative and **does not justify a smaller error for the conversion**.
- The nuisances stay within 1.7 σ. The best fits want a wider jet pT resolution and a lower neutral response (about 1 σ each).

![f spectra of data and generators](../results/figures/eec_e3c_fspread.png)

**Unfolded moments** (decide nothing, §E1), weighted mean ± stat ± syst: κ = 1.147 ± 0.001 ± 0.032, r = 0.293 ± 0.001 ± 0.035, mean f = 0.619 ± 0.000 ± 0.039. All three generators are inside these errors.

### E4. Added after seeing E3: the preference comes from the two ends of the spectrum

- **Upper end.** Above f = 0.9 the data drop earlier than every generator, to about half of the prediction at 0.92–0.96 (0.54–0.63 at 450–700 GeV, before the fit). These are jets with almost no neutral
  energy, so the position of the edge depends on the jet calibration and on what is added to a jet by pileup. This looks like a difference between data and simulation, not between generators. Part F tested this: it is mostly the jet energy correction.
- **Lower end.** Below f = 0.15–0.2 Herwig has too many jets, and Pythia 8 too few before the fit.
- **Middle.** For 0.2 < f < 0.85 Herwig is the closest to the data before the fit, at least below 700 GeV.

The nominal fit in parts of the range (`--stage posthoc`):

| range of f | bins | Pythia 6 | Pythia 8 | Herwig 7 | x, Pythia 8 → Herwig |
|---|---|---|---|---|---|
| all (as §E3) | 72 | 123.1 | **102.3** | 172.0 | 0.14 ± 0.08 |
| below 0.88 | 66 | **45.4** | 58.6 | 77.3 | 0.32 ± 0.10 |
| 0.2–0.88 | 51 | 32.2 | 45.0 | **29.0** | 0.74 ± 0.18 |
| 0.2–0.8 | 45 | 29.0 | 32.8 | **25.2** | 0.80 ± 0.26 |

- **The best generator changes with the range:** Pythia 8, Pythia 6, Herwig. Without the upper end all three have an acceptable χ².
- The pre-defined "core only" configuration did not catch this, because it still contained the upper end. That was a weakness of the plan of §E2.
- The lower end is also not safe. The jet quality cut removes 3.1% of the data jets but 0.03% of the SIM jets ([mod_sim_results.md](mod_sim_results.md)), and it uses the neutral energy fractions.
  Studied later (§F2): these jets lie at f < 0.04 and look like noise.

### E5. Conclusion

- **The data do not decide between the generators at the level needed.** The formal result disfavours Herwig, but it rests on the ends of the spectrum, where data and simulation may differ for detector reasons; the
  middle prefers Herwig over Pythia 8.
- **Nothing changes for the conversion.** The recommendation of §D9 stays: shape only, with an error term of about 2%. The 2% ambiguity of the size remains.
- **What would help:** first understand the upper end (jet energy calibration of the 2011 data against SIM, pileup, the quality variables), for example with the neutral and photon parts of f separately, which are in the MOD files.
  Then repeat the test with a new plan. This would be a study of the detector, not of the generators.

---

## F. Why do data and SIM differ at f > 0.9? (2026-12-27)

A detector study done after part E, without criteria fixed beforehand. Code: `src/e3c_fedge.py`; all 18 data files and the 27 SIM files. f = 0.92 marks the last bins of part E.

### F1. The main cause: the jet energy correction (JEC) differs between data and SIM

f is the charged sum divided by the *corrected* jet pT, so a jet without neutral energy sits at about 1/JEC. The JEC is stored per jet in the MOD files.

| jet pT [GeV] | mean JEC, data | mean JEC, SIM | data/SIM of P(f > 0.92), **before** the JEC | **after** the JEC |
|---|---|---|---|---|
| 450–550 | 1.0589 | 1.0426 | 1.04 | 0.55 |
| 550–700 | 1.0587 | 1.0440 | 1.02 | 0.55 |
| 700–1000 | 1.0569 | 1.0446 | 0.94 | 0.54 |

**Check with |η|.** The JEC ratio depends on η. If the JEC is the cause, the deficit must vanish where the two corrections agree. It nearly does (450–1000 GeV, statistical errors):

| jet \|η\| | JEC data/SIM | before the JEC | after the JEC | SIM given the JEC of the data |
|---|---|---|---|---|
| 0–0.25 | 1.000 | 1.03 ± 0.02 | 0.91 ± 0.03 | 0.92 ± 0.03 |
| 0.25–0.5 | 1.005 | 1.05 ± 0.02 | 0.59 ± 0.02 | 0.72 ± 0.03 |
| 0.5–1.0 | 1.015 | 1.06 ± 0.02 | 0.26 ± 0.01 | 0.65 ± 0.04 |
| 1.0–1.9 | 1.025 | 0.95 ± 0.03 | 0.21 ± 0.02 | 0.95 ± 0.13 |

![data/SIM at large f](../results/figures/eec_e3c_fedge.png)

"SIM given the JEC of the data": each SIM jet pT is multiplied by the ratio of the mean JEC at the same η, number of vertices and pT. In the three jet pT bins the ratio rises from 0.55/0.55/0.54 to 0.84/0.83/0.80.
So this explains about 60% of the deficit (about half with the variant of §F3), **not all of it**.

### F2. What was excluded, and what remains

- **Pileup: no.** SIM has more vertices (7.7 against 6.0). Giving SIM the distribution of the data makes the deficit slightly larger (0.53/0.54/0.53).
- **Jet quality cut: no.** 0.7% of the data jets above 0.92 fail it (3 data files). This also settles the open point of §E4: the jets that fail lie almost only at f < 0.04, where 96% of the data jets fail and
  neutral hadrons carry 96% of their pT (1 file). That looks like calorimeter noise. Between 0.04 and 0.88 no jet fails.
- **Remaining 15–20%** (25–30% if the lower response is put into the neutral part, F3). Not explained. Before the JEC, data also have 30–39% fewer jets with less than 2% neutral energy.
- **The bump at f = 0.75–0.88 also remains**: data are 8–25% above Pythia 6 there (before the fit), slightly more at 450–550 GeV after the exchange of the JEC.

### F3. What the larger JEC of the data means (hypothesis)

A larger correction means a lower response before the correction. The charged share is larger in data (+1.1/+1.5/+1.9% in the three pT bins) and the neutral hadron share smaller (−2/−4/−8%), as expected if the *neutral*
response is lower. A loss of 3.0% of the neutral energy would give the 1.3% mean JEC ratio. But the charged share does not follow the JEC ratio in |η| (at 1.25–1.5 the JEC ratio is 1.028 and the share +1.1%), so
this is not established. The MOD paper (arXiv:1908.08542) says that the JEC factors were applied, including a pileup part; it does not list the steps, so the origin of the data–SIM difference is not verified.

### F4. Consequence for part E

The forward fit of §E2 repeated with changed SIM (χ², p with the same convention):

| SIM | range of f | bins | Pythia 6 | Pythia 8 | Herwig 7 |
|---|---|---|---|---|---|
| as it is (§E3) | all | 72 | 123.1 (0.0002) | 102.3 (0.011) | 172.0 (4·10⁻¹⁰) |
| JEC of the data | all | 72 | 70.7 (0.52) | 83.1 (0.18) | 99.3 (0.018) |
| JEC of the data, neutral response lowered | all | 72 | 67.2 (0.64) | 75.6 (0.36) | 106.8 (0.005) |
| JEC of the data | 0.2–1 | 57 | 61.6 (0.31) | 68.8 (0.14) | 50.6 (0.71) |
| JEC of the data, neutral response lowered | 0.2–1 | 57 | 49.6 (0.75) | 51.0 (0.70) | 45.6 (0.86) |

- **The misfit of §E3 came mostly from the JEC.** With it exchanged, both Pythias describe the full spectrum.
- **Pythia 8 is no longer the best**, and Herwig is no longer disfavoured in every configuration: for 0.2 < f < 1 it has the smallest χ². Over the full range it is still the worst, because of f < 0.2.
- **The generators are still not separated.** For 0.2 < f < 1 all three are acceptable. This was done after seeing the data, so it is not a new verdict.
- **Nothing changes for the conversion** (§D9: shape only, about 2% error).
- For the E3C/E2C measurement itself the JEC only moves jets between pT bins. Part G shows that the effect is negligible.

## G. Does the JEC difference change the E3C/E2C slope? (2026-12-27)

No. Code: `src/e3c_jecslope.py`; the cases and the criterion were committed before the first run (2074ceb). Same unfolding as [e3c_feasibility.md](e3c_feasibility.md) §6c (18 data files,
GEANT4 response, n = 3, 0.05 < R_L < 0.4); the nominal slopes of §6c are reproduced.

- **Case A, realistic:** the JEC of the data corrects a lower neutral response (the hypothesis of §F3) on average only. The SIM jets get the same treatment and the data are unfolded with that response.
- **Case B, worst case:** the extra correction of the data (mean 1.3%) is entirely wrong. Each data jet pT is divided by the JEC ratio at its η, number of vertices and pT; about 7% fewer jets remain in the three upper bins.

| slope | 375–450 | 450–550 | 550–700 | 700–1000 | combined |
|---|---|---|---|---|---|
| nominal | 0.1962 | 0.1877 | 0.1749 | 0.1581 | |
| shift A (× 10⁻⁴) | +0.1 ± 1.0 | +4.3 ± 1.8 | +2.3 ± 1.9 | −3.2 ± 1.9 | +2.1 ± 0.7 (+0.12%) |
| shift B (× 10⁻⁴) | −3.3 ± 1.6 | +2.6 ± 2.8 | −15.1 ± 4.4 | +11.7 ± 6.7 | −1.5 ± 1.0 (−0.08%) |
| documented ±3% jet energy scale (× 10⁻⁴) | −16 | −9 | +12 | +8 | |
| documented total systematic error (× 10⁻⁴) | 52 | 37 | 54 | 64 | |

(Errors of the shifts: A resampled response, B event bootstrap, both paired. Combined with the weights 0.26 / 0.46 / 0.19 / 0.09.)

- **A is negligible** by the criterion (|shift| + error below 1/3 of the total systematic error in every bin).
- **B is covered** (below the total systematic error in every bin; at most 0.9% of the slope). At 550–700 and 700–1000 GeV it is slightly larger than the ±3% row, by less than its own statistical error.
- The value of the ratio at 0.05–0.4 moves by at most 0.03% (A) and 0.04% (B).
- **No new error term is needed.** The JES row of §6c stays. A likely reason: E2C and E3C come from the same jets and depend only weakly on jet pT, so moving jets between bins nearly cancels in the ratio.
- **Limits.** Case A assumes that all of the difference is neutral response. The unexplained 15–30% of the deficit at f > 0.9 (§F2) is not covered by it; those jets are below 1% of the sample up to 700 GeV and below 2% above.
  The charged tracks themselves are not changed here; the tracking rows of §6c cover them.

## Reproduction

```bash
# inputs: 18 data files, 27 SIM files, detector model and Pythia 8 runs as in e3c_feasibility.md (§9 for the couplings)
F="SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 SIM1400:2 SIM1800:2"
P=data/interim/pythia_jets
python src/sim_particles.py --files $F --data-files 18 --workers 2   # now also stores jet eta and pT rank
python src/response_model.py --files $F --p8 x --stage model --workers 2
python src/e3c_inputs.py --files $F --data-files 18 --p8 $P/nominal_s22*.npz --p8cr $P/croff_s32*.npz \
    --gen $P/*.npz --legacy --workers 3
python src/e3c_fit_range.py                 # A
python src/e3c_value_slope.py               # B (jet-pT normaliser: run e3c_feasibility.py --data-files 18 first)
python src/e3c_qg_split.py                  # C, generators
python src/e3c_qg_split.py --stage data     # C, data
# C5: runs s230000-s230700, s240000-s240700 (default) and s330000-s331100, s340000-s340700 (CR off), steps of 100,
#     made as in GUIDE.md section 8-1; then their responses and generator sums
python src/e3c_inputs.py --only resp gen --p8 $P/nominal_s2[234]*.npz --p8cr $P/croff_s3[234]*.npz \
    --gen $P/nominal_s2[34]*.npz --workers 3
python src/e3c_qg_split.py --more-p8
python src/e3c_qg_split.py --stage data --more-p8
```

```bash
# D: default, CR-off and coupling runs of e3c_feasibility.md (44 runs), SIM and data particles; no detector model needed
python src/e3c_norm_conversion.py --stage inputs weights --workers 3
python src/e3c_norm_conversion.py --stage analysis posthoc
# D7: runs s230000-s230700, s240000-s240700, s250000-s254500 (default, 50,000 events), steps of 100
python src/e3c_norm_conversion.py --stage more-inputs --workers 4
python src/e3c_norm_conversion.py --stage more      # -> results/tables/e3c_norm_conversion_more.json
# D9: Herwig 7.3.0 in its own conda-forge environment ($HW); PDF sets from lhapdfsets.web.cern.ch/current (CT14lo, CT14nlo .tar.gz)
micromamba create -p $HW -c conda-forge herwig=7.3.0          # then unpack both PDF sets into $HW/share/LHAPDF
python src/herwig_jets.py --herwig $HW --build
for s in $(seq 410000 100 414700); do                          # about 10 minutes per run, 4 at a time on 4 cores
  python src/herwig_jets.py --herwig $HW --n-events 50000 --seed $s --tag herwig_s$s; done
python src/e3c_norm_conversion.py --stage herwig-inputs --workers 4
python src/e3c_norm_conversion.py --stage herwig herwig-posthoc
```

```bash
# E: particles of SIM and data (sim_particles.py) and the generator runs of D; expected first, then the data
python src/e3c_fspread.py --stage inputs mc expected --workers 4
python src/e3c_fspread.py --stage data posthoc
python src/e3c_fedge.py --stage inputs study --workers 3      # part F, about 2 min
python src/e3c_jecslope.py --stage responses unfold --workers 4   # part G, about 4 min
```

- `sim_particles.py` caches from before this page have no jet η and must be made again.
- The model stage needs about 4 GB per worker. With 4 Pythia runs next to it, 15 GB were not enough.
- Outputs: `results/tables/e3c_{fit_range,value_slope,qg_split_generator,qg_split_data}.json`, and `_morep8` versions of the last two.

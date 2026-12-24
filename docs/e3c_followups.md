# Follow-ups to the E3C/E2C slope (CMS 2011A MOD)

[e3c_feasibility.md](e3c_feasibility.md) measured the slope d(E3C/E2C)/d ln R_L of charged particles
(pT > 1 GeV, Σ pT normaliser, contact terms included) with all 18 data files (§6c) and turned it into
an effective Pythia 8 shower coupling (§9). This page checks three points left open there.

- **A.** Does the conclusion depend on the fit range (R_L 0.05–0.4)?
- **B.** Pythia 8 prefers a coupling of 0.127 from the slope and about 0.133 from the ratio's value.
  Is that significant, and what causes it?
- **C.** Can the quark/gluon composition effect be seen in the data?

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
- **Fit range: not a cause** (B2).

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

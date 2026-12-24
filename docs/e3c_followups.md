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

(Right panel: preliminary, with 1 of the 8 template runs per varied coupling. Criterion 2 follows when all runs exist.)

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

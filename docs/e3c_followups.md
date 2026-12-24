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

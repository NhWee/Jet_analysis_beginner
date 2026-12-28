# Exploratory α_s(m_Z) extraction from the E3C/E2C shape (CMS 2011A MOD)

Input: the unfolded ratio of [e3c_feasibility.md](e3c_feasibility.md) §6c (charged particles pT > 1 GeV, Σ pT normaliser, contact terms, 7 TeV, anti-kT R = 0.5).
Theory: an NLL resummation written here from published formulae, not a prediction supplied by its authors.
**This is an exploratory study.** The theory error is larger than that of the measurement; a result without a useful α_s value is a valid outcome.

**Blinding.** No α_s value from the data is computed or printed until the fit range, the correction, the error terms and the scale variations are fixed here and committed.
Everything before that uses generators or theory as pseudo-data.

---

## 2. NLL theory (all partons, jet-pT normaliser)

Code: `src/jeteec/nll.py`, `src/alphas_theory.py`, `src/dijet_flavour.py`; tests: `tests/test_nll.py`. TeX sources read on 2026-12-28.

### 2.1 Ingredients

| ingredient | source |
|---|---|
| factorisation, jet RGE, expanded solution, definition of the orders | arXiv:2307.07510 (Chen, Gao, Li, Xu, Zhang, Zhu), Eqs. `fac_nu_pp`, `jet_evo`, Table `ords`, §"Perturbative resummation" |
| E3C one-loop jet constants, γ_T^(0), its derivative and γ_T^(1) at N = 3 | the same, Eq. `jet_one_loop` and appendix "Jet function" |
| E2C one-loop jet constants, the same moments at N = 2 | arXiv:1905.01310 (Dixon, Moult, Zhu), Eqs. `oneloopquarkjetconstant`, `oneloopgluonjetconstant` and appendix |
| β_0, β_1 | 2307.07510, Eq. `beta` |
| splitting inside an anti-kT jet, one loop | arXiv:1606.07063 (Kang, Ringer, Vitev), Eq. `nloresult`, terms with δ(1−z) |

- The solution is J = Σ aⁱ (c_{i,i} Lⁱ + c_{i,i−1} Lⁱ⁻¹), a = α_s/4π, L = ln(R_L² pT²/μ²), up to a⁶⁰, truncated after the NLL terms in the cumulant. n_f = 5.
- Central scale μ = pT R/2, as CMS arXiv:2402.13864. The contact terms (i, i, j) are part of the jet function, as in the measurement.
- No matching at R_L ~ R. Mean jet pT per bin (405 / 489 / 603 / 783 GeV) instead of an integral over the bin.

**Hard function of the jets.** 2307.07510 prints its moments for 13 TeV, R = 0.4, 300–350 and 500–550 GeV only. For other conditions the one-loop part is written here as
(in-jet splitting of 1606.07063) + (δf, −δf), where δf is the NLO change of the quark fraction.
- The in-jet part is exact in the narrow-jet limit, for any pT and R. The LO quark fraction is computed for our selection (`dijet_flavour.py`, NNPDF31_nnlo_as_0118).
- The printed table tests this: K × (in-jet part) + (δf, −δf) describes its eight one-loop numbers per pT bin.

| table of 2307.07510 | K | δf | largest residual | largest residual without δf |
|---|---|---|---|---|
| 300–350 GeV | 1.228 | 0.078 | 0.0011 | 0.087 |
| 500–550 GeV | 1.227 | 0.077 | 0.0009 | 0.090 |

- The same δf for N = 2 and N = 3 and with opposite sign for quarks and gluons is what a change of the mixture must give. K ≠ 1 is **not explained** (a larger α_s in that calculation would do it).
- Used here: K = 1 and δf = 0.078, both transferred from another energy and radius. Variations K = 1.23 and δf = 0.
- **Is this NLL?** All entries of the paper's order table are present, but δf is transferred and not calculated. "NLL with an approximate hard function" is the correct name.

| LO quark fraction | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| NNPDF31_nnlo_as_0118 (used) | 0.526 | 0.569 | 0.619 | 0.681 |
| CT14nlo | 0.516 | 0.557 | 0.605 | 0.666 |
| CT14lo (variation) | 0.493 | 0.532 | 0.578 | 0.638 |

### 2.2 Validation

| check | result |
|---|---|
| (a) expansion in α_s, e⁺e⁻, against the fixed-order appendix of 2307.07510, N = 3: a, a² ln, a², a³ ln², a³ ln, for n_f = 3, 5, 6 | agree (10⁻⁶ relative) |
| (a) the same for N = 2; numbers of 1905.01310 for e⁺e⁻ and H → gg | agree, with one misprint (below) |
| (b) change of dΣ/dL with μ at fixed a L | vanishes like a (LL) and a² (NLL) |
| (c) LL series against the closed form (α_s ratio)^(−γ/β_0) | agree to 10⁻⁹ |
| (d) LO quark fractions printed in 2307.07510: 0.3571 / 0.4417 | 0.3553 / 0.4417 with both jets in \|η\| < 1.5 |
| (d) one-loop hard moments printed there | table above |
| jet constants and γ_T^(0) recomputed by integrating the splitting functions; J + H = 1 at R_L = R | agree |

**Misprints found in arXiv:2307.07510** (fixed by its own other equations, or by 1905.01310):
- γ_qg^(0) at N = 3 must be −(11/30) n_f (printed without the sign). The logarithm of J_g^(1) requires it.
- The first C_F² term of γ_qq^(1) at N = 3 must be −(628/15) ζ_2 (printed without ζ_2). The a² and a³ coefficients then agree.
- The C_A term at a² of the N = 2 expansion must be 35366/675 (printed 35336/675). The exact fractions of 1905.01310 give this value.

### 2.3 Prediction and uncertainties

Shape slope = slope of (ratio / its mean over the range) in ln R_L, unweighted fit, α_s(m_Z) = 0.118:

| range N, 0.048–0.380 | 375–450 | 450–550 | 550–700 | 700–1000 |
|---|---|---|---|---|
| **NLL shape slope** | 0.0997 | 0.0938 | 0.0875 | 0.0801 |
| 7-point scales (independent in E3C and E2C) | +5.3 / −3.1% | +5.9 / −3.4% | +6.6 / −4.7% | +7.7 / −6.5% |
| hard function, K = 1.23 | +0.6% | +0.9% | +1.2% | +1.6% |
| hard function, δf = 0 | +2.0% | +2.3% | +2.6% | +3.1% |
| quark fraction, CT14lo | +1.9% | +2.2% | +2.6% | +3.0% |
| LL instead of NLL | −23% | −22% | −21% | −20% |
| next order, (LL → NLL shift)² | 5.4% | 4.9% | 4.4% | 3.9% |
| **theory error of the slope** (largest scale shift ⊕ the others, without the LL row) | **8.1%** | **8.4%** | **8.9%** | **9.8%** |
| **d ln slope / d ln α_s(m_Z)** | **1.27** | **1.22** | **1.17** | **1.11** |

- U288 gives slopes 1.4–1.7% higher, and the same relative errors within 0.2 points.
- "Next order" assumes that the series continues geometrically. This is an assumption, not a calculation.
- **Expected uncertainty of α_s before any non-perturbative term: theory ± 7.0%, measurement ± 2.2%** (weights of §9 of the feasibility page, everything coherent). That is about ± 0.0085 on 0.118.

### 2.4 Criterion for stage 3, fixed before any NLL–generator comparison (2026-12-28)

**The correction** is (hadron level with MPI, charged, pT > 1 GeV, Σ pT normaliser) / (parton level, all partons, jet-pT normaliser), contact terms in both.
CMS 2402.13864: "Hadronization and UE effects are corrected using PYTHIA8 and HERWIG7 simulations, accounting for the 1 GeV threshold on the hadron pT. The corrections are applied to the parton-level calculations".
The underlying event is therefore on the hadron side only: the parton level is `HadronLevel:all = off`, `PartonLevel:MPI = off`, without a parton threshold (only the 0.2 GeV cut of the sample).

**The method assumes that the generator's parton level stands for the NLL calculation.** Test: d = (shape slope of the generator's parton level) / (NLL at 0.118) − 1, mean over the four pT bins with the weights
0.26 / 0.46 / 0.19 / 0.09, for the default Pythia 8 and Herwig 7, range N. The theory error of this mean is 8.5% (coherent).

| condition | consequence |
|---|---|
| \|d\| ≤ 8.5% for both generators | the parton levels are compatible; go on |
| \|d\| − 1.96 σ > 17% for one of them | **the correction method is not valid: stop, do not unblind** |
| otherwise | go on, with \|d\| as an additional error of the slope |

- Expected statistical error: 1–2.5% per bin, about 0.8% for the mean (8 runs). A deviation of 8.5% or 17% cannot be missed or faked by statistics.
- The reference 0.118 is a choice. The generator's coupling is a tuned shower parameter, so agreement at 0.118 is what "the same parton level" would mean for a generator tuned to e⁺e⁻ data.

---

## 3. Generator correction

### 3.1 Result of the criterion: the method is not valid

Code: `src/alphas_correction.py --stage gate`. First comparison on 2026-12-28 after the criterion was committed (`6c83020`), 4 runs of 50,000 events per generator (8 were planned; the errors are small enough).
Shape slope of the parton level (all partons, jet-pT normaliser) relative to the NLL at 0.118, weighted mean of the pT bins, statistical errors:

| generator | N (0.048–0.380) | U288 (0.048–0.288) | §2.4, range N |
|---|---|---|---|
| Pythia 8 | **+44.8 ± 1.6%** | +37.9 ± 2.0% | \|d\| − 1.96 σ = 41.7% > 17%: **not valid** |
| Herwig 7 | +10.9 ± 1.8% | +4.3 ± 2.3% | between the limits |

**By the rule of §2.4 the extraction stops here. The data stay blinded; no α_s value has been computed.**
- The two parton levels differ from each other by about 30% in the slope. A correction hadron / parton would carry this difference into α_s.
- A coupling of about 0.16 instead of 0.118 would be needed for the NLL slope to reach that of Pythia 8.

Where the difference comes from (diagnosis after the criterion; generators and theory only): local slope d ln(E3C/E2C) / d ln R_L relative to the NLL at 0.118.

| R_L | Pythia 8 | Herwig 7 |
|---|---|---|
| 0.021–0.048 (below the fit range) | +6 ± 6% | −59 ± 8% |
| 0.048–0.095 | +32 ± 7% | −11 ± 9% |
| 0.095–0.191 | +44 ± 6% | +1 ± 9% |
| 0.191–0.380 | +85 ± 7% | +53 ± 9% |

- In both generators the ratio rises faster than the NLL near the jet radius. This is expected if the jet boundary matters there, which the calculation has no matching for. **Hypothesis**: not tested separately from wide-angle radiation.
- Herwig 7 is flatter than Pythia 8 everywhere. At small R_L the shower cutoff is a possible cause; not tested.

### 3.2 Other methods: plan (2026-12-28)

The user asked, after seeing the result of §3.1, that other methods be tried. This replaces "stop" in §2.4. Unchanged: only generators and theory are used, the data stay blinded, and no α_s is taken from a method that fails its criterion.
The three candidates were named before the first comparison, but their details are fixed here **after** T1 and the table above were seen. Those numbers already make a failure of T2 and T4 likely; T3 is open.

| attempt | change | why it could matter | test |
|---|---|---|---|
| T1 | none (§2.4) | | done: not valid |
| T2 | fit range 0.048–0.191 | the calculation does not know the jet boundary at R_L ~ R | rule of §2.4 with the theory error of this range, 8.8%: compatible up to 8.8%, not valid if \|d\| − 1.96 σ > 17.6% |
| T3 | parton level without initial-state radiation | partons from outside the jet's own splittings are not in the narrow-jet hard function | rule of §2.4 unchanged, ranges N and T2; 4 runs per generator, σ ≈ 1.8% (N), 3% (T2, estimated) |
| T4 | the reference uses the generator's own coupling instead of 0.118 | the shower coupling is a tuned parameter, so d in §2.4 mixes it with the calculation | rule of §2.4 unchanged; both readings of the coupling must give the same verdict |

- A method is accepted only if **both** generators pass it (neither "not valid"). If several pass, the one with the smallest total expected α_s error on pseudo-data is taken, and the number of attempts is stated.
- T4, couplings read from the installed defaults: Pythia 8 `TimeShower:alphaSvalue` 0.1365 (one loop, `alphaSuseCMW` off); Herwig 7 `AlphaQCDFSR:AlphaIn` 0.102337 (two loops). Neither is an MS-bar α_s(m_Z), so two readings are used: the number itself, and the number divided by 1 + K α/2π with K = C_A(67/18 − π²/6) − 5n_f/9 (the CMW relation).
- If T2–T4 all fail, the extraction ends without an α_s value.

### 3.3 Attempt record: none of the methods is valid

`src/alphas_correction.py --stage attempts`, 4 runs of 50,000 events per generator and setting. d = generator parton level / NLL − 1 for the shape slope, weighted mean of the pT bins, statistical errors.

| attempt | range | Pythia 8 | Herwig 7 | verdict | what was changed next |
|---|---|---|---|---|---|
| T1: §2.4 | 0.048–0.380 | +44.8 ± 1.6% | +10.9 ± 1.8% | not valid (Pythia 8) | narrower range |
| T2: away from the jet edge | 0.048–0.191 | +33.6 ± 3.2% | +0.1 ± 3.4% | not valid (Pythia 8) | other parton level |
| T3: no initial-state radiation | 0.048–0.380 | +44.5 ± 1.3% | +10.6 ± 1.7% | not valid (Pythia 8) | |
| | 0.048–0.191 | +40.3 ± 2.3% | +1.5 ± 2.8% | not valid (Pythia 8) | other reference coupling |
| T4: reference = the shower's own coupling, number itself | 0.048–0.380 | +21.2 ± 1.4% (0.1365) | +31.7 ± 2.2% (0.1023) | not valid (both) | |
| the same, read as CMW | 0.048–0.380 | +31.7 ± 1.5% (0.1276) | +40.1 ± 2.3% (0.0971) | not valid (both) | end |

**The extraction ends without an α_s value; the data were never unblinded.**

What the attempts show:
- Initial-state radiation is not the cause (T1 and T3 agree within the errors).
- With the generator's own coupling both showers are steeper than the NLL, by 21–40%. That Herwig 7 comes close to the NLL at 0.118 (T1, T2) is therefore not evidence for the NLL: its final-state coupling is 0.102, and the two differences partly cancel.
- The coupling the NLL would need rises with the jet pT: 0.156 → 0.166 for Pythia 8 (± 0.002–0.004) and 0.119 → 0.135 for Herwig 7 (± 0.003–0.006). A single coupling does not describe either shower with this calculation.
- Not decided here: whether the showers or the NLL are closer to the truth. The size of the next order is a possible part of the difference: LL → NLL already moves the slope by 20–23%.

# Independent verification of the audit of Husseini et al. (2026)

**Paper audited:** Husseini RA et al., *International Journal of Pharmaceutics* 689 (2026) 126458, DOI [10.1016/j.ijpharm.2025.126458](https://doi.org/10.1016/j.ijpharm.2025.126458). **Source:** the user's [17-page publisher PDF](./1-s2.0-S0378517325012955-main.pdf). **Audit date:** 30 December 2026.

## Summary verdicts

The three verdicts apply to **the audited claim**, not to the honesty of the authors: **Confirmed**, **Refuted**, or **Unverifiable from PDF**. A confirmed reporting gap does not imply an experiment was not done.

| # | Audit claim tested | Verdict | Decisive check |
|---|---|---|---|
| 1 | Reported PASI mean ± SD can arise from six integer rat scores | **Confirmed** as an inconsistency | Two `±0.58` pairs and `8.00±1.00` cannot be sample SD with n=6; see enumeration. |
| 2 | Day 3 start, seven daily doses, day 8 sampling all fit literally | **Confirmed** as a timeline inconsistency | Day 3–8 inclusive permits six doses, seven requires day 9. |
| 3 | EE Eq. 4 prints wrong B coefficient | **Confirmed** | Table 2 OLS gives +8.70, not printed +3.70; Table 4 follows +8.70. |
| 4 | Controls isolate an NC-specific effect | **Confirmed** as a design limitation | Four groups omit matched blank NC and vehicle, and standard active comparator. |
| 5 | Final NG4 has the same 1% Carbopol concentration as free gel | **Confirmed** as a formulation mismatch, conditional on the stated mixture | 1% base × 2/3 = 0.667% final. |
| 6 | Release comparator is consistently identified | **Confirmed** as a wording conflict | §2.6.5 says pure RT gel; Fig. 9 says suspension. |
| 7 | Published Kp definition is dimensionally correct | **Confirmed** as a method error | Jss divided by amount cannot yield cm/h. Four Jss/Kp pairs imply ~6 mg/mL. |
| 8 | Release/Franz methods disclose enough to reconstruct assays | **Confirmed** as reporting gaps | Receptor volume, dialysis MWCO, donor mass/concentration, sink check, UV validation missing. |
| 9 | A core–shell nanocapsule structure is demonstrated | **Confirmed** as an unsupported identity inference | No oil core in recipe; spherical TEM alone does not establish core–shell structure. |
| 10 | Flux proves epidermal retention or intact particle entry | **Confirmed** as inference beyond evidence | Receptor drug was measured; no skin-layer extraction or particle tracking. |
| 11 | Paraffin processing and cryostat sectioning are both reported | **Confirmed** | Both appear in §2.7.4.2; workflow needs clarification. |
| 12 | H&E alone establishes and quantifies mast cells | **Confirmed** as an unsupported cell-specific claim | No specific label or mast-cell count reported. |
| 13 | Spleen ratio proves NG4 superiority over free gel | **Confirmed** as overinterpretation | The cited comparison is p=0.334. |
| 14 | Final gel's drug stability is demonstrated | **Confirmed** as a gap | Table 7 measures gel physical traits, not gel drug content, EE, or release after storage. |
| 15 | Randomization/blinding/sample-size procedures are reported | **Confirmed** as reporting gaps | “Randomly assigned” is the only allocation detail; no scorer masking or power rationale. |
| 16 | Li et al. 2024a supports the IMQ rat protocol | **Confirmed** as a miscitation | Its listed title concerns Pb-exposed SH-SY5Y cells. |
| 17 | Terminology and abstract language are precise | **Confirmed**, with qualifications | “Inhibited antioxidative stress” contradicts rising TAC/SOD; rat “PASI” lacks area component. |
| 18 | CRediT and source data are complete | **Confirmed** as gaps | “Sherif E. Emam: .” and data “on request”; raw scores/images absent. |
| 19 | The daily RT dose is reconstructable | **Unverifiable from PDF** | Dispersion final volume, gel RT assay, applied gel mass, and pure-gel strength missing. A nominal reconstruction gives an implausible **conditional** 20 g/day. |
| 20 | Figure manipulation/duplication is visible | **Unverifiable from PDF** | I found no demonstrable duplicate from the rendered PDF; source images needed for forensic assessment. |
| 21 | All quoted Box–Behnken term p-values are correct | **Confirmed** as additional discrepancies | EE PVA `p<0.0001` refits to 0.01077; ZP RT `p=0.1174` refits to 0.01742. |
| 22 | Table 7 supports “significant” PS, ZP, PDI rises at both temperatures | **Refuted** | Under independent n=3 tests none of the 4 °C 2-month comparisons is significant; PDI is not significant at either temperature even under maximally favorable pairing. |
| 23 | Equal-weight desirability cannot reproduce 0.601 or the optimum | **Refuted** | Observed-range desirability gives 0.601295 at the claimed point and numerical optimum (30, 83.41, 4). |
| 24 | Table 3 model fits are broadly fabricated or irreproducible | **Refuted** | All five R²/adjusted R²/predicted R² and lack-of-fit values reproduce to rounding. |
| 25 | PLGA grade and molecular weight are unreported | **Refuted** | §2.1 p. 2 specifies PURASORB PDLG 5002A, 50:50, 17,000 Da, 0.2 dL/g. PVA hydrolysis/MW and rutin assay grade remain unreported. |

## Access and method

I read all 17 PDF pages, including Tables 1–7, Figs. 1–17, references and declarations. I visually inspected rendered figures. I transcribed Table 2 into [reproducible Python code](./verify_rutin_paper.py) and saved its [complete numerical output](./verify_rutin_paper-output.txt). Python 3.13, NumPy 2.6.0, SciPy 1.18.1 and RDKit 2026.9.3 were used. The figure coordinates below are **manual approximate digitizations of the printed PDF**, not raw observations; findings depending on them are tentative. Section/page references use the PDF's printed page numbers. The paper provides neither individual animal values nor experimental source files.

## Computations and counterchecks

### 1. PASI feasibility

The method (§2.7.4.1, p. 5) defines each of three signs as an integer 0–4 and says the three signs are totaled for each rat. The paper labels Fig. 13 data mean ± SD, n=6 (p. 13). I enumerated every unordered six-score multiset from 0–12 with the required total. The Python operation is `combinations_with_replacement(range(13), n)`, filtered by the rounded mean; the script computes `np.std(scores, ddof=1)` for sample SD, `ddof=0` for population SD, and sample SD/√n for SEM.

| Printed pair, p. 12–13 | Six-score sets with that mean | Sample SD possible? | Population SD possible? | SEM possible? | Nearest sample SDs |
|---|---:|---|---|---|---|
| IMQ 10.67 ± 0.58 | 20 | No | No | No | 0.5164, 0.8165 |
| Free RT 8.00 ± 1.00 | 382 | No | **Yes** | **Yes** | 1.0954 (closest); 0.8944 is another adjacent attainable value |
| NG4 3.67 ± 0.58 | 308 | No | No | No | 0.5164, 0.8165 |

The nearest SEM to 0.58 for the first and third groups is 0.5578 (next 0.6146). For n=3, **all three** printed pairs match sample SD: `(10,11,11)→10.67±0.577`, `(7,8,9)→8±1`, and `(3,4,4)→3.67±0.577`. This is a mathematical pattern, **not evidence that only three rats were used**. Per-rat averages over independent raters or timepoints, a different scoring scale, a table transcription error, or an incorrect n/SD label could also explain it. Obtain the six rat-level three-sign scores and scoring procedure.

### 2. Box–Behnken models and optimum

I used coded factors `A=(RT−20)/10`, `B=(PLGA−65)/35`, `C=PVA−3`, ordinary least squares on all 15 Table 2 runs, and the model types in Table 3. For predicted R² I used `1−PRESS/SST`; the three center runs supply pure-error degrees of freedom for lack of fit. Selected script output:

```text
Response  model      R²       adj R²   pred R²  model p       LOF p    optimum prediction
EE        quadratic  .993858  .982803  .910175  .00005422     .146138  82.4695%
PS        linear     .966794  .957738  .932582  2.05e-8       .108160  199.4619 nm
ZP        2FI        .960863  .931510  .858737  .00003302     .665403  -56.2128 mV
PDI       quadratic  .991132  .975170  .868488  .00013490     .124862  .231943
Q6h       quadratic  .996592  .990458  .952628  .00001252     .220058  33.1280%
```

**The previous audit was correct about Eq. 4:** EE's B coefficient is +8.7000 from Table 2. Printed +3.70 predicts 79.827% at (30 mg, 83.5 mg, 4%); +8.70 predicts 82.470%, matching Table 4's 82.46% to source rounding. A typesetting error is plausible; the model fit itself reproduces. **Additional specific problems:** §3.1.2 p. 6 calls PVA→EE `p<0.0001` but the disclosed quadratic model gives **0.01077**; §3.1.3 p. 7 calls RT→ZP `p=0.1174` and insignificant but the disclosed 2FI model gives **0.01742**. One thousand independent uniform perturbations of each displayed Table 2 value within its last decimal gave EE PVA p approximately 0.0106–0.0109 and ZP RT p approximately 0.0173–0.0176; routine rounding does not account for the discrepancy. Other quoted term p-values checked: PS RT 0.17244 versus 0.1724, ZP PVA 0.84237 versus 0.8424, PDI RT 0.70168 versus 0.7017, Q6h PVA 0.01063 versus 0.011. Table 3's PDI overall model `p<0.0001` is **not strictly reproducible** from rounded PDI values (p=0.0001349), but rounding perturbations span that threshold; I do **not** call that a proven error.

Table 4's five signed prediction-error percentages also recompute directly from its displayed predicted and observed values: **0.5093%, 4.0201%, 2.2242%, −1.2931%, 0.5130%**, matching printed 0.51%, 4.02%, 2.22%, −1.29%, 0.51% after rounding. These internal checks support the overall Table 4 arithmetic.

Every explicitly quoted main-effect p-value in §§3.1.2–3.1.4 compares as follows (factor A=RT, B=PLGA, C=PVA):

| Response | A: printed → refit | B: printed → refit | C: printed → refit |
|---|---|---|---|
| EE | no exact p quoted → 0.00000968 | `<.0001` → 0.00000525 | `<.0001` → **0.01077** |
| PS | `.1724` → .17244 | `<.0001` → .00003940 | `<.0001` → <.00000001 |
| ZP | `.1174` → **.01742** | `<.0001` → .00000103 | `.8424` → .84237 |
| PDI | `.7017` → .70168 | `<.0001` → .00005981 | `<.0001` → .00000650 |
| Q6h | `<.0001` → .00000680 | `<.0001` → .000000609 | `.011` → .01063 |

The exact optimization settings are not disclosed. A **reconstruction**, using equal weight and Table 2 observed ranges as lower/upper desirability limits, gives component desirabilities `(0.53679,0.75022,0.75494,0.68638,0.37668)` for EE, minimized PS, absolute ZP, minimized PDI, maximized Q6h. Geometric mean is **0.601295**, matching 0.601. Seeded differential evolution over `[10,30]×[30,100]×[2,4]` converges to **(30,83.411,4), desirability 0.60129513**. Along the boundary A=30, C=4, the B=100 endpoint has desirability ~0.59485 and B=30 has zero under the observed-range clipping rule. Thus the published rounded optimum is reproducible under a standard setup. It lies on the RT and PVA upper boundaries; an interior maximum is not shown. This desirability rewards more release at 6 h; that is a stated design choice, though it sits in tension with the authors' sustained-release interpretation. Without the exact Design-Expert constraints/weights, the original software run remains unverified.

### 3. Dose, release, and permeation

The optimized recipe contains 30 mg RT in a 10 mL PVA aqueous phase (§2.2–2.3, pp. 2–3), nominally **3 mg/mL before any change in final volume or drug loss**. NG4 mixes two parts 1% Carbopol base with one part liquid NC (§2.5, Table 6 p. 11). If that liquid were 10 mL ≈10 g and retained 30 mg total RT, the nominal gel would be 30 mg/30 g = **1 mg/g RT**, and 20 mg RT/day would require **20 g gel on 6 cm²**. This is a conditional calculation, not an assertion about actual dosing: evaporation, purification losses, dispersion final volume, and gel RT assay are absent. The free-gel RT concentration and mass applied are likewise not stated. Those measurements are needed before the 20 mg dose can be checked.

The four reported Jss/Kp pairs (§3.2.5, p. 12) imply denominator values of **6112, 6003, 5976 and 5974 µg/mL**, respectively. This near-common ~6 mg/mL suggests the authors likely divided by a nominal concentration, despite §2.6.8 saying “initial amount of the drug used.” For a flux in µg/(h·cm²), division by µg/mL yields cm/h, whereas division by amount (µg) yields 1/(h·cm²). The actual donor dissolved concentration, donor mass, and receptor volume are undisclosed. The published enhancement ratios are correct to two decimals: **299.47/161.34=1.856→1.86**, **258.13/137.4=1.879→1.88**.

Fig. 12 was manually read against its 0–25 h and 0–2500 µg/cm² axes. For NG4 on fresh skin, estimated points at 3, 6 and 24 h are ~990, 1420 and 2480 µg/cm². At 24 h this corresponds to ~**13.1 mg** crossing the stated 5.3 cm² diffusion area, already far above the 2 mg used in the *separate release assay*; it cannot be compared to the permeation donor load because that load is undisclosed. Regressing estimated Fig. 12 points gives slopes (µg/(h·cm²)):

| Curve | 0–3 h | 3–6 h | 6–24 h | Paper Jss |
|---|---:|---:|---:|---:|
| NG4 fresh | ~330 | ~138 | ~59 | 299.47 |
| NG4 psoriatic | ~274 | ~136 | ~54 | 258.13 |
| Free gel fresh | ~171 | ~128 | ~35 | 161.34 |
| Free gel psoriatic | ~134 | ~106 | ~29 | 137.4 |

The reported Jss values resemble early slopes, **not** the 6–24 h slopes. The methods say “linear part” but give no interval, regression or raw values. Printed-graph readings are too imprecise to prove a wrong flux. A slope from every source observation, fitted window and correction for replaced samples would settle it. Receptor detection does not prove epidermal accumulation or whole-capsule passage; layer-resolved extraction and labeled-particle tracking would be needed.

Fig. 7 and Fig. 9 were manually digitized at high magnification using their linear axes, taking approximate marker-center positions at **0.5, 1, 2, 3, 4, 5, 6 and 24 h**. The Fig. 7 liquid-NC readout was approximately `(6,9,17,24,28,30,33,61)%`; Fig. 9 NG4 approximately `(5,7,15.5,22.5,27,29,31,58)%`. The script fits direct unweighted nonlinear zero-order `k·t`, first-order `M∞(1−e^(−kt))`, Higuchi `k√t`, and Peppas `k·t^n` curves using SciPy; AIC=`N ln(SSE/N)+2p`.

| Digitized curve/window | Zero R² / AIC | First R² / AIC | Higuchi R² / AIC | Peppas R² / AIC; n |
|---|---:|---:|---:|---:|
| Fig. 7 liquid NC, 0.5–6 h | .860 / 20.17 | **.995 / −1.74** | .946 / 13.47 | .981 / 8.22; **.649** |
| Fig. 7 liquid NC, 0.5–24 h | .407 / 42.26 | **.989 / 12.65** | .980 / 15.19 | .980 / 17.17; .497 |
| Fig. 9 NG4, 0.5–6 h | .892 / 18.36 | **.989 / 4.32** | .917 / 16.48 | .970 / 11.32; .698 |
| Fig. 9 NG4, 0.5–24 h | .449 / 41.25 | **.991 / 10.58** | .970 / 17.95 | .970 / 19.89; .507 |

**Correction to a possible audit overstatement:** the paper's Table 5 `n=0.643` concerns the **liquid NC**, not the gel, and is closely reproduced by a direct Peppas fit to the approximate **first six hours** of Fig. 7 (`n≈0.649`). It must **not** be called numerically impossible. Model ranking is not robust across fitting windows and methods: my direct nonlinear fit to the printed curve favors first-order by AIC, while Table 5 reports the Peppas model highest R². The original DDSolver transformations, precise observations, error model, and chosen fitting window are required to compare the model-selection claims. A power-law exponent alone does not establish polymer swelling or a unique transport mechanism.

### 4. Stability and reported error bars

From Table 7 p. 13, all cells are mean ± SD, n=3. The script reconstructs Welch two-sample tests and pooled one-way ANOVA followed by Tukey for each five-time/temperature row, **assuming independent triplicates**. The actual sampling dependence is undisclosed; paired-test p-values cannot be exactly recovered. Key outputs:

| Property, fresh→2 months | Change at 4 °C | Welch p / Tukey p | Change at 25 °C | Welch p / Tukey p |
|---|---:|---:|---:|---:|
| PS | +21 nm | .1368 / .2436 | +59 nm | .00248 / .00068 |
| ZP | +6.00 mV (less negative) | .1806 / .2758 | +14.84 mV | .0353 / .00251 |
| PDI | +.007 | .8042 / .9993 | +.027 | .4573 / .8988 |
| EE | −1.93 percentage points | .2489 / .4055 | −4.40 points | .0586 / .0125 |
| Q6h | +2.34 points | .2362 / .7491 | +9.01 points | .0295 / .00640 |

The text §3.2.6 pp. 11–12 asserts significant increases in **PS, PDI, and ZP at 4 °C and 25 °C after two months**. The PDI claim is particularly hard to reconcile with n=3: even if the same three batches were paired with perfect positive correlation, the minimum possible SD of paired differences is `|SD₂−SD₀|`, yielding best-case paired t p≈**0.606 at 4 °C** and **0.259 at 25 °C**. The analogous lower bound for ZP at 4 °C is p≈0.0618. Thus the blanket significance statement is not supported by the published summary data under the named standard tests. It may be a wording error or may derive from unreported replicate structure; batch-level storage data and analysis code would resolve it. The 25 °C EE decline and Q6h rise are material physical changes even apart from p-values. For final NG4, Table 7 reports only appearance, pH, viscosity, gel strength and spreadability, not post-storage RT content, EE or release.

Exact text values give coefficient of variation (SD/mean): four fluxes **1.01%, 3.41%, 1.19%, 2.93%** in paper order; epidermal thickness naïve/IMQ/free/NG4 **3.69%, 11.20%, 8.26%, 12.20%**. Fig. 16–17 cytokines and TAC/SOD and Fig. 13 skin thickness are **plots only**, so exact CVs cannot be calculated. Reading bar heights and error-cap positions against each linear y-axis gives the following **rough** CV percentages for groups I/II/III/IV: skin thickness ~3/7/3/4%; TNF-α ~11/3/4/3%; IFN-γ ~80/4/4/9% (the naïve bar is very close to zero); IL-6 ~7/7/6/4%; TAC ~2/11/5/2%; SOD ~3/20/15/2%. These are illustrative graph readings, not source SDs or a formal test. The CVs vary widely across endpoints and cannot identify a mislabeled SEM. Even recasting PASI ±0.58 as SEM does not yield a six-integer-score dataset. For continuous endpoints, raw rat values and error-bar definitions are necessary to test an SD↔SEM swap.

### 5. Physical plausibility simulations

**Molecular descriptors and skin model.** I used PubChem [rutin CID 5280805](https://pubchem.ncbi.nlm.nih.gov/compound/Rutin)'s isomeric SMILES with RDKit: formula C27H30O16, MW **610.521 g/mol**, calculated logP **−1.687**, polar surface area **269.43 Å²**. PubChem's XLogP3 is about **−1.3**; a published review gives aqueous solubility **<0.125 g/L** at room temperature [source](https://onlinelibrary.wiley.com/doi/10.1111/jocd.16196). With the [Potts–Guy relation](https://www.soci.org/-/media/Files/Conference-Downloads/2012/Uptake-Across-the-Leaf-Cuticle-and-Skin-Nov-2012/Richard_Guy_Presentation.ashx?la=en), `log10 Kp(cm/h)=−2.72+0.71·logP−0.0061·MW`, the predictions are **2.28×10⁻⁸ cm/h** (RDKit logP) or **4.29×10⁻⁸ cm/h** (PubChem XLogP3). The paper's 0.023–0.049 cm/h values are ~**5.7–6.3 orders of magnitude** higher. This is **not a valid direct falsification**: Potts–Guy describes passive molecular permeation through human skin from aqueous solution, while this experiment uses rat skin, a formulated donor, and sometimes IMQ-altered skin; the paper's Kp denominator is also unresolved. The apparent ~6 mg/mL donor concentration inferred from Jss/Kp exceeds the cited aqueous rutin solubility many-fold, but a suspension or solubilizing vehicle could be present. Precise donor dissolved concentration and mass balance are necessary.

**DSC/FTIR dilution.** Nominal dry RT/(RT+PLGA)=**30/(30+83.5)=26.43%** before losses. Under the **conditional** 30 mg/30 g NG4 reconstruction, RT is **0.10% w/w**, only **2 µg RT in a 2 mg DSC sample** (§2.6.6, p. 4). A weak/absent drug peak in Fig. 10–11 therefore cannot distinguish molecular dispersion from analytical dilution. The actual gel RT assay, calorimetric peak area/noise, and spiked Carbopol calibration are needed; no universal DSC detection limit can honestly settle it.

**Particle identity.** §2.2 pp. 2–3 dissolves PLGA and RT in acetone/methylene chloride and injects into aqueous PVA; no persistent oil core or independent core–shell image is described. Fig. 8 shows roughly spherical particles, which could also be polymer matrix nanospheres. A formulation review distinguishes polymeric nanocapsules with an oily core from matrix nanospheres and describes how solvent displacement can form either depending on ingredients [source](https://journals.sagepub.com/doi/10.1177/117739280700200002). Cryo-TEM/sectioned TEM, core-specific labeling or composition mapping, and a verified oil phase would discriminate. **“Nanosphere” is plausible, not proven** from this PDF.

**Other reproducibility checks.** A claim that **PLGA molecular weight is missing would be wrong**: §2.1 p. 2 names PURASORB PDLG 5002A, 50:50 lactide:glycolide, **17,000 Da** and inherent viscosity **0.2 dL/g**. The PVA molecular weight/degree of hydrolysis and rutin purity/chemical grade are not specified. §2.4.2 p. 3 gives **15,000 rpm for one hour at 4 °C** but not rotor radius or relative centrifugal force, so the separation step is not fully transferable. The reported EE is calculated by measuring free drug in the supernatant; an independent total-drug loading (% mass per dried particles) and recovery/mass balance are absent. Table 2 does not say whether run-level values came from independent manufactured batches or repeated instrument readings. Release uses “measurements in triplicate” (§2.4.3 p. 3), which likewise does not establish three independent batches. The authors do specify 100-fold DLS dilution, 173° and 25 °C, 15 BBD runs with three center points, male albino rats 200–250 g, the IMQ dose/area, and ethics approval **ZU-IACUC/3/F/250/2024**; these are real reproducibility details and should be credited. The rats' strain and age are not specified beyond “male albino” and weight.

**Text and declaration checks.** The direct PDF contrast is §2.6.5 p. 4 “pure RT gel” versus Fig. 9 p. 11 “Pure RT suspension.” §2.7.3 p. 5 says treatment starts on day 3, continues daily for seven days, and sampling/euthanasia occurs day 8; the date count conflicts absent a different convention. §2.7.4.2 p. 5 reports paraffin embedding then “cryostat” sectioning; it may simply misname the sectioning instrument. §3.3.2 p. 14 acknowledges NG4 versus free gel spleen ratio `p=0.334` while suggesting enhanced effect; that particular between-formulation result is inconclusive. The abstract p. 1 says “inhibited antioxidative stress,” while §3.3.4 p. 15 and Fig. 17 show TAC/SOD **increased** toward naïve values; likely a wording inversion. The score called “PASI” is a three-sign severity sum **without an area component**, as §2.7.4.1 explicitly defines; “modified PASI-like score” is more exact. The reference cited in §2.7.3 for IMQ induction as “Li et al., 2024a” is listed on p. 17 with a Pb-exposed SH-SY5Y cell title, and cannot support that protocol. Another species label should be corrected: §3.3.4 p. 15 calls the Hu et al. 2025 experiment a **rat** model, while the same paper's reference-list title on p. 16 says **mice**. The declaration p. 16 gives “Sherif E. Emam: .”, states no specific grant and no known competing interests, and promises data only on request. These are text/reporting issues; none demonstrates wrongdoing. The manuscript says animals were “randomly assigned” but does not state the sequence or concealment method, masking of scorers/pathologists, exclusions, or a sample-size calculation.

**Visual figure review.** I examined rendered Figs. 1–17, including the TEM, DSC/FTIR traces, Fig. 12 curves, lesion photos, histology panels and bar charts. Fig. 14's caption states a 100 µm scale and the higher-magnification panels show scale bars; the overview panels do not allow a reliable independent thickness calibration. I found **no identifiable reused histology or lesion panel** in this resolution. Visual screening of a compressed PDF cannot establish absence of duplication or pixel alteration; original image files, slide identifiers and acquisition metadata would be needed for that narrower question.

**Reference context, not a verdict on this experiment.** A published normal-rat epidermal measurement is **21.4 ± 1.51 µm**, versus this paper's naïve **100.4 ± 3.7 µm** [source](https://pmc.ncbi.nlm.nih.gov/articles/PMC3657207/); a rat-skin pathology review emphasizes that thickness varies by site, hair cycle and sex [source](https://pmc.ncbi.nlm.nih.gov/articles/PMC4091526/). Another rat study reports control serum TNF-α/IL-6 **57/6 pg/mL**, versus Fig. 16's approximate naïve **630/620 pg/mL** [source](https://pmc.ncbi.nlm.nih.gov/articles/PMC2023907/). Assay kits, strains, serum processing and measurement boundaries differ, so these are **queries**, not proof of error. Ask for ImageJ measurement traces/scale calibration, ELISA kit catalogue and standard-curve records, units and serum dilution factors. There is no universal cytokine reference interval that could settle it by itself.

## Docking simulation

I performed an **exploratory**, reproducible docking calculation on two structurally tractable pathway proteins named in the introduction, not on TNF-α, IL-6, NF-κB or STAT. Those latter labels refer to cytokines or multi-component signaling processes and the paper does not specify a molecular binding site. Docking them without a biologically justified pocket would make the scores uninterpretable. Docking cannot establish inhibition in rat skin.

**Protocol and files.** AutoDock Vina **1.2.7 Windows executable**, Meeko **0.9.0**, RDKit **2026.9.3**. Human [JAK2 JH1, PDB 6VGL](https://www.rcsb.org/structure/6VGL), co-crystallized with **ruxolitinib (RXT)**, and [p38α MAPK, PDB 1A9U](https://www.rcsb.org/structure/1A9U), co-crystallized with **SB203580 (SB2)**, were downloaded from RCSB. For each, I retained the ligand-bearing chain (6VGL chain D, 1A9U chain A), removed water/other heteroatoms, prepared a rigid receptor with Meeko default Gasteiger/template charges, and centered a **26×26×26 Å** grid on the experimental ligand centroid: `(8.672,−27.316,53.313)` and `(2.714,14.686,28.524)` Å respectively. Rutin's PubChem CID 5280805 stereoisomeric SMILES was 3D-embedded with ETKDGv3 (seed 7), MMFF-minimized, and converted to PDBQT. Positive-control ligands came from RCSB ideal SDFs and were prepared identically. Vina settings: scoring `vina`, `exhaustiveness=8`, `num_modes=9`, `seed=7`, `cpu=2`, default flexible ligand/rigid receptor. The [preparation script](./rutin_docking_prepare.py), [contact script](./rutin_docking_contacts.py), [inputs, poses and logs](./rutin_docking/) permit inspection.

| Protein | Rutin best Vina score | Co-crystal inhibitor best score | Geometric reading |
|---|---:|---:|---|
| JAK2 6VGL | **−9.402 kcal/mol** | Ruxolitinib **−8.770** | Rutin's top-pose centroid is **12.9 Å** from the crystallographic ligand centroid; the two scores describe different placements within the large grid and **should not be interpreted as rutin outperforming ruxolitinib**. |
| p38α 1A9U | **−8.622 kcal/mol** | SB203580 **−8.804** | Top-pose centroids lie ~1–2 Å from the experimental ligand centroid; this shows a geometrically possible pocket pose, not measured inhibition. |

The simple <3.5 Å heteroatom-proximity analysis identifies, for p38α/rutin, Lys53, Arg67, Glu71, Thr106 and Asp168 among nearby residues; for JAK2/rutin, Asn859, Asp976, Arg980, Asp994 and Glu1015 appear nearby. **These are distance contacts, not validated hydrogen bonds**: donor/acceptor states, angles, waters, protonation and conformational dynamics were not evaluated. The 6VGL crystal includes a modified phosphotyrosine omitted by the receptor filtering, and any effect of that omission is untested. The positive controls were not subjected to a crystallographic heavy-atom redocking RMSD test, so this protocol is **not validated for affinity ranking**. Rutin is much larger and more polar than the two control inhibitors, which can bias a raw docking score. These calculations make a possible p38 pocket encounter conceivable, but **neither confirm the paper's JAK/STAT or MAPK mechanism nor refute it**. Target engagement, enzyme assays and pathway phosphorylation measurements would be required.

## Where the earlier audit was right, wrong, or still open

**Right:** the PASI arithmetic mismatch (under the published scoring rules), EE printed coefficient, mismatched Carbopol bases, release comparator label, Kp dimensional definition, missing controls and assay parameters, inconsistent timeline and histology wording, spleen p-value interpretation, and missing drug-content stability measurements all follow directly from the PDF. The two extra term-p discrepancies and the Table 7 significance claim are reproducible numerical issues.

**Overstated or wrong if presented as settled:** the actual number of rats scored **cannot** be inferred from the three n=3-compatible PASI pairs; actual applied gel mass **cannot** be fixed from a nominal pre-purification batch; **PLGA grade and molecular weight are stated**; the published desirability/optimum **is reproducible**, not an optimization failure; and the Table 3 R² diagnostics **are reproducible**. The reported liquid-NC Peppas exponent **0.643 is numerically plausible** under an early-time fit of the digitized Fig. 7 curve. Graph-reading and Potts–Guy comparisons do **not** prove the measured flux or Kp values false. No figure duplication or manipulation was established from the publisher PDF.

**Open:** obtain six rat-level scores with independent-rater information; Table 2 unrounded responses and Design-Expert project; Table 7 batch/timepoint data and test code; exact donor/receptor volumes and concentrations, membrane specification, raw permeation and release series; gel RT assay and applied mass; source histology files and slide/scale metadata. No result here establishes misconduct. The paper supports a **relative effect of the tested NG4 formulation versus the tested free-rutin gel in this rat model**; it does not isolate the carrier's causal contribution, establish a core–shell architecture or intact particle transport, or demonstrate clinical efficacy.

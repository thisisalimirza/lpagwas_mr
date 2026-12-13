
import sys, json, hashlib
sys.path.insert(0, "/workspace/lpa-horizon/v4build/analysis")
exec(open("/workspace/lpa-horizon/v4build/analysis/docs_common.py").read())
from docx.shared import Pt
REGD = "/workspace/lpa-horizon/v4build/v3/forecast_registration/"
O = json.load(open(REGD + "code_snapshot/forecast_registered_outputs.json"))
FCX = {(f["trial"].split(" ")[0], f["scenario"]): f for f in O["forecasts"]}
def F(t, s): return FCX[(t, s)]
OC = F("OCEAN(a)-Outcomes", "LDL rule (rho=0.41)"); AC = F("ACCLAIM-Lp(a)", "LDL rule (rho=0.41)")
OCF = O["primary_with_assumption_uncertainty"]["OCEAN(a)-Outcomes"]; ACF = O["primary_with_assumption_uncertainty"]["ACCLAIM-Lp(a)"]
G = pd.DataFrame(O["grid"])
def grange(t, s):
    g = G[(G.trial == t) & (G.scenario == s)]; return g.HR.min(), g.HR.max(), g.power.min(), g.power.max()
SHA = open(REGD + "code_snapshot_sha256.txt").read().strip() if os.path.exists(REGD + "code_snapshot_sha256.txt") else "[SHA-256 of code snapshot zip]"
DATE = "December 13, 2026"
def hr3(f): return f"{f['HR']:.2f} ({f['lo']:.2f}–{f['hi']:.2f})"
SCEN = ["LDL rule (rho=0.41)", "Half of LDL rule (rho=0.20)", "No short-term effect (rho=0)", "Cumulative exposure", "Lifelong (no scaling)"]
SLAB = {"LDL rule (rho=0.41)": "LDL-equivalence rule (ρ = 0.41), primary", "Half of LDL rule (rho=0.20)": "Half of the LDL-equivalence fraction (ρ = 0.20)",
        "No short-term effect (rho=0)": "No short-term effect (ρ = 0)", "Cumulative exposure": "Cumulative exposure (ρ ≈ 0.03)", "Lifelong (no scaling)": "Lifelong, no scaling (ρ = 1)"}

d = new_doc(10.5)
p = para(d, "Pre-registered scenario projections for the OCEAN(a)-Outcomes and ACCLAIM-Lp(a) outcome trials from a Mendelian randomization analysis", size=15); p.runs[0].bold = True
para(d, "Registration document for OSF Registries (not a preprint)", italic=True, size=10)
para(d, "Ali Mirza, B.S.", space_after=0); para(d, "University of Connecticut School of Medicine, Farmington, CT, USA", italic=True)
para(d, f"Document date: {DATE}. Registration type: OSF Open-Ended Registration (or OSF Preregistration).", size=10)
para(d, f"Code snapshot: Forecast_registration_code_snapshot.zip, SHA-256 {SHA}", size=9)

d.add_heading("1. Summary", level=1)
para(d, "This document records, before either trial reports, the hazard ratios that a Mendelian randomization (MR) analysis of lipoprotein(a) [Lp(a)] yields for two ongoing outcome trials, OCEAN(a)-Outcomes (olpasiran) and ACCLAIM-Lp(a) (lepodisiran), under stated assumptions. These are scenario projections, not predictions of fact: the projected hazard ratio depends strongly on an assumption about how much of the lifelong genetic effect can appear during a few years of treatment, and that assumption is not established. Neither trial has reported results. The purpose of the registration is to show that these projections, and the rules for scoring them, were fixed before the readouts, so that a later short scoring letter can compare the reported results with them without choosing the comparison after the fact.")

d.add_heading("2. Rationale", level=1)
para(d, "In Lp(a)HORIZON, pelacarsen lowered Lp(a) substantially but did not significantly reduce major adverse cardiovascular events. A separate, unpublished MR analysis by the author (hereafter the HORIZON MR analysis) translated genetic estimates of the Lp(a)–coronary heart disease and Lp(a)–stroke associations into a projected trial hazard ratio and compared it with the HORIZON result. The same translation can be applied, before the fact, to the two ongoing trials, which are expected to achieve larger absolute Lp(a) reductions and therefore to be more informative. Because the HORIZON analysis was specified after its trial result was known, its estimates are treated here only as inputs and as a source of method; the projections in this registration use the same locked inputs and code and are not revised in light of any later information.")

d.add_heading("3. Timing and prior knowledge", level=1)
for t in ["As of December 13, 2026, ClinicalTrials.gov lists both trials as active, not recruiting, with no posted results (Section 10).",
          "The HORIZON trial result (hazard ratio 1.02 for the primary endpoint) is known and was used to specify the HORIZON MR analysis. It is therefore prior knowledge; it is not used as an input to the projections below except that it motivates the scenario set.",
          "The projections were computed on December 13, 2026 with the code snapshot listed above. No projection was changed after that computation.",
          "The registration will be posted on OSF Registries. The OSF time stamp is the evidence of timing; this document does not claim a time stamp until it is posted."]:
    para(d, "• " + t)

d.add_heading("4. Data sources", level=1)
table(d, ["Role", "Source", "Details", "Access"], [
 ["Exposure GWAS", "UK Biobank Lp(a), Neale Lab round 2, field 30790 (raw values)", "n = 273,896; effects in nmol/L per allele; GRCh37", "http://www.nealelab.is/uk-biobank (UK Biobank application 31063)"],
 ["Outcome GWAS (coronary)", "FinnGen release 12, I9_CHD (major coronary heart disease event)", "56,650 cases / 443,698 controls; no participants shared with UK Biobank", "https://www.finngen.fi/en/access_results"],
 ["Outcome GWAS (stroke)", "FinnGen release 12, I9_STR (stroke excluding subarachnoid hemorrhage)", "34,110 cases / 450,023 controls", "https://www.finngen.fi/en/access_results"],
 ["LD reference", "1000 Genomes Phase 3, European-ancestry samples", "503 samples; GRCh37", "https://www.internationalgenome.org"],
 ["Scaling inputs", "Cholesterol Treatment Trialists' Collaboration 2010 (relative risk 0.78 per 1 mmol/L LDL cholesterol); Burgess et al. 2018 (genetic odds ratio 0.855 per 10 mg/dL LDL cholesterol)", "Used to form the LDL-equivalence fraction", "Published papers"],
 ["Trial registry: OCEAN(a)-Outcomes", "ClinicalTrials.gov NCT05581303", "Olpasiran, sponsor Amgen; Lp(a) ≥200 nmol/L; enrollment 7,297 (actual)", "https://clinicaltrials.gov/study/NCT05581303"],
 ["Trial registry: ACCLAIM-Lp(a)", "ClinicalTrials.gov NCT06292013", "Lepodisiran, sponsor Eli Lilly; Lp(a) ≥175 nmol/L; adults with established ASCVD, or age ≥55 years at risk for a first cardiovascular event; enrollment 17,300 (estimated, including about 1,700 in a dosing addendum)", "https://clinicaltrials.gov/study/NCT06292013"],
 ["Drug effect on Lp(a)", "OCEAN(a)-DOSE (O'Donoghue et al., N Engl J Med 2022); ALPACA (Nissen et al., N Engl J Med 2025)", "Phase 2 placebo-adjusted reductions used as assumptions", "Published papers"]], widths=[1.3, 2.3, 1.9, 1.6], size=8)

d.add_heading("5. Method", level=1)
d.add_heading("5.1 Genetic estimates", level=2)
para(d, "Instruments were 68 LPA-locus variants associated with Lp(a) (P < 5 × 10⁻⁸, minor allele frequency ≥1%, imputation INFO ≥0.8), clumped at r² < 0.01 within 2 Mb using the 1000 Genomes European panel, with palindromic variants removed. The primary estimator was inverse-variance weighted MR with multiplicative random effects. The estimates used as inputs (per nmol/L log odds ratio, standard error) are: coronary heart disease " + f"{O['genetic']['CHD'][0]:.6f} ({O['genetic']['CHD'][1]:.6f})" + " and stroke " + f"{O['genetic']['STR'][0]:.6f} ({O['genetic']['STR'][1]:.6f})" + ". These are the locked estimates of the HORIZON MR analysis.")
d.add_heading("5.2 Translation to a trial hazard ratio", level=2)
para(d, "Projected ln(HR) = −Δ × ρ × β_endpoint, where Δ is the assumed time-averaged placebo-adjusted absolute Lp(a) reduction (nmol/L), ρ is the assumed fraction of the lifelong genetic effect expressed during the trial, and β_endpoint is the genetic log odds ratio for the trial's primary endpoint. Odds ratios from case-control GWAS are treated as approximating hazard ratios.")
for t in ["OCEAN(a)-Outcomes primary endpoint (registry): time to coronary heart disease death, myocardial infarction or urgent coronary revascularization. β_endpoint is the FinnGen coronary heart disease estimate.",
          f"ACCLAIM-Lp(a) primary endpoint (registry): time to first event of the MACE-4 composite (cardiovascular death, nonfatal myocardial infarction, nonfatal ischemic stroke, urgent coronary revascularization). β_endpoint is the weighted combination of the coronary and stroke estimates used for the HORIZON 4-point MACE: weights myocardial infarction {O['weights']['MI']:.3f}, urgent coronary revascularization {O['weights']['Urgent coronary revascularization']:.3f}, stroke {O['weights']['Stroke']:.3f} and cardiovascular death {O['weights']['CV death']:.3f}, with half of cardiovascular deaths assigned the coronary estimate. The weights come from the component event counts reported in the HORIZON trial."]:
    para(d, "• " + t)
d.add_heading("5.3 Scaling rule", level=2)
para(d, f"The primary scenario uses an LDL cholesterol-equivalence rule: ρ = ln(0.78) / [3.867 × ln(0.855)] = {O['ldl_rule_fraction_median']:.2f} (median of the Monte Carlo draws), where 0.78 is the randomized relative risk per 1 mmol/L lower LDL cholesterol over about 5 years and 0.855 is the genetic odds ratio per 10 mg/dL. This rule is a modeling choice taken from LDL cholesterol; it is not established for Lp(a), and it is treated as one scenario among several. The alternative scenarios are: half of that fraction (ρ = 0.20), no short-term effect (ρ = 0), cumulative exposure (ρ = (T/2)/62, about 0.03), and no scaling (ρ = 1, the full lifelong effect).")
d.add_heading("5.4 Exposure contrast and uncertainty", level=2)
para(d, "Δ = assumed median baseline Lp(a) × assumed on-drug placebo-adjusted proportional reduction × assumed adherence factor. Uncertainty in the genetic estimates and in the scaling anchors is propagated with 200,000 Monte Carlo draws (fixed seed 20261213). The interval of a projection is the 2.5th to 97.5th percentile of the draws and reflects only that uncertainty, not uncertainty in the assumptions. To also reflect assumption uncertainty, the primary scenario is recomputed with baseline Lp(a) drawn uniformly from ±40 nmol/L around the assumed value and adherence drawn uniformly from 0.75 to 1.00; this gives the assumption-inclusive interval used for scoring (Section 8). Event counts affect only the descriptive power figures, not the projected hazard ratio.")

d.add_heading("6. Pre-specified scenario projections", level=1)
d.add_heading("6.1 Primary projection for each trial", level=2)
para(d, "The primary projection is the LDL-equivalence scenario (ρ = 0.41) with the base-case assumptions in Section 7. The scoring interval is the assumption-inclusive interval.")
table(d, ["Trial", "Primary endpoint", "Assumed Δ (nmol/L)", "Primary projected HR (95% interval, genetic and scaling uncertainty only)", "Assumption-inclusive 95% interval (used for scoring)", "Descriptive power*"], [
 ["OCEAN(a)-Outcomes", "CHD death, MI or urgent coronary revascularization", f"{OC['delta_nmol']:.0f}", hr3(OC), f"{OCF['HR']:.2f} ({OCF['lo']:.2f}–{OCF['hi']:.2f})", f"{OC['power']*100:.0f}%"],
 ["ACCLAIM-Lp(a)", "MACE-4 (CV death, MI, ischemic stroke, urgent coronary revascularization)", f"{AC['delta_nmol']:.0f}", hr3(AC), f"{ACF['HR']:.2f} ({ACF['lo']:.2f}–{ACF['hi']:.2f})", f"{AC['power']*100:.0f}%"]], widths=[1.2, 1.7, 0.7, 1.4, 1.3, 0.7], size=8)
para(d, "*Descriptive power is the probability that the trial would reject a hazard ratio of 1 at two-sided α = 0.05 if the projected hazard ratio were the true value, using the assumed event count. It is not a property of the projection's accuracy.", size=8)
d.add_heading("6.2 Alternative scenarios (secondary, reported for transparency)", level=2)
rows = []
for t, key in [("OCEAN(a)-Outcomes", "OCEAN(a)-Outcomes"), ("ACCLAIM-Lp(a)", "ACCLAIM-Lp(a)")]:
    for s in SCEN:
        f = F(key, s)
        if s.startswith("LDL") or s.startswith("Half") or s.startswith("Cumul"):
            a, b, c, e = grange(t, s); rng_ = f"{a:.2f}–{b:.2f}"
        else: rng_ = "—"
        rows.append([t, SLAB[s], hr3(f), rng_, f"{f['power']*100:.0f}%"])
table(d, ["Trial", "Scenario", "Projected HR (95% interval)", "Range of projected HR across assumption grid", "Descriptive power"], rows, widths=[1.3, 2.2, 1.3, 1.2, 0.8], size=8)
para(d, "Assumption grid: baseline Lp(a) ±40 nmol/L, event count ±25%, adherence 0.75, 0.90 or 1.00 (27 combinations). The no-effect and lifelong scenarios are fixed by definition or vary only through baseline and adherence.", size=8)
d.add_heading("6.3 How to read the projections", level=2)
para(d, "The scenarios span a wide range, from a hazard ratio near 1.0 (no short-term effect) to well below the primary projection (lifelong effect). The primary projection is one point in that range. Nothing in this registration asserts that the LDL-equivalence scenario is correct, and the HORIZON result does not establish it: the HORIZON MR analysis found the observed HORIZON hazard ratio not significantly different from its LDL-equivalence projection (P = 0.065) and estimated the expressed fraction imprecisely (−0.08, 95% CI −0.59 to 0.42).")

d.add_heading("7. Assumptions", level=1)
table(d, ["Assumption", "OCEAN(a)-Outcomes", "ACCLAIM-Lp(a)", "Basis", "Varied in grid"], [
 ["Median baseline Lp(a)", "290 nmol/L", "250 nmol/L", "Author's assumption: HORIZON median 236 nmol/L at ≥149; OCEAN(a)-DOSE 260 at >150; ALPACA 254 at ≥175", "±40 nmol/L"],
 ["On-drug placebo-adjusted Lp(a) reduction", "95%", "94%", "OCEAN(a)-DOSE (about 97–101% at week 36, 75–225 mg); ALPACA (93.9%, days 60–180, 400 mg)", "No (captured partly by adherence)"],
 ["Adherence factor", "0.90", "0.90", "Author's assumption (about 20% stop, spread evenly)", "0.75, 0.90, 1.00"],
 ["Time-averaged Δ", f"{OC['delta_nmol']:.0f} nmol/L", f"{AC['delta_nmol']:.0f} nmol/L", "Baseline × reduction × adherence", "Through the rows above"],
 ["Median follow-up", "4.0 years", "3.5 years", "Author's assumption from start and completion dates", "No"],
 ["Placebo event rate", "2.5% per year (coronary composite)", "2.0% per year (MACE-4)", "Author's assumption", "No"],
 ["Projected primary events", f"{OC['events']:.0f}", f"{AC['events']:.0f}", "N × (1 − exp(−rate × follow-up)); N = 7,297 and 15,600", "±25%"],
 ["Scaling fraction ρ (primary)", "0.41", "0.41", "LDL-equivalence rule (Section 5.3)", "Alternative scenarios"],
 ["Endpoint mapping", "Coronary estimate only", "HORIZON MACE weights", "Registry endpoint definitions", "No"],
 ["Analysis population", "Intention to treat as reported", "Intention to treat as reported", "—", "No"]], widths=[1.5, 1.2, 1.2, 2.2, 1.0], size=7.5)

d.add_heading("8. Pre-specified scoring rule", level=1)
para(d, "Each trial is scored separately when its primary results are published or presented in full. The score uses the trial's reported primary-endpoint hazard ratio and 95% confidence interval for the comparison of active drug with placebo in the intention-to-treat population.")
d.add_heading("8.1 Primary score", level=2)
for t in ["Interval check: the observed hazard ratio is recorded as inside or outside the assumption-inclusive 95% interval of the primary projection (OCEAN(a)-Outcomes " + f"{OCF['lo']:.2f}–{OCF['hi']:.2f}" + "; ACCLAIM-Lp(a) " + f"{ACF['lo']:.2f}–{ACF['hi']:.2f}" + "), with the bounds included. The fixed-assumption interval is also reported, as a secondary description.",
          "Difference test: z = [ln(HR_observed) − ln(HR_projected)] / √(SE_observed² + SD_projected²), where SE_observed = [ln(upper 95% limit) − ln(lower 95% limit)] / 3.92 and SD_projected is the standard deviation of the projected ln(HR) across the draws that form the assumption-inclusive interval. The test is two-sided at α = 0.05. The null hypothesis is that the observed and projected log hazard ratios are equal.",
          "Reporting: the interval result and the exact P value are both reported. A P value above 0.05 is described as 'not significantly different from the projection' and is not described as agreement, confirmation or validation, because a non-significant test can reflect limited precision. A P value below 0.05 is described as a significant difference, with its direction.",
          "Multiplicity: the two trials are scored separately and the P values are reported unadjusted, with a statement that two primary tests are made. A Holm-adjusted P value across the two trials is also reported once both have been scored."]:
    para(d, "• " + t)
d.add_heading("8.2 Secondary scores", level=2)
for t in ["The same interval check and z test are applied to each alternative scenario (half LDL-equivalence, cumulative exposure, lifelong). These are descriptive and unadjusted, and no conclusion about which scenario is 'correct' is drawn from a single trial.",
          "The no-effect scenario (projected HR 1.00) has no forecast variance, so it is scored only by reporting the trial's own result against the null hypothesis of no effect (the trial's reported hazard ratio, confidence interval and P value).",
          "If the trial reports a different primary endpoint from the registry definition recorded here, the scoring uses the registered endpoint if it is reported; otherwise the discrepancy is reported and the scoring is labeled as deviating from the registration.",
          "If the reported analysis is not intention to treat, or the confidence interval is not reported, the scoring states what was used and is labeled as a deviation.",
          "The code that applies the scoring rule is score_readout.py in the code snapshot."]:
    para(d, "• " + t)
d.add_heading("8.3 What the score can and cannot show", level=2)
para(d, "A scored result describes how the observed hazard ratio compares with one scenario projection. It does not by itself establish or refute a causal effect of Lp(a), the correctness of the scaling rule, or the adequacy of either trial's power. Any later letter will use this wording.")

d.add_heading("9. Deviations and updates", level=1)
para(d, "Any change made after registration will be recorded as a dated amendment on OSF, with the reason, and the original version will remain visible. Projections will not be revised after a trial reports. If registry information changes before a readout (for example the primary endpoint definition), the change will be noted in the scoring letter.")

d.add_heading("10. Trial status at registration", level=1)
table(d, ["Trial", "Registry", "Status", "Primary completion (estimated)", "Registry last updated", "Results posted"], [
 ["OCEAN(a)-Outcomes", "NCT05581303", "Active, not recruiting", "March 31, 2028", "October 27, 2026", "No"],
 ["ACCLAIM-Lp(a)", "NCT06292013", "Active, not recruiting", "March 2029", "December 8, 2026", "No"]], widths=[1.4, 1.1, 1.2, 1.3, 1.1, 0.7], size=8)
para(d, "Checked on ClinicalTrials.gov on December 13, 2026 (ET) through the registry's public API.", size=8)

d.add_heading("11. Reproducibility", level=1)
para(d, f"The code snapshot (forecast_registered.py, score_readout.py, and the locked MR input tables mr_results_locked.tsv and mvmr_results.tsv) is archived as Forecast_registration_code_snapshot.zip with SHA-256 {SHA}. Running forecast_registered.py reproduces the projections in Section 6. The snapshot replays the random-number stream of the locked HORIZON translation so that the registered values match those in that analysis.")

d.add_heading("12. Declarations", level=1)
para(d, "Data: public summary statistics and public registry records only. Ethics approval: not required. Funding: none. Conflicts of interest: none declared. AI assistance: analysis code and drafting were AI-assisted; the author is responsible for the content. Related work: the HORIZON MR analysis is unpublished and is being prepared for submission; this registration does not include its results beyond the inputs and the statements in Sections 2 and 6.3.")

d.add_heading("References", level=1)
refs = ["Cho L, Nicholls SJ, Frndak S, et al. Pelacarsen and cardiovascular outcomes in patients with high lipoprotein(a). N Engl J Med. Published online November 7, 2026. doi:10.1056/NEJMoa2610159",
 "Burgess S, Ference BA, Staley JR, et al. Association of LPA variants with risk of coronary disease and the implications for lipoprotein(a)-lowering therapies: a Mendelian randomization analysis. JAMA Cardiol. 2018;3:619-627.",
 "Cholesterol Treatment Trialists' (CTT) Collaboration. Efficacy and safety of more intensive lowering of LDL cholesterol: a meta-analysis of data from 170,000 participants in 26 randomised trials. Lancet. 2010;376:1670-1681.",
 "Kurki MI, Karjalainen J, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. Nature. 2023;613:508-518.",
 "O'Donoghue ML, Rosenson RS, Gencer B, et al. Small interfering RNA to reduce lipoprotein(a) in cardiovascular disease. N Engl J Med. 2022;387:1855-1864.",
 "Nissen SE, Ni W, Shen X, et al. Lepodisiran — a long-duration small interfering RNA targeting lipoprotein(a). N Engl J Med. 2025;392:1673-1683.",
 "ClinicalTrials.gov. NCT05581303 (OCEAN(a)-Outcomes) and NCT06292013 (ACCLAIM-Lp(a)). Accessed December 13, 2026."]
for i, r in enumerate(refs, 1): para(d, f"{i}. {r}", size=9, space_after=2)
d.save(REGD + "Forecast_registration_OCEANa_ACCLAIM.docx")
print("doc ok")
exec(open("/workspace/lpa-horizon/v4build/v3work/v3_common.py").read())
set_props(REGD + "Forecast_registration_OCEANa_ACCLAIM.docx"); to_pdf(REGD + "Forecast_registration_OCEANa_ACCLAIM.docx")

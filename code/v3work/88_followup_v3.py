
import sys
sys.path.insert(0, "/workspace/lpa-horizon/v4build/analysis")
exec(open("/workspace/lpa-horizon/v4build/analysis/docs_common.py").read())
REGD = "/workspace/lpa-horizon/v4build/v3/forecast_registration/"
O = json.load(open(REGD + "code_snapshot/forecast_registered_outputs.json"))
OCF = O["primary_with_assumption_uncertainty"]["OCEAN(a)-Outcomes"]; ACF = O["primary_with_assumption_uncertainty"]["ACCLAIM-Lp(a)"]
SHA = open(REGD + "code_snapshot_sha256.txt").read().strip()
d = new_doc(11)
p = para(d, "Follow-up letter template: scoring the pre-registered scenario projections for [OCEAN(a)-Outcomes / ACCLAIM-Lp(a)]", size=14); p.runs[0].bold = True
para(d, "Template prepared December 13, 2026. Items in square brackets are completed when the trial reports. One letter per trial.", italic=True, size=9.5)
para(d, "Ali Mirza, B.S.", space_after=0); para(d, "University of Connecticut School of Medicine, Farmington, CT, USA", italic=True)
para(d, "Target length: about 600–800 words plus one table. Choose the journal after the readout.", size=9.5, italic=True)

d.add_heading("Opening", level=2)
para(d, "[Trial name] reported on [date]: [drug] versus placebo gave a primary-endpoint hazard ratio of [HR] (95% CI [low]–[high]; P = [P]) for [primary endpoint] over a median follow-up of [x] years, with a time-averaged placebo-adjusted lipoprotein(a) reduction of [y] nmol/L [if reported]. Before either ongoing lipoprotein(a) outcome trial reported, we registered scenario projections for both trials on OSF Registries ([registration DOI/link], registered [date]). This letter scores the registered projection for [trial] using the pre-specified rule.")

d.add_heading("Methods (written in full)", level=2)
para(d, f"The registered projections were derived from a two-sample Mendelian randomization analysis. The exposure was UK Biobank lipoprotein(a) (Neale Lab, n = 273,896; nmol/L), and the outcomes were FinnGen release 12 coronary heart disease and stroke, using 68 independent LPA-locus variants and inverse-variance weighted estimation with multiplicative random effects. The projected log hazard ratio was −Δ × ρ × β, where Δ is the assumed time-averaged placebo-adjusted absolute lipoprotein(a) reduction, ρ is the assumed fraction of the lifelong genetic effect expressed during the trial, and β is the genetic estimate for the trial's primary endpoint (the coronary estimate for OCEAN(a)-Outcomes; the coronary and stroke estimates weighted by the composition of the HORIZON four-point endpoint for ACCLAIM-Lp(a)). The primary scenario used an LDL cholesterol-equivalence rule (ρ = 0.41); alternative scenarios were half that fraction (ρ = 0.20), no short-term effect (ρ = 0), cumulative exposure (ρ ≈ 0.03) and no scaling (ρ = 1). Uncertainty in the genetic estimates and scaling anchors was propagated with 200,000 Monte Carlo draws. The primary scoring interval also includes uncertainty in the assumed baseline lipoprotein(a) (±40 nmol/L, uniform) and adherence (0.75–1.00, uniform). The registered primary projections were {OCF['HR']:.2f} (assumption-inclusive 95% interval {OCF['lo']:.2f}–{OCF['hi']:.2f}) for OCEAN(a)-Outcomes and {ACF['HR']:.2f} ({ACF['lo']:.2f}–{ACF['hi']:.2f}) for ACCLAIM-Lp(a).")
para(d, "Scoring followed the registration. First, the observed primary-endpoint hazard ratio was recorded as inside or outside the assumption-inclusive interval, bounds included. Second, a two-sided z test compared the observed and projected log hazard ratios: z = [ln(HR observed) − ln(HR projected)] / √(SE observed² + SD projected²), where SE observed = [ln(upper 95% limit) − ln(lower 95% limit)] / 3.92 and SD projected is the standard deviation of the projected log hazard ratio across the draws forming the assumption-inclusive interval. Tests use α = 0.05. A P value above 0.05 is described as 'not significantly different from the projection' and is not interpreted as agreement or confirmation. The two trials are scored separately; P values are reported unadjusted, and a Holm-adjusted value is added once both trials have been scored. Alternative scenarios were scored in the same way as descriptive, unadjusted secondary analyses. The no-effect scenario is assessed only by the trial's own result against a hazard ratio of 1. The scoring code is score_readout.py in the registered code snapshot (SHA-256 " + SHA + ").")

d.add_heading("Results (complete at readout)", level=2)
table(d, ["Item", "[Trial]"], [
 ["Observed primary-endpoint HR (95% CI); P", "[HR] ([low]–[high]); [P]"],
 ["Registered primary projection (assumption-inclusive interval)", f"OCEAN(a)-Outcomes: {OCF['HR']:.2f} ({OCF['lo']:.2f}–{OCF['hi']:.2f}); ACCLAIM-Lp(a): {ACF['HR']:.2f} ({ACF['lo']:.2f}–{ACF['hi']:.2f})"],
 ["Observed HR inside the primary interval?", "[inside / outside]"],
 ["z; two-sided P, observed vs primary projection", "[z]; [P]"],
 ["Holm-adjusted P (after both trials are scored)", "[P] or [not yet available]"],
 ["Observed HR inside the fixed-assumption interval?", "[inside / outside]"],
 ["Secondary scenarios: half LDL-equivalence / cumulative / lifelong (inside?; P)", "[…] / […] / […]"],
 ["No-effect scenario: trial result against HR 1", "[HR, CI, P]"],
 ["Deviations from the registration", "[none / describe]"]], widths=[3.6, 2.9], size=9)
para(d, "[Narrative: state the interval result and the exact P value. If P > 0.05, write 'not significantly different from the projection', and do not write that the projection was confirmed, validated or matched. If P < 0.05, state the direction of the difference. Report the achieved lipoprotein(a) reduction and compare it with the assumed value, as description only.]")

d.add_heading("Comment (complete at readout)", level=2)
para(d, "[Two to four sentences. Keep to what the score shows: how the observed hazard ratio compares with one scenario projection. Do not conclude that lipoprotein(a) lowering is or is not causal, that the scaling rule is correct, or that the trial was adequately powered, from this comparison alone. Note the dependence of the projections on assumptions, and any deviation from the registration.]")

d.add_heading("Declarations", level=2)
para(d, "Registration: OSF Registries [DOI/link], registered [date]. Data: public summary statistics and the trial's published results. Funding: none. Disclosures: none. AI assistance: [state].")
d.add_heading("References (to finalize at readout)", level=2)
for r in ["1. Registration record: [citation].", "2. [Trial] primary publication: [citation].", "3. Cho L, et al. Pelacarsen and cardiovascular outcomes in patients with high lipoprotein(a). N Engl J Med. 2026.", "4. Burgess S, et al. JAMA Cardiol. 2018;3:619-627.", "5. Kurki MI, et al. FinnGen. Nature. 2023;613:508-518."]:
    para(d, r, size=9.5, space_after=2)
d.save(REGD + "Followup_letter_template.docx")
print("template ok")
exec(open("/workspace/lpa-horizon/v4build/v3work/v3_common.py").read())
set_props(REGD + "Followup_letter_template.docx"); to_pdf(REGD + "Followup_letter_template.docx")

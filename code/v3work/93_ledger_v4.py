import pandas as pd, json, csv
B="/workspace/lpa-horizon/v4build/"; L=B+"analysis/locked/"; O=B+"v3work/locked/"; X=B+"v3work/out/"
TR=pd.read_csv(L+"translation_locked.tsv",sep="\t"); RV=json.load(open(L+"reversibility.json"))
HS=pd.read_csv(X+"sensitivity_all_with_holm.tsv",sep="\t"); DES=pd.read_csv(X+"design_tests.tsv",sep="\t")
EX=json.load(open(X+"v3_extras.json")); N=json.load(open(X+"v3_new_results.json")); M=json.load(open(O+"v3_more_results.json"))
MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t"); DG=pd.read_csv(L+"mr_diagnostics.tsv",sep="\t")
LDL=pd.read_csv(O+"ldl_rho_own.tsv",sep="\t"); LP=pd.read_csv(O+"ldl_rho_own_predictions.tsv",sep="\t")
FC=pd.read_csv(L+"forecasts.tsv",sep="\t")
rows=[]
def add(c,v,src): rows.append([c,v,src])
p=TR.iloc[0]
add("Primary predicted HR (LDL-equivalence scaling)",f"{p.pred_HR:.3f} ({p.lo:.3f}-{p.hi:.3f})","analysis/locked/translation_locked.tsv")
add("Primary predicted vs observed P",f"{p.p_consistency:.4f}","analysis/locked/translation_locked.tsv")
add("Primary estimated power",f"{p.power:.3f}","analysis/locked/translation_locked.tsv")
lf=TR[TR.scenario=="Lifelong (no scaling)"].iloc[0]
add("Lifelong predicted HR",f"{lf.pred_HR:.4f} ({lf.lo:.4f}-{lf.hi:.4f})","analysis/locked/translation_locked.tsv")
add("Lifelong vs observed P",f"{lf.p_consistency:.2e}","analysis/locked/translation_locked.tsv")
add("LDL-equivalence fraction rho",f"{RV['ldl_rule_fraction']:.5f}","analysis/locked/reversibility.json")
add("Fraction estimated from observed HR",f"{RV['rho_hat']:.3f} ({RV['rho_lo']:.3f} to {RV['rho_hi']:.3f})","analysis/locked/reversibility.json")
add("Fraction at observed lower CI (MACE)",f"{RV['max_fraction_MACE']:.4f}","analysis/locked/reversibility.json")
add("Design assumption as fraction of lifelong effect",f"{EX['design_fraction_primary']:.4f}","v3work/out/v3_extras.json")
add("Fraction at observed lower CI, range across 28 specifications",f"{EX['fraction_bound_range'][0]:.3f}-{EX['fraction_bound_range'][1]:.3f}","v3work/out/v3_extras.json")
add("Upper CI of estimated fraction, range across 28 specifications",f"{EX['fraction_est_hi_range'][0]:.3f}-{EX['fraction_est_hi_range'][1]:.3f}","v3work/out/v3_extras.json")
add("Design fraction, range across 28 specifications",f"{EX['design_fraction_range'][0]:.3f}-{EX['design_fraction_range'][1]:.3f}","v3work/out/v3_extras.json")
add("Upper bound below design fraction in every specification",str(EX["all_bound_below_design_fraction"]),"v3work/out/v3_extras.json")
add("Sensitivity specifications of 4-point MACE",str(EX["n_sensitivity"]),"v3work/out/v3_extras.json")
add("Sensitivity specifications with unadjusted P<0.05",str(EX["n_sens_unadj_lt05"]),"v3work/out/v3_extras.json")
add("Sensitivity specifications significant after Holm",str(EX["n_sens_holm_lt05"])+": "+"; ".join(EX["sens_holm_lt05"]),"v3work/out/v3_extras.json")
add("Primary vs observed P, simulation-based check",f"{EX['p_primary_simulation']:.5f}","v3work/out/v3_extras.json")
add("Lifelong vs observed P, simulation-based check",f"{EX['p_lifelong_simulation']:.5f}","v3work/out/v3_extras.json")
add("Design-share range and primary",f"{EX['design_fraction_range'][0]:.3f}-{EX['design_fraction_range'][1]:.3f}; primary {EX['design_fraction_primary']:.3f}","v3work/out/v3_extras.json")
add("Attenuation factor at which lifelong vs observed P reaches 0.05",f"{EX['attenuation_factor_lifelong_P05']:.3f}","v3work/out/v3_extras.json")
for _,s in DES.iterrows(): add(f"Observed vs design assumption 0.805: {s.population}",f"{s.observed_HR:.2f} ({s.lo:.2f}-{s.hi:.2f}); P={s.p_vs_design:.6f}","v3work/out/design_tests.tsv")
for _,s in HS.iterrows(): add(f"Specification: {s.scenario.replace(' (v1.0 approach)','')}",f"HR {s.pred_HR:.3f} ({s.lo:.3f}-{s.hi:.3f}); P={s.p_consistency:.4f}; Holm P={s.p_holm:.4f}","v3work/out/sensitivity_all_with_holm.tsv")
for _,s in MR[(MR.set=="cisLPA_r2<0.01")&(MR.method.isin(["IVW (MRE)","Weighted median","MR-Egger"]))].iterrows():
    add(f"MR {s.outcome}, {s.method}, OR per 50 nmol/L",f"{s.OR_per50:.3f} ({s.OR_per50_lo:.3f}-{s.OR_per50_hi:.3f})"+(f"; Egger intercept P={s.int_p:.3f}" if s.method=="MR-Egger" else ""),"analysis/locked/mr_results_locked.tsv")
for _,s in DG.iterrows(): add(f"Instrument diagnostics {s.outcome}",f"k={s.k}; mean F={s.meanF:.1f}; min F={s.minF:.1f}; I2={s.I2:.3f}","analysis/locked/mr_diagnostics.tsv")
S=N["subpop90"]
add(">=90 mg/dL estimated time-averaged Lp(a) difference",f"{S['delta90']:.2f} nmol/L (baseline-ratio only {S['delta90_baseline_only']:.2f})","v3work/out/v3_new_results.json")
for k in ["primary","primary_baseline_ratio_only","lifelong"]:
    x=S[k]; add(f">=90 mg/dL {k} prediction",f"{x['pred_HR']:.3f} ({x['lo']:.3f}-{x['hi']:.3f}); P={x['p_vs_observed']:.4f}; power={x['power']:.3f}","v3work/out/v3_new_results.json")
add(">=90 mg/dL fraction at observed lower CI / design fraction",f"{S['fraction']['fraction_at_obs_lower_CI']:.3f} / {S['fraction']['design_fraction']:.3f}","v3work/out/v3_new_results.json")
for k,v in N["ischemic_stroke_MR"].items(): add(f"Ischemic stroke MR: {k}",f"k={v['k']}; OR per 50 nmol/L {v['OR50']:.3f} ({v['OR50_lo']:.3f}-{v['OR50_hi']:.3f})","v3work/out/v3_new_results.json")
for k in ["ischemic_primary","ischemic_lifelong","megastroke_primary","megastroke_lifelong","stroke_component_prediction_ischemic"]:
    x=N[k]; add(f"Ischemic stroke sensitivity: {k}",f"{x['pred_HR']:.3f} ({x['lo']:.3f}-{x['hi']:.3f}); P={x['p_vs_observed']:.5f}","v3work/out/v3_new_results.json")
for k in [k for k in M if k.startswith("ceiling_")]:
    x=M[k]; add(f"Assay-range sensitivity {k}: primary",f"{x['primary']['pred_HR']:.3f} ({x['primary']['lo']:.3f}-{x['primary']['hi']:.3f}); P={x['primary']['p_vs_observed']:.4f}","v3work/locked/v3_more_results.json")
    add(f"Assay-range sensitivity {k}: lifelong",f"{x['lifelong']['pred_HR']:.3f} ({x['lifelong']['lo']:.3f}-{x['lifelong']['hi']:.3f}); P={x['lifelong']['p_vs_observed']:.6f}","v3work/locked/v3_more_results.json")
add("Unscaled MACE, MI-specific estimate on MI",f"{M['E2_unscaled_MI_specific_on_MI']['pred_HR']:.3f}","v3work/locked/v3_more_results.json")
for k,v in M["E2_weights"].items(): add(f"Component weight: {k}",f"{v:.4f}","v3work/locked/v3_more_results.json")
for _,s in LDL.iterrows(): add(f"Own LDL->CHD {s.instrument_set}, {s.trial_anchor}",f"k={s.k}; OR {s.OR_per_mmol:.3f} ({s.OR_lo:.3f}-{s.OR_hi:.3f}); Egger intercept {s.egger_intercept:.4f} (P={s.egger_intercept_p:.4f}); rho {s.rho:.3f} ({s.rho_lo:.3f}-{s.rho_hi:.3f})","v3work/locked/ldl_rho_own.tsv")
for _,s in LP.iterrows(): add(f"Prediction with own rho: {s.instrument_set}, {s.trial_anchor}",f"rho {s.rho_median:.3f}; HR {s.pred_HR:.3f} ({s.lo:.3f}-{s.hi:.3f}); P={s.p_vs_observed:.4f}","v3work/locked/ldl_rho_own_predictions.tsv")
for _,s in FC.iterrows(): add(f"Scenario projection {s.trial}: {s.model}",f"{s.pred_HR:.3f} ({s.lo:.3f}-{s.hi:.3f}); power {s.power:.3f}","analysis/locked/forecasts.tsv")
V4J=json.load(open(B+"v3work/out/v4_mr_endpoint.json")); EW4=pd.read_csv(B+"v3work/out/v4_endpoint_weight_bounds.tsv",sep="\t"); FL4=json.load(open(B+"v3work/out/v4_instrument_flow.json"))
add("Power-calculation assumption (NEJM Statistical Analysis)","HR 0.90 first 12 months, 0.764 thereafter; overall 0.805; 993 events, 88% power, one-sided alpha 0.0245","refs/nejm_main.txt")
add("NEJM Evidence on-treatment HR","380 (9.1%) vs 434 (10.4%); 0.98 (0.85-1.12)","refs/nejmevid_main.txt")
add("NEJM Evidence total primary events rate ratio","644 vs 646; 1.00 (0.87-1.14)","refs/nejmevid_main.txt")
EC=V4J["endpoint_counts"]
add("Component event total vs primary first events",f"{EC['component_total']} vs {EC['primary_first_events']}; excess {EC['excess_over_first_events']}","v3work/out/v4_mr_endpoint.json")
for _,s in EW4.iterrows(): add(f"Endpoint weights: {s.scenario}",f"weights {s.w_MI:.4f}/{s.w_revasc:.4f}/{s.w_stroke:.4f}/{s.w_cvdeath:.4f}; HR {s.pred_HR:.3f} ({s.lo:.3f}-{s.hi:.3f}); P={s.p_vs_observed:.4f}; upper fraction {s.fraction_est_hi:.3f}; design fraction {s.design_fraction:.3f}","v3work/out/v4_endpoint_weight_bounds.tsv")
for o,p in V4J["mr_presso"].items():
    add(f"MR-PRESSO {o}",f"global P={p['global_p']:.5f}; outliers {p['n_outliers']}"+(f" ({', '.join(p['outliers'])}); corrected OR {p['OR50_corrected'][0]:.3f} ({p['OR50_corrected'][1]:.3f}-{p['OR50_corrected'][2]:.3f}); distortion P={p['distortion_p']:.3f}" if p['n_outliers'] else ""),"v3work/out/v4_mr_endpoint.json")
for o,g in V4J["ld_aware_ivw_68"].items(): add(f"LD-aware IVW (68x68 LD) {o}",f"OR {g['OR50'][0]:.3f} ({g['OR50'][1]:.3f}-{g['OR50'][2]:.3f}); max r2 {g['max_r2']:.3f}","v3work/out/v4_mr_endpoint.json")
for k in ["ld_aware_prediction","presso_prediction"]:
    x=V4J[k]; add(f"Prediction with {k.replace('_prediction','')} estimates",f"HR {x['pred_HR']:.3f} ({x['lo']:.3f}-{x['hi']:.3f}); P={x['p_vs_observed']:.4f}; upper fraction {x['fraction_est_hi']:.3f}; design fraction {x['design_fraction']:.3f}","v3work/out/v4_mr_endpoint.json")
L4=V4J["loo"]; add("Leave-one-out point prediction range",f"{L4['point_pred_range'][0]:.3f}-{L4['point_pred_range'][1]:.3f} (all {L4['point_pred_full']:.3f}); fraction at lower CI {L4['fraction_bound_range'][0]:.3f}-{L4['fraction_bound_range'][1]:.3f}","v3work/out/v4_mr_endpoint.json")
f4=FL4["FinnGen_I9_CHD"]; add("Instrument flow (identical for CHD, STR, MI)","; ".join(f"{k} {v}" for k,v in f4.items()),"v3work/out/v4_instrument_flow.json")
CV=json.load(open(X+"v5_covariance.json")); CR={round(r["rho"],3):r for r in CV["rows"]}
add("CHD-stroke estimate correlation used in sensitivity (cross-trait LDSC)",f"{CV['rho_mr_estimates']:.4f}; LDSC error correlation {CV['rho_error_ldsc']:.4f}","v3work/out/v5_covariance.json")
for rr in CV["rows"]:
    q=rr["primary_041"]; l=rr["lifelong"]; w=rr["ldl_own_share"]; sh=rr["share"]
    add(f"Covariance sensitivity, correlation {rr['rho']:.3f}",f"primary HR {q['pred_HR']:.4f} ({q['lo']:.4f}-{q['hi']:.4f}) P={q['p']:.4f} power {q['power']:.4f}; lifelong {l['pred_HR']:.4f} ({l['lo']:.4f}-{l['hi']:.4f}); share {sh['est']:.4f} ({sh['lo']:.4f} to {sh['hi']:.4f}); own-LDL HR {w['pred_HR']:.4f} ({w['lo']:.4f}-{w['hi']:.4f}) P={w['p']:.4f}","v3work/out/v5_covariance.json")
with open(B+"v3/numbers_ledger.csv","w",newline="") as f:
    w=csv.writer(f); w.writerow(["claim","value","source_output_file"]); w.writerows(rows)
print(len(rows))

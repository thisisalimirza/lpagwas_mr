# ---- v3 tables S8-S13 (executed inside 82_supplement_v3.py before saving) ----
def hrf(m,lo,hi): return f"{m:.3f} ({lo:.3f}–{hi:.3f})" if (hi-lo)<0.01 else f"{m:.2f} ({lo:.2f}–{hi:.2f})"
d.add_heading("Table S8. All specifications: Holm-adjusted P values and fraction of the lifelong effect",level=3)
rows=[]
for _,r in HS.iterrows():
    fb="" if pd.isna(r.fraction_at_obs_lower_CI) else f"{r.fraction_at_obs_lower_CI:.3f}"
    fe="" if pd.isna(r.fraction_est_hi) else f"{r.fraction_est_hi:.3f}"
    dfr="" if pd.isna(r.design_fraction) else f"{r.design_fraction:.3f}"
    rows.append([r.family,r.scenario.replace(" (v1.0 approach)",""),hrf(r.pred_HR,r.lo,r.hi),p3(r.p_consistency),"" if pd.isna(r.p_holm) else p3(r.p_holm),fb,fe,dfr])
table(d,["Family","Specification","Predicted HR (95% interval)","P vs observed","Holm P","Fraction at observed lower CI","Upper 95% limit of estimated fraction","Design fraction"],rows,widths=[0.9,2.1,1.0,0.55,0.5,0.65,0.7,0.6],size=6.8)
para(d,f"Fraction columns are shown only for specifications of the 4-point MACE that estimate a lifelong effect; the protocol rule of thumb is a fixed rule. In all {EX['n_fraction_specs']} specifications with fraction values, both upper bounds were below the design fraction.",size=8)

d.add_heading("Table S9. Observed hazard ratios compared with the design assumption (HR 0.805)",level=3)
table(d,["Population / endpoint","Observed HR (95% CI)","Lower CI above 0.805","P vs 0.805"],[[r.population.replace(">=","≥"),f"{r.observed_HR:.2f} ({r.lo:.2f}–{r.hi:.2f})","Yes" if r.lower_CI_above_design else "No",p3(r.p_vs_design)] for _,r in DES.iterrows()],widths=[2.8,1.5,1.2,0.9],size=8)

d.add_heading("Table S10. Lp(a) ≥90 mg/dL subpopulation and ischemic stroke outcome",level=3)
rows=[
 ["≥90 mg/dL: estimated time-averaged Lp(a) difference",f"{S90['delta90']:.1f} nmol/L (baseline-ratio only {S90['delta90_baseline_only']:.1f})","—","—"],
 ["≥90 mg/dL: primary prediction (LDL-equivalence rule)",hrf(S90['primary']['pred_HR'],S90['primary']['lo'],S90['primary']['hi']),"1.00 (0.87–1.15)",p3(S90['primary']['p_vs_observed'])],
 ["≥90 mg/dL: primary prediction, baseline-ratio only",hrf(S90['primary_baseline_ratio_only']['pred_HR'],S90['primary_baseline_ratio_only']['lo'],S90['primary_baseline_ratio_only']['hi']),"1.00 (0.87–1.15)",p3(S90['primary_baseline_ratio_only']['p_vs_observed'])],
 ["≥90 mg/dL: lifelong prediction",hrf(S90['lifelong']['pred_HR'],S90['lifelong']['lo'],S90['lifelong']['hi']),"1.00 (0.87–1.15)",p3(S90['lifelong']['p_vs_observed'])],
 ["≥90 mg/dL: fraction at observed lower CI / estimated fraction (95% interval) / design fraction",f"{S90['fraction']['fraction_at_obs_lower_CI']:.2f} / {S90['fraction']['fraction_est']:.2f} ({S90['fraction']['fraction_est_lo']:.2f} to {S90['fraction']['fraction_est_hi']:.2f}) / {S90['fraction']['design_fraction']:.2f}","—","—"],
 [f"Ischemic stroke, GIGASTROKE ({GS['k']} variants): OR per 50 nmol/L",f"{GS['OR50']:.3f} ({GS['OR50_lo']:.3f}–{GS['OR50_hi']:.3f})","—","—"],
 [f"Ischemic stroke, MEGASTROKE ({MS['k']} variants): OR per 50 nmol/L",f"{MS['OR50']:.3f} ({MS['OR50_lo']:.3f}–{MS['OR50_hi']:.3f})","—","—"],
 ["MACE, stroke component from GIGASTROKE: primary prediction",hrf(NEW['ischemic_primary']['pred_HR'],NEW['ischemic_primary']['lo'],NEW['ischemic_primary']['hi']),"1.02 (0.90–1.15)",p3(NEW['ischemic_primary']['p_vs_observed'])],
 ["MACE, stroke component from GIGASTROKE: lifelong prediction",hrf(NEW['ischemic_lifelong']['pred_HR'],NEW['ischemic_lifelong']['lo'],NEW['ischemic_lifelong']['hi']),"1.02 (0.90–1.15)",p3(NEW['ischemic_lifelong']['p_vs_observed'])],
 ["MACE, stroke component from MEGASTROKE: primary prediction",hrf(NEW['megastroke_primary']['pred_HR'],NEW['megastroke_primary']['lo'],NEW['megastroke_primary']['hi']),"1.02 (0.90–1.15)",p3(NEW['megastroke_primary']['p_vs_observed'])],
 ["MACE, stroke component from MEGASTROKE: lifelong prediction",hrf(NEW['megastroke_lifelong']['pred_HR'],NEW['megastroke_lifelong']['lo'],NEW['megastroke_lifelong']['hi']),"1.02 (0.90–1.15)",p3(NEW['megastroke_lifelong']['p_vs_observed'])],
 ["Stroke component alone, GIGASTROKE: prediction for the trial",hrf(NEW['stroke_component_prediction_ischemic']['pred_HR'],NEW['stroke_component_prediction_ischemic']['lo'],NEW['stroke_component_prediction_ischemic']['hi']),"Stroke 1.06 (0.82–1.37)",p3(NEW['stroke_component_prediction_ischemic']['p_vs_observed'])]]
table(d,["Analysis","Estimate","Observed HR (95% CI)","P vs observed"],rows,widths=[3.4,2.0,1.1,0.7],size=7.5)

d.add_heading("Table S11. UK Biobank Lp(a) assay-range sensitivity analyses",level=3)
names={"irnt_exposure_rescaled_to_nmol":"Inverse-rank normalized Lp(a), rescaled to nmol/L","raw_variants_abs_bx_below_20":"Variants with |Lp(a) effect| <20 nmol/L","raw_variants_abs_bx_below_10":"Variants with |Lp(a) effect| <10 nmol/L","wald_rs10455872":"rs10455872 alone (Wald ratio)"}
rows=[["Primary exposure (raw Lp(a), 68 variants)",f"{CEIL['FinnGen_I9_CHD']['raw_all'][0]*50:.4f}",f"{P.pred_HR:.2f} ({P.lo:.2f}–{P.hi:.2f})",p3(P.p_consistency),f"{LIFE.pred_HR:.2f} ({LIFE.lo:.2f}–{LIFE.hi:.2f})",p3(LIFE.p_consistency)]]
for k,nm in names.items():
    m=MORE["ceiling_"+k]; rows.append([nm,f"{m['beta_CHD']*50:.4f}",hrf(m['primary']['pred_HR'],m['primary']['lo'],m['primary']['hi']),p3(m['primary']['p_vs_observed']),hrf(m['lifelong']['pred_HR'],m['lifelong']['lo'],m['lifelong']['hi']),p3(m['lifelong']['p_vs_observed'])])
for a in [0.9,0.8,0.7]:
    m=MORE[f"ceiling_atten_factor_{a}"]; rows.append([f"Per-nmol/L effect multiplied by {a} (exposure associations at {a} of their true size)",f"{CEIL['FinnGen_I9_CHD']['raw_all'][0]*50*a:.4f}",hrf(m['primary']['pred_HR'],m['primary']['lo'],m['primary']['hi']),p3(m['primary']['p_vs_observed']),hrf(m['lifelong']['pred_HR'],m['lifelong']['lo'],m['lifelong']['hi']),p3(m['lifelong']['p_vs_observed'])])
table(d,["Analysis","CHD log OR per 50 nmol/L","Primary prediction (95% interval)","P vs observed","Lifelong prediction (95% interval)","P vs observed"],rows,widths=[2.2,0.8,1.2,0.6,1.2,0.6],size=7.2)
para(d,f"If the UK Biobank exposure associations understate the true associations, the per-nmol/L effect is overstated by the same factor. The lifelong prediction would remain significantly different from the observed HR unless the measured exposure associations were {EX['attenuation_factor_lifelong_P05']:.2f} or less of their true size. Because this factor scales the lifelong log HR, the ratio of the fraction at the observed lower confidence limit to the design fraction, ln(0.90)/ln(0.805) = {np.log(0.90)/np.log(0.805):.2f}, does not change with attenuation. The inverse-rank normalized analysis uses the same measured values and is not a correction for values outside the assay range.",size=8)

d.add_heading("Table S12. Scaling fraction estimated from LDL cholesterol genetic effects on FinnGen coronary heart disease",level=3)
rows=[]
for _,r in LDL.iterrows():
    rows.append([r.instrument_set+(" (primary)" if r.primary else ""),int(r.k),f"{r.OR_per_mmol:.2f} ({r.OR_lo:.2f}–{r.OR_hi:.2f})",f"{r.egger_intercept:.4f} ({p3(r.egger_intercept_p)})",r.trial_anchor.replace("CTT 2010 ",""),f"{r.rho:.2f} ({r.rho_lo:.2f}–{r.rho_hi:.2f})"])
table(d,["Instrument set","k","LDL-C → CHD OR per mmol/L","Egger intercept (P)","Trial anchor","ρ (95% interval)"],rows,widths=[1.3,0.35,1.1,1.0,1.6,1.1],size=7.2)
rows=[[r.instrument_set,r.trial_anchor.replace("CTT 2010 ",""),f"{r.rho_median:.2f}",hrf(r.pred_HR,r.lo,r.hi),p3(r.p_vs_observed)] for _,r in LDLP.iterrows()]
para(d,"Predicted HORIZON MACE HR using each estimated ρ:",size=8.5)
table(d,["Instrument set","Trial anchor","ρ (median)","Predicted HR (95% interval)","P vs observed"],rows,widths=[1.6,2.2,0.7,1.3,0.7],size=7.2)
para(d,f"The MR-Egger intercept differed from zero in every instrument set (P≤{LDL.egger_intercept_p.max():.2g}), and MR-Egger gave larger LDL cholesterol effects than IVW (OR {LDL.egger_OR.min():.2f}–{LDL.egger_OR.max():.2f} per mmol/L), which would imply smaller shares. P values in the second table are unadjusted; this analysis was added after the primary specification was fixed. The comparison with the primary instrument set and the major vascular event anchor ({pp(OWNP.p_vs_observed)}) is one of {len(LDLP)} such comparisons (four instrument sets, two anchors; P from {LDLP.p_vs_observed.min():.3f} to {LDLP.p_vs_observed.max():.3f}), none adjusted for multiplicity, and is nominal and exploratory.",size=8)

d.add_heading("Table S13. Mapping of MACE components to genetic estimates",level=3)
table(d,["Component","Events (pelacarsen + placebo)","Weight","Genetic estimate used in primary analysis","Sensitivity analysis"],[
 ["Myocardial infarction","227 + 230 = 457",f"{W['MI']:.3f}","FinnGen coronary heart disease (I9_CHD)",f"FinnGen MI (I9_MI_STRICT): lifelong {MORE['E2_unscaled_MI_specific_on_MI']['pred_HR']:.2f} vs {MORE['E2_unscaled_primary_mapping_CHD_on_MI']['pred_HR']:.2f}"],
 ["Urgent coronary revascularization","108 + 104 = 212",f"{W['Urgent coronary revascularization']:.3f}","FinnGen coronary heart disease (I9_CHD)","—"],
 ["Stroke","119 + 113 = 232",f"{W['Stroke']:.3f}","FinnGen stroke excluding subarachnoid hemorrhage (I9_STR)","GIGASTROKE and MEGASTROKE ischemic stroke (Table S10)"],
 ["Cardiovascular death","124 + 134 = 258",f"{W['CV death']:.3f}","Half coronary heart disease estimate, half no effect","0% and 100% coronary share (Table S8)"]],widths=[1.3,1.1,0.6,1.9,1.9],size=7.5)

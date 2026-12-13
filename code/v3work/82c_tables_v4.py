# ---- tables S14-S16 (executed inside 82_supplement_v4.py) ----
d.add_heading("Table S14. MACE component weights: reported component counts (primary) and first-event bounds",level=3)
rows=[]
for _,r in EW4.iterrows():
    lab=r.scenario.replace("First-event bound: ","").replace("Reported component counts (primary)","Reported component counts (primary)")
    rows.append([lab,f"{int(r.n_MI)} / {int(r.n_revasc)} / {int(r.n_stroke)} / {int(r.n_cvdeath)} ({int(r.total):,})",f"{r.w_MI:.4f} / {r.w_revasc:.4f} / {r.w_stroke:.4f} / {r.w_cvdeath:.4f}",f"{r.pred_HR:.3f} ({r.lo:.3f}–{r.hi:.3f})",pfmt(r.p_vs_observed),f"{r.fraction_est_hi:.3f}",f"{r.design_fraction:.3f}"])
table(d,["Weighting","Events: MI / revasc / stroke / CV death (total)","Weights: MI / revasc / stroke / CV death","Predicted HR (95% interval)","P vs observed","Upper 95% limit of fraction","Design fraction"],rows,widths=[1.6,1.3,1.5,1.1,0.5,0.6,0.6],size=7.5)
para(d,"MI, myocardial infarction; revasc, urgent coronary revascularization; CV, cardiovascular. Bound rows remove the 145 events by which the component counts exceed the 1,014 first events from the named component. Myocardial infarction and revascularization use the coronary heart disease estimate, stroke the stroke estimate and cardiovascular death half the coronary estimate in every row.",size=8)
d.add_heading("Table S15. MR robustness: heterogeneity, pleiotropy, outliers, LD and leave-one-out (primary 68-variant set; OR per 50 nmol/L)",level=3)
OCS=["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]
def m_(o,meth): return mr(o,"cisLPA_r2<0.01",meth)
def orl(v): return f"{v[0]:.3f} ({v[1]:.3f}–{v[2]:.3f})"
def dg(o): return DG[DG.outcome==o].iloc[0]
R=[]
R.append(["IVW, multiplicative random effects"]+[orci(m_(o,"IVW (MRE)"),3)+f"; {pex(m_(o,'IVW (MRE)').p) if m_(o,'IVW (MRE)').p>0 else 'P<0.001'}" for o in OCS])
R.append(["Cochran's Q (67 df), P"]+[f"{dg(o).Q:.1f}, {pex(dg(o).Q_p)}" for o in OCS])
R.append(["I²"]+[f"{dg(o).I2*100:.1f}%" for o in OCS])
R.append(["MR-Egger slope"]+[orci(m_(o,"MR-Egger"),3) for o in OCS])
R.append(["MR-Egger intercept (P)"]+[f"{m_(o,'MR-Egger').intercept:.4f} ({pfmt(m_(o,'MR-Egger').int_p)})" for o in OCS])
R.append(["Weighted median"]+[orci(m_(o,"Weighted median"),3) for o in OCS])
P4=V4J["mr_presso"]
R.append(["MR-PRESSO global test P"]+[pex(P4[o]["global_p"]) for o in OCS])
R.append(["MR-PRESSO outliers"]+[(f"{P4[o]['n_outliers']}: "+", ".join(P4[o].get("outliers",[]))) if P4[o]["n_outliers"] else "0" for o in OCS])
R.append(["MR-PRESSO outlier-corrected IVW"]+[orl(P4[o]["OR50_corrected"]) if "OR50_corrected" in P4[o] else "Not applicable (no outliers)" for o in OCS])
R.append(["MR-PRESSO distortion test P"]+[f"{P4[o]['distortion_p']:.2f}" if "distortion_p" in P4[o] else "Not applicable" for o in OCS])
G4=V4J["ld_aware_ivw_68"]
R.append(["LD-aware IVW (68×68 LD matrix)"]+[orl(G4[o]["OR50"]) for o in OCS])
R.append(["Leave-one-out IVW range"]+[f"{dg(o).LOO_OR50_min:.3f}–{dg(o).LOO_OR50_max:.3f}" for o in OCS])
table(d,["Statistic","Coronary heart disease (I9_CHD)","Stroke (I9_STR)","Myocardial infarction (I9_MI_STRICT)"],R,widths=[1.9,1.6,1.6,1.6],size=7.5)
LO=V4J["loo"]; LP=V4J["ld_aware_prediction"]; PP=V4J["presso_prediction"]
para(d,f"Effect on the trial prediction. Leaving out one variant at a time, the point prediction of the 4-point MACE HR ranged from {LO['point_pred_range'][0]:.3f} to {LO['point_pred_range'][1]:.3f} (all variants: {LO['point_pred_full']:.3f}) and the fraction of the lifelong effect at the observed lower confidence limit from {LO['fraction_bound_range'][0]:.3f} to {LO['fraction_bound_range'][1]:.3f} (all variants: {LO['fraction_bound_full']:.3f}), below the design fraction in every case. With LD-aware estimates, the predicted HR was {LP['pred_HR']:.3f} ({LP['lo']:.3f}–{LP['hi']:.3f}; P={LP['p_vs_observed']:.3f} vs observed) and the upper 95% limit of the fraction {LP['fraction_est_hi']:.3f} (design fraction {LP['design_fraction']:.3f}). With MR-PRESSO outlier-corrected estimates, the predicted HR was {PP['pred_HR']:.3f} ({PP['lo']:.3f}–{PP['hi']:.3f}; P={PP['p_vs_observed']:.3f}) and the upper limit {PP['fraction_est_hi']:.3f} (design fraction {PP['design_fraction']:.3f}).",size=8)
d.add_heading("Table S16. Instrument selection and harmonization (Lp(a) exposure, FinnGen R12 outcomes)",level=3)
F0=FLOW["FinnGen_I9_CHD"]
same=all(FLOW[o]==F0 for o in FLOW)
steps=[("UK Biobank Lp(a) variants extracted from the LPA, APOE and chromosome 1 candidate regions (n=273,896)","exposure_rows_extracted"),("P<5×10⁻⁸","P<5e-8"),("Minor allele frequency ≥1%","MAF>=0.01"),("Imputation INFO ≥0.8","INFO>=0.8"),("Within chr6:157.5–164.0 Mb (GRCh37; LPA region)","LPA_region"),("Matched to FinnGen R12 by rsID","matched_by_rsID"),("Palindromic A/T or C/G variants removed","palindromic_removed"),("Alleles not matching after strand check removed","allele_mismatch_removed"),("Remaining after allele alignment","after_allele_alignment"),("Present in the 1000 Genomes European LD reference","in_LD_reference"),("Clumped at r²<0.01 within 2 Mb (ranked by |z|)","clumped_r2<0.01_2Mb")]
table(d,["Step","Variants"],[[a,f"{F0[k]:,}"] for a,k in steps],widths=[5.0,1.2],size=8)
para(d,"The counts are identical for I9_CHD, I9_STR and I9_MI_STRICT"+(" (the three FinnGen files contain the same variants)." if same else ".")+" Removed counts are shown for the two exclusion steps; other rows give the variants remaining. FinnGen R12 endpoints: I9_CHD, major coronary heart disease event (56,650 cases, 443,698 controls); I9_STR, stroke excluding subarachnoid hemorrhage (34,110 cases, 450,023 controls); I9_MI_STRICT, myocardial infarction, strict (31,666 cases, 416,171 controls).",size=8)

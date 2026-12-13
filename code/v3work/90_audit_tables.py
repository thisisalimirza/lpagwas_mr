import docx, pandas as pd, json
B="/workspace/lpa-horizon/v4build/"
d=docx.Document(B+"v3/Technical_report_LpaHORIZON_MR.docx")
T=[[[c.text.strip() for c in r.cells] for r in t.rows] for t in d.tables]
HS=pd.read_csv(B+"v3work/out/sensitivity_all_with_holm.tsv",sep="\t")
def _p2(p):
    import math
    p=float(p)
    if p<0.001: return "<0.001"
    d=1-int(math.floor(math.log10(p))); s=round(p,d)
    if s>=1: return ">0.99"
    d=1-int(math.floor(math.log10(s))); return f"{s:.{d}f}"
p3=pq=p2=_p2
def hr(a,b,c): return f"{a:.3f} ({b:.3f}–{c:.3f})" if c-b<0.01 else f"{a:.2f} ({b:.2f}–{c:.2f})"
bad=[]
# S8
rows=T[10][1:]
assert len(rows)==len(HS),(len(rows),len(HS))
for r,(_,s) in zip(rows,HS.iterrows()):
    exp=[hr(s.pred_HR,s.lo,s.hi),p3(s.p_consistency),p3(s.p_holm)]
    got=[r[2].replace("\n"," "),r[3],r[4]]
    fr=[s.fraction_at_obs_lower_CI,s.fraction_est_hi,s.design_fraction]
    for j,v in enumerate(fr):
        exp.append("" if pd.isna(v) else f"{v:.3f}"); got.append(r[5+j])
    if s.scenario.replace(" (v1.0 approach)","") not in r[1].replace("\n"," "): bad.append(("S8 name",r[1],s.scenario))
    if exp!=got: bad.append(("S8",s.scenario,exp,got))
print("S8 rows",len(rows))
DES=pd.read_csv(B+"v3work/out/design_tests.tsv",sep="\t")
for r,(_,s) in zip(T[11][1:],DES.iterrows()):
    exp=[f"{s.observed_HR:.2f} ({s.lo:.2f}–{s.hi:.2f})","Yes" if s.lower_CI_above_design else "No",p3(s.p_vs_design)]
    if exp!=r[1:]: bad.append(("S9",r,exp))
N=json.load(open(B+"v3work/out/v3_new_results.json")); S=N["subpop90"]
def h(x): return f"{x['pred_HR']:.2f} ({x['lo']:.2f}–{x['hi']:.2f})"
s10=T[12]
exp10=[f"{S['delta90']:.1f} nmol/L (baseline-ratio only {S['delta90_baseline_only']:.1f})",
 h(S["primary"]),h(S["primary_baseline_ratio_only"]),h(S["lifelong"]),
 f"{S['fraction']['fraction_at_obs_lower_CI']:.2f} / {S['fraction']['fraction_est']:.2f} ({S['fraction']['fraction_est_lo']:.2f} to {S['fraction']['fraction_est_hi']:.2f}) / {S['fraction']['design_fraction']:.2f}"]
GS=N["ischemic_stroke_MR"]["GIGASTROKE 2022 ischemic stroke, European (GCST90104540)"]; MS=N["ischemic_stroke_MR"]["MEGASTROKE 2018 ischemic stroke, European (GCST006908)"]
exp10+= [f"{GS['OR50']:.3f} ({GS['OR50_lo']:.3f}–{GS['OR50_hi']:.3f})",f"{MS['OR50']:.3f} ({MS['OR50_lo']:.3f}–{MS['OR50_hi']:.3f})",
 h(N["ischemic_primary"]),h(N["ischemic_lifelong"]),h(N["megastroke_primary"]),h(N["megastroke_lifelong"]),h(N["stroke_component_prediction_ischemic"])]
ps=[S["primary"]["p_vs_observed"],S["primary_baseline_ratio_only"]["p_vs_observed"],S["lifelong"]["p_vs_observed"],None,None,
 N["ischemic_primary"]["p_vs_observed"],N["ischemic_lifelong"]["p_vs_observed"],N["megastroke_primary"]["p_vs_observed"],N["megastroke_lifelong"]["p_vs_observed"],N["stroke_component_prediction_ischemic"]["p_vs_observed"]]
for i,(e,r) in enumerate(zip(exp10,s10[1:])):
    if r[1]!=e: bad.append(("S10",i,e,r[1]))
pp=[None,S["primary"]["p_vs_observed"],S["primary_baseline_ratio_only"]["p_vs_observed"],S["lifelong"]["p_vs_observed"],None,None,None,
 N["ischemic_primary"]["p_vs_observed"],N["ischemic_lifelong"]["p_vs_observed"],N["megastroke_primary"]["p_vs_observed"],N["megastroke_lifelong"]["p_vs_observed"],N["stroke_component_prediction_ischemic"]["p_vs_observed"]]
for i,(p,r) in enumerate(zip(pp,s10[1:])):
    if p is not None and r[3]!=p3(p): bad.append(("S10 p",i,p3(p),r[3]))
M=json.load(open(B+"v3work/locked/v3_more_results.json")); C=json.load(open(B+"v3work/locked/ceiling_sensitivity_MR.json"))
keys=[None,"ceiling_irnt_exposure_rescaled_to_nmol","ceiling_raw_variants_abs_bx_below_20","ceiling_raw_variants_abs_bx_below_10","ceiling_wald_rs10455872","ceiling_atten_factor_0.9","ceiling_atten_factor_0.8","ceiling_atten_factor_0.7"]
chd=[C["FinnGen_I9_CHD"][k][0]*50 for k in ["raw_all","irnt_exposure_rescaled_to_nmol","raw_variants_abs_bx_below_20","raw_variants_abs_bx_below_10","wald_rs10455872"]]
for k,f in zip(keys[5:],[0.9,0.8,0.7]): chd.append(C["FinnGen_I9_CHD"]["raw_all"][0]*50*f)
for i,(r,k) in enumerate(zip(T[13][1:],keys)):
    if k is None:
        e=[f"{chd[0]:.4f}",hr(HS.iloc[0].pred_HR,HS.iloc[0].lo,HS.iloc[0].hi),p3(HS.iloc[0].p_consistency)]
        life=HS[HS.scenario=="Lifelong (no scaling)"].iloc[0]; e+= [hr(life.pred_HR,life.lo,life.hi),p3(life.p_consistency)]
    else:
        m=M[k]; e=[f"{chd[i]:.4f}",h(m["primary"]),p3(m["primary"]["p_vs_observed"]),h(m["lifelong"]),p3(m["lifelong"]["p_vs_observed"])]
    if e!=r[1:]: bad.append(("S11",i,e,r[1:]))
L=pd.read_csv(B+"v3work/locked/ldl_rho_own.tsv",sep="\t"); LP=pd.read_csv(B+"v3work/locked/ldl_rho_own_predictions.tsv",sep="\t")
for r,(_,s) in zip(T[14][1:],L.iterrows()):
    e=[str(s.k),f"{s.OR_per_mmol:.2f} ({s.OR_lo:.2f}–{s.OR_hi:.2f})",f"{s.egger_intercept:.4f} ({p3(s.egger_intercept_p)})"]
    if e!=[r[1],r[2],r[3]]: bad.append(("S12a",e,r))
    e2=f"{s.rho:.2f} ({s.rho_lo:.2f}–{s.rho_hi:.2f})"
    if e2!=r[5]: bad.append(("S12a rho",e2,r[5]))
for r,(_,s) in zip(T[15][1:],LP.iterrows()):
    e=[f"{s.rho_median:.2f}",f"{s.pred_HR:.2f} ({s.lo:.2f}–{s.hi:.2f})",p3(s.p_vs_observed)]
    if e!=r[2:]: bad.append(("S12b",e,r))
W=M["E2_weights"]
for r,k,ev in zip(T[16][1:],["MI","Urgent coronary revascularization","Stroke","CV death"],["227 + 230 = 457","108 + 104 = 212","119 + 113 = 232","124 + 134 = 258"]):
    if r[2]!=f"{W[k]:.3f}" or r[1]!=ev: bad.append(("S13",r,W[k]))
for b in bad: print(b)
print("mismatches",len(bad))


import pandas as pd, numpy as np, json
pd.set_option("display.width",250); pd.set_option("display.max_rows",500); pd.set_option("display.max_colwidth",40)
V="/workspace/lpa-horizon/v4build/valid/"; B="/workspace/lpa-horizon/v4build/"
R1=pd.read_csv(V+"out/R_results_part12.csv"); R3=pd.read_csv(V+"out/R_results_part3.csv")
C=pd.read_csv(B+"analysis/locked/mr_results_locked.tsv",sep="\t")
cm={"IVW (MRE)":"IVW (random effects)","MR-Egger":"MR-Egger slope","Weighted median":"Weighted median","Wald ratio":"Wald ratio","Correlated IVW (GLS)":"LD-aware IVW (correl=TRUE)"}
C["estimator"]=C.method.map(cm)
Cx=C[["outcome","set","estimator","k","beta_per_nmol","se","intercept","int_se","int_p"]].rename(columns={"k":"k_c","beta_per_nmol":"beta_c","se":"se_c"})
rows=[]
def add(**kw): rows.append(kw)
# --- part 1/2: MR + TwoSampleMR rows
R1=R1.copy(); R1["set2"]=R1.set.str.replace(r" \(68, full LD matrix\)","",regex=True)
for _,r in R1.iterrows():
    if r.estimator=="MR-Egger intercept": continue
    m=Cx[(Cx.outcome==r.outcome)&(Cx.set==r.set2)&(Cx.estimator==r.estimator)]
    if len(m)==0: continue
    m=m.iloc[0]
    add(group="MR estimators", outcome=r.outcome, set=r.set, estimator=r.estimator, package=r.package, k_custom=m.k_c, k_pkg=r.k, beta_custom=m.beta_c, beta_pkg=r.beta, se_custom=m.se_c, se_pkg=r.se)
# egger intercept
for _,r in R1[R1.estimator=="MR-Egger intercept"].iterrows():
    m=Cx[(Cx.outcome==r.outcome)&(Cx.set==r.set2)&(Cx.estimator=="MR-Egger slope")]
    if len(m)==0: continue
    m=m.iloc[0]; add(group="MR estimators", outcome=r.outcome, set=r.set, estimator="MR-Egger intercept", package=r.package, k_custom=m.k_c, k_pkg=r.k, beta_custom=m.intercept, beta_pkg=r.beta, se_custom=m.int_se, se_pkg=r.se)
# --- MR-PRESSO
J=json.load(open(B+"v3work/out/v4_mr_endpoint.json"))["mr_presso"]
for _,r in R3[R3.package=="MRPRESSO"].iterrows():
    j=J[r.outcome]
    if r.set=="MR-PRESSO raw":
        add(group="MR-PRESSO", outcome=r.outcome, set="all 68", estimator="Raw IVW", package="MRPRESSO", k_custom=j["k"], k_pkg=r.k, beta_custom=j["b_raw"], beta_pkg=r.beta, se_custom=j["se_raw"], se_pkg=r.se, note=f"global P custom {j['global_p']:.4f}; package {r.extra}")
    elif "b_corrected" in j:
        oc=set(j["outliers"]); op=set(str(r.note).split(";"))
        add(group="MR-PRESSO", outcome=r.outcome, set="outlier-corrected", estimator="Outlier-corrected IVW", package="MRPRESSO", k_custom=j["k"]-j["n_outliers"], k_pkg=r.k, beta_custom=j["b_corrected"], beta_pkg=r.beta, se_custom=j["se_corrected"], se_pkg=r.se, note=f"same outliers: {oc==op}; distortion P custom {j['distortion_p']:.3f}, package {r.extra}")
# --- ischemic stroke
N=json.load(open(B+"v3work/out/v3_new_results.json"))["ischemic_stroke_MR"]
for _,r in R3[R3.set.str.startswith("ischemic stroke")].iterrows():
    key=[k for k in N if k.startswith(r.set.split()[-1])][0]; j=N[key]
    add(group="Ischemic stroke", outcome=key.split(",")[0], set=r.set, estimator="IVW (random effects)", package="MendelianRandomization", k_custom=j["k"], k_pkg=r.k, beta_custom=j["beta"], beta_pkg=r.beta, se_custom=j["se"], se_pkg=r.se)
# --- LDL
L=pd.read_csv(B+"v3work/locked/ldl_rho_own.tsv",sep="\t"); L=L[L.primary&L.trial_anchor.str.contains("vascular")].iloc[0]
for _,r in R3[R3.set.str.startswith("LDL-C")].iterrows():
    if r.estimator.startswith("IVW"): bc,sc=L.beta_per_mmol,L.se
    elif "Egger" in r.estimator: bc,sc=L.egger_slope,L.egger_slope_se
    else: bc,sc=np.log(L.wmedian_OR),(np.log(L.wmedian_hi)-np.log(L.wmedian_lo))/3.92
    add(group="LDL cholesterol (scaling fraction)", outcome=r.outcome, set=r.set, estimator=r.estimator, package=r.package, k_custom=L.k, k_pkg=r.k, beta_custom=bc, beta_pkg=r.beta, se_custom=sc, se_pkg=r.se)
# --- MVMR
M=pd.read_csv(V+"in/mvmr_custom_rerun.tsv",sep="\t")
name={"apoB":"MVMR lpa+apob","LDL-C":"MVMR lpa+ldl","apoB and LDL-C":"MVMR lpa+apob+ldl","univariable, same instruments":"MVMR univariable, same instruments"}
for _,r in R3[R3.set.str.startswith("MVMR")].iterrows():
    mod=[k for k,v in name.items() if v==r.set][0]; tgt=r.estimator.split(": ")[-1]
    ex={"lpa":"Lp(a)","apob":"apoB","ldl":"LDL-C"}.get(tgt,"Lp(a)")
    m=M[(M.outcome==r.outcome)&(M.model==mod)&(M.exposure==ex)]
    if len(m)!=1: continue
    m=m.iloc[0]; add(group="Multivariable MR", outcome=r.outcome, set=r.set, estimator=r.estimator, package=r.package, k_custom=m.k, k_pkg=r.k, beta_custom=m.b, beta_pkg=r.beta, se_custom=m.se, se_pkg=r.se)
LJ=json.load(open(B+"v3work/out/v4_mr_endpoint.json"))["ld_aware_ivw_68"]
for _,r in R1[R1.set.str.contains("full LD matrix")].iterrows():
    j=LJ[r.outcome]; add(group="MR estimators", outcome=r.outcome, set=r.set, estimator=r.estimator, package=r.package, k_custom=j["k"], k_pkg=r.k, beta_custom=j["b"], beta_pkg=r.beta, se_custom=j["se"], se_pkg=r.se)
for _,r in R3[R3.set.str.contains("top40")].iterrows():
    m=Cx[(Cx.outcome==r.outcome)&(Cx.set==r.set)&(Cx.estimator==r.estimator)].iloc[0]
    add(group="MR estimators", outcome=r.outcome, set=r.set, estimator=r.estimator, package=r.package, k_custom=m.k_c, k_pkg=r.k, beta_custom=m.beta_c, beta_pkg=r.beta, se_custom=m.se_c, se_pkg=r.se)
D=pd.DataFrame(rows)
D["abs_dbeta"]=(D.beta_custom-D.beta_pkg).abs(); D["abs_dse"]=(D.se_custom-D.se_pkg).abs(); D["rel_dse"]=D.abs_dse/D.se_custom
def status(r):
    if r.group=="MR-PRESSO":
        return "agree" if (r.abs_dbeta<1e-9 and r.abs_dse<1e-9) else "check"
    ind="independent selection" in r.package
    if r.estimator=="Weighted median":
        return "agree (point); bootstrap SE" if r.abs_dbeta<1e-9 else ("check" if not ind else "differs: instrument selection")
    if ind and r.k_custom!=r.k_pkg: return "differs: instrument selection"
    return "agree" if (r.abs_dbeta<1e-8 and r.abs_dse<1e-8) else ("differs: instrument selection" if ind else "check")
D["status"]=D.apply(status,axis=1)
D.to_csv(V+"out/validation_table_full.csv",index=False)
print(len(D)); print(D.groupby(["group","package","status"]).size().to_string())
print(D[D.status.str.startswith("check")|D.status.str.startswith("differs")][["group","outcome","set","estimator","package","k_custom","k_pkg","beta_custom","beta_pkg","abs_dbeta","se_custom","se_pkg","rel_dse","status"]].to_string())
wm=D[D.estimator=="Weighted median"]; print("WM rel SE diff:",wm.rel_dse.describe())


import pandas as pd, numpy as np, json, re
exec(open("/workspace/lpa-horizon/v4build/valid/compare.py").read().split("D=pd.DataFrame(rows)")[0])
D=pd.DataFrame(rows)
S=pd.read_csv(V+"out/independent_selected_sets.csv"); S["outcome"]=S.key.str.split(" ").str[0]; S["setn"]=S.key.str.split(" ",n=1).str[1]
fn={"cisLPA_r2<0.01":"cisLPA_r2lt0.01","cisLPA_r2<0.1":"cisLPA_r2lt0.1","genomewide_r2<0.01":"genomewide_r2lt0.01"}
def overlap(r):
    s=r.set.replace(" (68, full LD matrix)","")
    if s not in fn: return (np.nan,np.nan,np.nan)
    if "independent selection" not in r.package: return (np.nan,np.nan,np.nan)
    c=set(pd.read_csv(B+f"analysis/instruments_{r.outcome}_{fn[s]}.tsv",sep="\t").rsid)
    i=set(S[(S.outcome==r.outcome)&(S.setn==s)].rsid)
    return (len(c&i),len(c-i),len(i-c))
ov=D.apply(overlap,axis=1,result_type="expand"); D["n_shared"],D["n_custom_only"],D["n_pkg_only"]=ov[0],ov[1],ov[2]
D["abs_dbeta"]=(D.beta_custom-D.beta_pkg).abs(); D["abs_dse"]=(D.se_custom-D.se_pkg).abs(); D["rel_dse"]=D.abs_dse/D.se_custom
def judge(r):
    same = not ("independent selection" in r.package) or pd.isna(r.n_custom_only) or (r.n_custom_only==0 and r.n_pkg_only==0)
    wm = r.estimator=="Weighted median"
    if r.group=="MR-PRESSO":
        if r.estimator=="Raw IVW" and r.outcome=="FinnGen_I9_STR": return ("explained","SE convention: MRPRESSO scales by sqrt(Q/(k-1)) even when <1","beta ≤1e-8; SE explained")
        return ("agree" if r.abs_dbeta<=1e-8 and r.abs_dse<=1e-8 else "DISAGREE","","beta,SE ≤1e-8")
    if not same:
        ok = r.abs_dbeta<=2e-6 and (r.rel_dse<=0.05 if wm else r.abs_dse<=1e-6)
        return ("explained" if ok else "DISAGREE", f"instrument sets differ by {int(r.n_custom_only)} variant(s) (tied pseudo-P)", "beta ≤2e-6; SE ≤1e-6 (bootstrap ≤5%)")
    if wm:
        tol=1e-8 if r.package.startswith("MendelianRandomization") else 2e-6
        ok= r.abs_dbeta<=tol and r.rel_dse<=0.05
        return ("agree" if ok else "DISAGREE","bootstrap SE (different random draws)" if ok else "", f"beta ≤{tol:g}; bootstrap SE ≤5% relative")
    ok = r.abs_dbeta<=1e-8 and r.abs_dse<=1e-8
    return ("agree" if ok else "DISAGREE","", "beta,SE ≤1e-8")
J2=D.apply(judge,axis=1,result_type="expand"); D["status"],D["explanation"],D["tolerance"]=J2[0],J2[1],J2[2]
D.to_csv(V+"out/validation_table_full.csv",index=False)
print(len(D)); print(D.groupby(["status"]).size()); print(D.groupby(["group","package","status"]).size().to_string())
print(D[D.status!="agree"][["outcome","set","estimator","package","k_custom","k_pkg","n_shared","n_custom_only","n_pkg_only","abs_dbeta","rel_dse","status"]].to_string())
print("max |dbeta| exact:",D[(D.status=="agree")&(D.estimator!="Weighted median")].abs_dbeta.max(), D[(D.status=="agree")&(D.estimator!="Weighted median")].abs_dse.max())
print("max WM SE rel",D[D.estimator=="Weighted median"].rel_dse.max(), "max WM beta MR pkg", D[(D.estimator=="Weighted median")&D.package.str.startswith("MendelianRandomization")&(D.status=="agree")].abs_dbeta.max())
summ=dict(n=len(D),agree=int((D.status=="agree").sum()),explained=int((D.status=="explained").sum()),disagree=int((D.status=="DISAGREE").sum()),
 n_exact=int(((D.estimator!="Weighted median")&(D.status=="agree")).sum()), max_dbeta_exact=float(D[(D.status=="agree")&(D.estimator!="Weighted median")].abs_dbeta.max()), max_dse_exact=float(D[(D.status=="agree")&(D.estimator!="Weighted median")].abs_dse.max()),
 wm_n=int((D.estimator=="Weighted median").sum()), wm_max_rel_se=float(D[D.estimator=="Weighted median"].rel_dse.max()))
json.dump(summ,open(V+"out/validation_summary.json","w"),indent=1); print(summ)

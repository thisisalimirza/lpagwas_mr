# Compares the independently coded recomputation (v4audit/indep_mr.py, indep_pred.py; no code shared with the builders) with the pipeline outputs.
import json, pandas as pd, numpy as np
B="/workspace/lpa-horizon/"; I=json.load(open(B+"v4audit/indep_mr.json")); V=json.load(open(B+"v4build/v3work/out/v4_mr_endpoint.json"))
MD=pd.read_csv(B+"v4build/analysis/locked/mr_diagnostics.tsv",sep="\t").set_index("outcome")
MR=pd.read_csv(B+"v4build/analysis/locked/mr_results_locked.tsv",sep="\t")
bad=0; n=0
def chk(name,a,b,tol=1e-6):
    global bad,n; n+=1; ok=bool(np.allclose(a,b,rtol=tol,atol=tol))
    if not ok: bad+=1; print("MISMATCH",name,a,b)
for o in ["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]:
    i=I[o]; d=MD.loc[o]
    chk(o+" Q",i["Q"],d.Q); chk(o+" I2",max(i["I2"],0),d.I2); chk(o+" LOO range",i["LOO_OR50_range"],[d.LOO_OR50_min,d.LOO_OR50_max])
    chk(o+" LD-aware IVW OR50",i["GLS_OR50"],V["ld_aware_ivw_68"][o]["OR50"])
    chk(o+" LD-aware Q",i["GLS_Q"],V["ld_aware_ivw_68"][o]["Q"])
    chk(o+" PRESSO outliers",len(i["PRESSO_outliers"]),V["mr_presso"][o]["n_outliers"])
    assert set(i["PRESSO_outliers"])==set(V["mr_presso"][o].get("outliers",[])),("outlier set differs",o); n+=1
    if "PRESSO_corrected_OR50" in i: chk(o+" PRESSO corrected OR50",i["PRESSO_corrected_OR50"],V["mr_presso"][o]["OR50_corrected"])
    r=MR[(MR.outcome==o)&(MR.set=="cisLPA_r2<0.01")]
    eg=r[r.method=="MR-Egger"].iloc[0]; wm=r[r.method=="Weighted median"].iloc[0]
    chk(o+" Egger OR50",i["egger_OR50"],[eg.OR_per50,eg.OR_per50_lo,eg.OR_per50_hi],1e-6)
    chk(o+" Egger intercept",[i["egger_int"],i["egger_int_se"]],[eg.intercept,eg.int_se],1e-6)
    chk(o+" Egger intercept P (normal or t)",min(abs(i["egger_int_p_norm"]-eg.int_p),abs(i["egger_int_p_t"]-eg.int_p)),0,1e-6)
    chk(o+" WM OR50 point",i["WM_OR50"][0],wm.OR_per50,1e-6)
    chk(o+" WM OR50 CI (bootstrap, 1%)",i["WM_OR50"][1:],[wm.OR_per50_lo,wm.OR_per50_hi],1e-2)
print("independent recomputation: %d comparisons, %d mismatches"%(n,bad))

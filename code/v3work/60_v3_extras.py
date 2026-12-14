# v3 extras: design-assumption tests, Holm adjustment, fraction bounds for new specifications,
# attenuation thresholds, MEGASTROKE MACE prediction. Reads locked outputs and v3 partial outputs.
import numpy as np, pandas as pd, json
from scipy import stats
A="/workspace/lpa-horizon/v4build/analysis/"; L=A+"locked/"; O="/workspace/lpa-horizon/v4build/v3work/locked/"; X="/workspace/lpa-horizon/v4build/v3work/out/"
src=open(A+"22_translate_locked.py").read()
for fn in ["translation_locked.tsv","reversibility_curve.tsv","forecasts.tsv","forecast_sensitivity.tsv"]:
    src=src.replace('L+"'+fn+'"','"'+O+'chk_'+fn+'"')
src=src.replace('L+"reversibility.json"','"'+O+'chk_reversibility.json"')
g={}; exec(src,g)
N=g["N"]; rng=np.random.default_rng(20261217)
dC=g["dC"]; dS=g["dS"]; DTAd=g["DTAd"]; R0=g["R0"]; mace_ln=g["mace_ln"]; ci_se=g["ci_se"]; draws=g["draws"]
TR=pd.read_csv(L+"translation_locked.tsv",sep="	"); REV=json.load(open(L+"reversibility.json"))
NEW=json.load(open(O+"v3_new_results_partial.json")); MORE=json.load(open(O+"v3_more_results.json"))
out={}
def holm(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); adj=np.empty(n); run=0.0
    for i,idx in enumerate(o):
        run=max(run,(n-i)*p[idx]); adj[idx]=min(1.0,run)
    return adj
def summ(ln,obs):
    so=ci_se(obs[1],obs[2]); m=float(np.median(ln)); z=(np.log(obs[0])-m)/np.sqrt(so**2+np.var(ln))
    return dict(pred_HR=float(np.exp(m)),lo=float(np.exp(np.percentile(ln,2.5))),hi=float(np.exp(np.percentile(ln,97.5))),p_vs_observed=float(2*stats.norm.sf(abs(z))),power=float(stats.norm.cdf(abs(m)/so-1.96)+stats.norm.cdf(-abs(m)/so-1.96)))
def frac(lnlife,obs):
    Lm=float(np.median(lnlife)); lo=rng.normal(np.log(obs[0]),ci_se(obs[1],obs[2]),N)/lnlife
    return dict(lifelong_HR=float(np.exp(Lm)),fraction_at_obs_lower_CI=float(np.log(obs[1])/Lm),fraction_est=float(np.median(lo)),fraction_est_lo=float(np.percentile(lo,2.5)),fraction_est_hi=float(np.percentile(lo,97.5)),design_fraction=float(np.log(0.805)/Lm))
# ---- design assumption ----
DES=[]
for lab,obs in [("Full population, 4-point MACE",g["OBS"]["MACE"]),("Lp(a) >=90 mg/dL subpopulation, 4-point MACE",(1.00,0.87,1.15)),
                ("Coronary composite",(0.97,0.85,1.12)),("On-treatment MACE",g["OBS"].get("On-treatment MACE",(0.98,0.85,1.12)))]:
    se=ci_se(obs[1],obs[2]); z=(np.log(obs[0])-np.log(0.805))/se
    DES.append(dict(population=lab,observed_HR=obs[0],lo=obs[1],hi=obs[2],design_HR=0.805,p_vs_design=float(2*stats.norm.sf(abs(z))),lower_CI_above_design=bool(obs[1]>0.805)))
pd.DataFrame(DES).to_csv(X+"design_tests.tsv",sep="	",index=False)
life_med=float(np.median(mace_ln(dC,dS,DTAd,np.ones(N))))
out["design_fraction_primary"]=float(np.log(0.805)/life_med)
out["design_tests"]=DES
# ---- simulation-based check of the primary comparison (no normal approximation for the prediction) ----
_lnP=g["lnP"]; _so=ci_se(*g["OBS"]["MACE"][1:]); _dd=np.random.default_rng(20261219).normal(np.log(g["OBS"]["MACE"][0]),_so,N)-_lnP
out["p_primary_simulation"]=float(min(1.0,2*min((_dd<=0).mean(),(_dd>=0).mean())))
_dl=np.random.default_rng(20261219).normal(np.log(g["OBS"]["MACE"][0]),_so,N)-mace_ln(dC,dS,DTAd,np.ones(N))
out["p_lifelong_simulation"]=float(min(1.0,2*min((_dl<=0).mean(),(_dl>=0).mean())))
# ---- Holm ----
H=TR.copy()
sec=H.group=="Secondary endpoint"; sen=H.group.str.startswith("Sensitivity")
H["family"]=np.where(H.group=="Primary","Primary (single test)",np.where(sec,"Secondary endpoints",np.where(sen,"Sensitivity analyses of 4-point MACE","other")))
H["p_holm"]=np.nan
H.loc[sec,"p_holm"]=holm(H.loc[sec,"p_consistency"]); H.loc[sen,"p_holm"]=holm(H.loc[sen,"p_consistency"])
H.loc[H.group=="Primary","p_holm"]=H.loc[H.group=="Primary","p_consistency"]
FB=pd.read_csv(O+"fraction_bounds_all_specs.tsv",sep="	")
H=H.merge(FB[["scenario","compare_to","fraction_at_obs_lower_CI","fraction_est_hi","design_fraction"]],on=["scenario","compare_to"],how="left")
H.to_csv(X+"sensitivity_all_with_holm.tsv",sep="	",index=False)
S=H[sen]
out["n_sensitivity"]=int(sen.sum()); out["n_sens_unadj_lt05"]=int((S.p_consistency<0.05).sum()); out["n_sens_holm_lt05"]=int((S.p_holm<0.05).sum())
out["sens_holm_lt05"]=S[S.p_holm<0.05].scenario.tolist()
out["sens_pred_range"]=[float(S.pred_HR.min()),float(S.pred_HR.max())]
Sc=S[~S.scenario.str.startswith(("Lifelong","Cumulative"))]
out["scaled_sens_pred_range"]=[float(Sc.pred_HR.min()),float(Sc.pred_HR.max())]
f=H.dropna(subset=["fraction_at_obs_lower_CI"])
out["n_fraction_specs"]=len(f)
out["fraction_bound_range"]=[float(f.fraction_at_obs_lower_CI.min()),float(f.fraction_at_obs_lower_CI.max())]
out["fraction_est_hi_range"]=[float(f.fraction_est_hi.min()),float(f.fraction_est_hi.max())]
out["design_fraction_range"]=[float(f.design_fraction.min()),float(f.design_fraction.max())]
out["all_bound_below_design_fraction"]=bool((f.fraction_at_obs_lower_CI<f.design_fraction).all() and (f.fraction_est_hi<f.design_fraction).all())
# ---- new specifications: fraction bounds ----
NF=[]
def addf(name,d,obs=g["OBS"]["MACE"]):
    r=dict(specification=name); r.update(d); NF.append(r)
IS=NEW["ischemic_stroke_MR"]
addf("Stroke component from GIGASTROKE ischemic stroke",NEW["ischemic_fraction"])
# MEGASTROKE
mg=IS["MEGASTROKE 2018 ischemic stroke, European (GCST006908)"]
dM=draws(mg["beta"],mg["se"])
NEW["megastroke_primary"]=summ(mace_ln(dC,dM,DTAd,R0),g["OBS"]["MACE"])
NEW["megastroke_lifelong"]=summ(mace_ln(dC,dM,DTAd,np.ones(N)),g["OBS"]["MACE"])
addf("Stroke component from MEGASTROKE ischemic stroke",frac(mace_ln(dC,dM,DTAd,np.ones(N)),g["OBS"]["MACE"]))
C=json.load(open(O+"ceiling_sensitivity_MR.json"))
for key in ["irnt_exposure_rescaled_to_nmol","raw_variants_abs_bx_below_20","raw_variants_abs_bx_below_10","wald_rs10455872"]:
    bc,sc,_=C["FinnGen_I9_CHD"][key]; bs,ss,_=C["FinnGen_I9_STR"][key]
    addf("UKB assay-range sensitivity: "+key,frac(mace_ln(draws(bc,sc),draws(bs,ss),DTAd,np.ones(N)),g["OBS"]["MACE"]))
bc0=C["FinnGen_I9_CHD"]["raw_all"][0]; sc0=C["FinnGen_I9_CHD"]["raw_all"][1]; bs0=C["FinnGen_I9_STR"]["raw_all"][0]; ss0=C["FinnGen_I9_STR"]["raw_all"][1]
for a in [0.9,0.8,0.7]:
    addf(f"Per-nmol/L genetic effect multiplied by {a} (UK Biobank exposure associations at {a} of their true size)",frac(mace_ln(draws(bc0*a,sc0*a),draws(bs0*a,ss0*a),DTAd,np.ones(N)),g["OBS"]["MACE"]))
# threshold attenuation at which lifelong prediction is no longer significantly different from observed (P=0.05)
def p_life(a):
    return summ(mace_ln(draws(bc0*a,sc0*a),draws(bs0*a,ss0*a),DTAd,np.ones(N)),g["OBS"]["MACE"])["p_vs_observed"]
lo_,hi_=0.05,1.0
for _ in range(40):
    mid=(lo_+hi_)/2
    if p_life(mid)<0.05: hi_=mid
    else: lo_=mid
out["attenuation_factor_lifelong_P05"]=hi_; out["p_life_at_threshold"]=[p_life(hi_*0.999),p_life(hi_*1.001)]
# attenuation at which fraction bound reaches design fraction
def gap(a):
    fr=frac(mace_ln(draws(bc0*a,sc0*a),draws(bs0*a,ss0*a),DTAd,np.ones(N)),g["OBS"]["MACE"]); return fr["fraction_at_obs_lower_CI"]-fr["design_fraction"]
lo_,hi_=0.05,1.0
for _ in range(40):
    mid=(lo_+hi_)/2
    if gap(mid)<0: hi_=mid
    else: lo_=mid
out["attenuation_factor_bound_equals_design_fraction"]=hi_
NFd=pd.DataFrame(NF); NFd.to_csv(X+"fraction_bounds_new_specs.tsv",sep="	",index=False)
# >=90 fraction
add90=NEW["subpop90"]["fraction"]
out["new_specs_bound_below_design"]=bool((NFd.fraction_at_obs_lower_CI<NFd.design_fraction).all() and add90["fraction_at_obs_lower_CI"]<add90["design_fraction"])
json.dump(NEW,open(X+"v3_new_results.json","w"),indent=1)
json.dump(out,open(X+"v3_extras.json","w"),indent=1)
print(json.dumps(out,indent=1)); print(NFd.round(3).to_string()); print(json.dumps({k:NEW[k] for k in ["megastroke_primary","megastroke_lifelong"]},indent=1))

# v3 new analyses: >=90 mg/dL subpopulation, ischemic-stroke outcome, UKB assay-range sensitivity, own LDL-based rho
import numpy as np, pandas as pd, json, os, subprocess
from scipy import stats
A="/workspace/lpa-horizon/v4build/analysis/"; D="/workspace/lpa-horizon/v4build/data/"; L=A+"locked/"; O="/workspace/lpa-horizon/v4build/v3work/locked/"
src=open(A+"22_translate_locked.py").read()
import re
for fn in ["translation_locked.tsv","reversibility_curve.tsv","forecasts.tsv","forecast_sensitivity.tsv"]:
    src=src.replace('L+"'+fn+'"','"'+O+'chk_'+fn+'"')
src=src.replace('L+"reversibility.json"','"'+O+'chk_reversibility.json"')
g={}; exec(src,g)
N=g["N"]; rng=np.random.default_rng(20261214)
dC=g["dC"]; dS=g["dS"]; DTAd=g["DTAd"]; R0=g["R0"]; W=dict(g["W"]); mace_ln=g["mace_ln"]; ci_se=g["ci_se"]; draws=g["draws"]
rho0=float(np.median(R0))
res={}
def summ(ln,obs):
    so=ci_se(obs[1],obs[2]); m=float(np.median(ln)); z=(np.log(obs[0])-m)/np.sqrt(so**2+np.var(ln))
    return dict(pred_HR=float(np.exp(m)),lo=float(np.exp(np.percentile(ln,2.5))),hi=float(np.exp(np.percentile(ln,97.5))),p_vs_observed=float(2*stats.norm.sf(abs(z))),
                power=float(stats.norm.cdf(abs(m)/so-1.96)+stats.norm.cdf(-abs(m)/so-1.96)))
def frac(lnlife,obs):
    Lm=float(np.median(lnlife)); lo=rng.normal(np.log(obs[0]),ci_se(obs[1],obs[2]),N)/lnlife
    return dict(lifelong_HR=float(np.exp(Lm)),fraction_at_obs_lower_CI=float(np.log(obs[1])/Lm),fraction_est=float(np.median(lo)),fraction_est_lo=float(np.percentile(lo,2.5)),fraction_est_hi=float(np.percentile(lo,97.5)),design_fraction=float(np.log(0.805)/Lm))
# ---------------- R1: Lp(a) >=90 mg/dL subpopulation ----------------
OBS90=(1.00,0.87,1.15)
med_full=(235.6+236.2)/2; med_90=(256.8+257.0)/2
base_ratio=med_90/med_full; pct_ratio=76.6/77.7
D90=144.1*base_ratio*pct_ratio
D90_baseonly=144.1*base_ratio
res["subpop90"]=dict(median_baseline_full=med_full,median_baseline_90=med_90,baseline_ratio=base_ratio,pct_ratio=pct_ratio,delta90=D90,delta90_baseline_only=D90_baseonly,
   n_pelacarsen=3266,n_placebo=3274,events=[402,403],observed=OBS90,observed_P=0.99)
d90=rng.normal(D90,D90*g["DTA_SE"]/144.1,N)
ln90=mace_ln(dC,dS,d90,R0); res["subpop90"]["primary"]=summ(ln90,OBS90)
ln90l=mace_ln(dC,dS,d90,np.ones(N)); res["subpop90"]["lifelong"]=summ(ln90l,OBS90); res["subpop90"]["fraction"]=frac(ln90l,OBS90)
d90b=rng.normal(D90_baseonly,D90_baseonly*g["DTA_SE"]/144.1,N)
res["subpop90"]["primary_baseline_ratio_only"]=summ(mace_ln(dC,dS,d90b,R0),OBS90)
se90=ci_se(0.87,1.15); z=(np.log(1.00)-np.log(0.805))/se90; res["subpop90"]["design_P"]=float(2*stats.norm.sf(abs(z)))
# ---------------- R5: ischemic stroke ----------------
def load_gs(path,rc):
    gs=pd.read_csv(path,sep="	",dtype=str); gs=gs[gs[rc].isin(set(INS.rsid))].drop_duplicates(rc); return gs
INS=pd.read_csv(L+"instruments_diag_FinnGen_I9_STR.tsv",sep="	")
def ivw(bx,by,sy):
    w=1/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2); se=np.sqrt(1/np.sum(w*bx**2)); Q=np.sum(w*(by-b*bx)**2); k=len(bx)
    return dict(b=b,se=se*np.sqrt(max(1,Q/(k-1))),Q=Q,Q_p=float(1-stats.chi2.cdf(Q,k-1)),k=k)
def match(path,rc,ea_c,oa_c):
    gs=load_gs(path,rc); m=INS.merge(gs,left_on="rsid",right_on=rc,suffixes=("","_g")); rows=[]
    for _,r in m.iterrows():
        ea=str(r[ea_c]).upper(); oa=str(r[oa_c]).upper()
        try: by=float(r["beta"]); sy=float(r["standard_error"])
        except: continue
        if ea==r.alt and oa==r.ref: pass
        elif ea==r.ref and oa==r.alt: by=-by
        else: continue
        rows.append(dict(rsid=r.rsid,bx=r.bx,sx=r.sx,by=by,sy=sy,by_fg=r.by,sy_fg=r.sy))
    return pd.DataFrame(rows)
stroke={}
for name,path,rc,ea,oa in [("GIGASTROKE 2022 ischemic stroke, European (GCST90104540)","gigastroke_IS_EUR_GCST90104540.h.tsv.gz","rsid","effect_allele","other_allele"),
                          ("MEGASTROKE 2018 ischemic stroke, European (GCST006908)","megastroke_AIS_EUR_GCST006908.h.tsv.gz","hm_rsid","effect_allele","other_allele")]:
    d=match(D+path,rc,ea,oa); e=ivw(d.bx.values,d.by.values,d.sy.values); f=ivw(d.bx.values,d.by_fg.values,d.sy_fg.values)
    stroke[name]=dict(k=e["k"],beta=e["b"],se=e["se"],OR50=float(np.exp(50*e["b"])),OR50_lo=float(np.exp(50*(e["b"]-1.96*e["se"]))),OR50_hi=float(np.exp(50*(e["b"]+1.96*e["se"]))),Q_p=e["Q_p"],
                      finngen_same_variants_beta=f["b"],finngen_same_variants_se=f["se"])
    d.to_csv(O+"stroke_"+name.split()[0]+"_instruments.tsv",sep="	",index=False)
res["ischemic_stroke_MR"]=stroke
gs=stroke["GIGASTROKE 2022 ischemic stroke, European (GCST90104540)"]
dIS=draws(gs["beta"],gs["se"])
# weight of stroke component unchanged; replace stroke estimate
lnIS=mace_ln(dC,dIS,DTAd,R0); res["ischemic_primary"]=summ(lnIS,g["OBS"]["MACE"])
lnISl=mace_ln(dC,dIS,DTAd,np.ones(N)); res["ischemic_lifelong"]=summ(lnISl,g["OBS"]["MACE"]); res["ischemic_fraction"]=frac(lnISl,g["OBS"]["MACE"])
res["stroke_component_prediction_ischemic"]=summ(-(dIS*DTAd*R0),g["OBS"]["Stroke"])
json.dump(res,open(O+"v3_new_results_partial.json","w"),indent=1)
print(json.dumps(res,indent=1))

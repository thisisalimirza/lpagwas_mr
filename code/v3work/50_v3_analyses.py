# v3 additional analyses + fraction upper bounds across all specifications
import numpy as np, pandas as pd, json, os, subprocess
from scipy import stats
A="/workspace/lpa-horizon/v4build/analysis/"; D="/workspace/lpa-horizon/v4build/data/"; L=A+"locked/"; V="/workspace/lpa-horizon/v4build/v3work/"; O=V+"locked/"
src=open(A+"22_translate_locked.py").read()
src=src.replace('TR.to_csv(L+"translation_locked.tsv"','TR.to_csv("/workspace/lpa-horizon/v4build/v3work/locked/translation_locked_check.tsv"').replace('curve.to_csv(L+"reversibility_curve.tsv"','curve.to_csv("/workspace/lpa-horizon/v4build/v3work/locked/reversibility_curve_check.tsv"').replace('FCd.to_csv(L+"forecasts.tsv"','FCd.to_csv("/workspace/lpa-horizon/v4build/v3work/locked/forecasts_check.tsv"').replace('pd.DataFrame(fs).to_csv(L+"forecast_sensitivity.tsv"','pd.DataFrame(fs).to_csv("/workspace/lpa-horizon/v4build/v3work/locked/forecast_sensitivity_check.tsv"').replace('json.dump(REV,open(L+"reversibility.json","w")','json.dump(REV,open("/workspace/lpa-horizon/v4build/v3work/locked/reversibility_check.json","w")')
g={}; exec(src,g)
N=g["N"]; rng=g["rng"]; O=V+"locked/"
TR=g["TR"]; R0=g["R0"]; dC=g["dC"]; dS=g["dS"]; DTAd=g["DTAd"]; W=g["W"]; mace_ln=g["mace_ln"]; ci_se=g["ci_se"]; draws=g["draws"]; pick=g["pick"]
rho0=float(np.median(R0))
out={}
def ci(x): return [float(np.percentile(x,2.5)),float(np.percentile(x,97.5))]
# ---------- lifelong log-HR for each specification (for fraction bounds) ----------
lnLife0=mace_ln(dC,dS,DTAd,np.ones(N))
def cmp_p(obs,ln):
    so=ci_se(obs[1],obs[2]); z=(np.log(obs[0])-np.median(ln))/np.sqrt(so**2+np.var(ln)); return float(2*(1-stats.norm.cdf(abs(z))))
rows=[]
MV=pd.read_csv(L+"mvmr_results.tsv",sep="	")
def life_for(group,label):
    # returns lifelong log-HR draws and the rho used in that row's prediction
    if group.startswith("Sensitivity: scaling model"):
        if label.startswith("Lifelong"): return lnLife0, 1.0
        if label.startswith("LDL rule, Ference"): return lnLife0, float(np.median(g["ratio"]("LDL rule, Ference 2012 x CTT")))
        if label.startswith("Cumulative"): return lnLife0, float(np.median(g["ratio"]("Cumulative exposure")))
        if label.startswith("Protocol"): return None, None   # fixed rule, not a fraction of the lifelong estimate
    if group.startswith("Sensitivity: discontinuation"):
        for k,v in g["EXPO"].items():
            if k==label: return mace_ln(dC,dS,v,np.ones(N)), rho0
    alt={"Weighted median":("cisLPA_r2<0.01","Weighted median"),"MR-Egger":("cisLPA_r2<0.01","MR-Egger"),"LD-corrected IVW (top 40, r2<0.2)":("cisLPA_top40_r2<0.2_LDcorrected","Correlated IVW (GLS)"),
         "IVW, r2<0.1 (280 variants)":("cisLPA_r2<0.1","IVW (MRE)"),"IVW, Q-outliers removed":("cisLPA_r2<0.01_Q-outliers-removed","IVW (MRE)"),"IVW, Cook's-distance outliers removed":("cisLPA_r2<0.01_Cook-outliers-removed","IVW (MRE)")}
    if label in alt:
        s,m=alt[label]; b1,s1=pick("FinnGen_I9_CHD",s,m); b2,s2=pick("FinnGen_I9_STR",s,m)
        return mace_ln(draws(b1,s1),draws(b2,s2),DTAd,np.ones(N)), rho0
    if label.startswith("MI component"): bM,sM=pick("FinnGen_I9_MI_STRICT"); return mace_ln(dC,dS,DTAd,np.ones(N),bmi=draws(bM,sM)), rho0
    if label.startswith("Aragam"): bA,sA=pick("Aragam2022_CAD"); return mace_ln(draws(bA,sA),dS,DTAd,np.ones(N)), rho0
    if label.startswith("Burgess"):
        bB=-np.log(0.942)/(10*(235.6/108.4)); sB=ci_se(0.933,0.951)/(10*(235.6/108.4)); return mace_ln(draws(bB,sB),dS,DTAd,np.ones(N)), rho0
    if label.startswith("Multivariable"):
        mdl="apoB" if "apoB" in label else "LDL-C"
        rc=MV[(MV.exposure=="Lp(a)")&(MV.outcome=="FinnGen_I9_CHD")&(MV.model==mdl)].iloc[0]; rs=MV[(MV.exposure=="Lp(a)")&(MV.outcome=="FinnGen_I9_STR")&(MV.model==mdl)].iloc[0]
        return mace_ln(draws(rc.b,rc.se),draws(rs.b,rs.se),DTAd,np.ones(N)), rho0
    if label.startswith("CV-death coronary share"):
        sh=0.0 if label.endswith("share 0%") else 1.0; return mace_ln(dC,dS,DTAd,np.ones(N),share=sh), rho0
    if label.startswith("Equal"): return mace_ln(dC,dS,DTAd,np.ones(N),w={k:0.25 for k in W}), rho0
    if label.startswith("Coronary-only"): return -(dC*DTAd), rho0
    return lnLife0, rho0
lnObs=rng.normal(np.log(1.02),g["SE_T"],N)
for _,r in TR.iterrows():
    life,rho=life_for(r.group,r.scenario)
    d=dict(group=r.group,scenario=r.scenario,compare_to=r.compare_to,pred_HR=r.pred_HR,lo=r.lo,hi=r.hi,p_vs_observed=r.p_consistency)
    if life is not None and r.compare_to=="MACE":
        Lm=float(np.median(life)); obs=g["OBS"]["MACE"]
        d["lifelong_HR"]=float(np.exp(Lm))
        d["fraction_at_obs_lower_CI"]=float(np.log(obs[1])/Lm)        # fraction where prediction equals 0.90
        rr=lnObs/life; d["fraction_est"]=float(np.median(rr)); d["fraction_est_lo"],d["fraction_est_hi"]=ci(rr)
        d["design_fraction"]=float(np.log(0.805)/Lm)
        chk=np.exp(np.median(life)*rho); d["check_pred_from_life_x_rho"]=float(chk)
    rows.append(d)
FB=pd.DataFrame(rows); FB.to_csv("/workspace/lpa-horizon/v4build/v3work/locked/fraction_bounds_all_specs.tsv",sep="	",index=False)
pd.set_option("display.width",260); pd.set_option("display.max_colwidth",70)
print(FB.round(4).to_string())

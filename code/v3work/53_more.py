import numpy as np, pandas as pd, json
from scipy import stats
A="/workspace/lpa-horizon/v4build/analysis/"; D="/workspace/lpa-horizon/v4build/data/"; L=A+"locked/"; O="/workspace/lpa-horizon/v4build/v3work/locked/"
src=open(A+"22_translate_locked.py").read()
for fn in ["translation_locked.tsv","reversibility_curve.tsv","forecasts.tsv","forecast_sensitivity.tsv","reversibility.json"]:
    src=src.replace('L+"'+fn+'"','"'+O+'chk_'+fn+'"')
g={}; exec(src,g)
N=g["N"]; rng=np.random.default_rng(20261215)
dC=g["dC"]; dS=g["dS"]; DTAd=g["DTAd"]; R0=g["R0"]; mace_ln=g["mace_ln"]; ci_se=g["ci_se"]; draws=g["draws"]; OBS=g["OBS"]
def summ(ln,obs):
    so=ci_se(obs[1],obs[2]); m=float(np.median(ln)); z=(np.log(obs[0])-m)/np.sqrt(so**2+np.var(ln))
    return dict(pred_HR=float(np.exp(m)),lo=float(np.exp(np.percentile(ln,2.5))),hi=float(np.exp(np.percentile(ln,97.5))),p_vs_observed=float(2*stats.norm.sf(abs(z))))
res={}
# E2: unscaled HR with MI-specific estimate on the MI component
bM,sM=g["pick"]("FinnGen_I9_MI_STRICT")
res["E2_unscaled_primary_mapping_CHD_on_MI"]=summ(mace_ln(dC,dS,DTAd,np.ones(N)),OBS["MACE"])
res["E2_unscaled_MI_specific_on_MI"]=summ(mace_ln(dC,dS,DTAd,np.ones(N),bmi=draws(bM,sM)),OBS["MACE"])
res["E2_weights"]=g["W"]
# R3 ceiling: predictions
C=json.load(open(O+"ceiling_sensitivity_MR.json"))
for key in ["irnt_exposure_rescaled_to_nmol","raw_variants_abs_bx_below_20","raw_variants_abs_bx_below_10","wald_rs10455872"]:
    bc,sc,_=C["FinnGen_I9_CHD"][key]; bs,ss,_=C["FinnGen_I9_STR"][key]
    res["ceiling_"+key]=dict(primary=summ(mace_ln(draws(bc,sc),draws(bs,ss),DTAd,R0),OBS["MACE"]),lifelong=summ(mace_ln(draws(bc,sc),draws(bs,ss),DTAd,np.ones(N)),OBS["MACE"]),beta_CHD=bc,beta_STR=bs)
# attenuation bound: if UKB exposure effects attenuated by factor a, MR betas scale by a
for a in [0.9,0.8,0.7]:
    bc=C["FinnGen_I9_CHD"]["raw_all"][0]*a; sc=C["FinnGen_I9_CHD"]["raw_all"][1]*a
    bs=C["FinnGen_I9_STR"]["raw_all"][0]*a; ss=C["FinnGen_I9_STR"]["raw_all"][1]*a
    res[f"ceiling_atten_factor_{a}"]=dict(primary=summ(mace_ln(draws(bc,sc),draws(bs,ss),DTAd,R0),OBS["MACE"]),lifelong=summ(mace_ln(draws(bc,sc),draws(bs,ss),DTAd,np.ones(N)),OBS["MACE"]))
json.dump(res,open(O+"v3_more_results.json","w"),indent=1)
print(json.dumps(res,indent=1))

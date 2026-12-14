# v5: sensitivity of the primary predictions to correlation between the CHD and stroke IVW estimates (shared FinnGen controls).
# The primary analysis draws the two estimates independently; here the same draws are re-used (common random numbers) with correlation rho.
import numpy as np, pandas as pd, json
from scipy import stats
B="/workspace/lpa-horizon/v4build/"; A=B+"analysis/"; L=A+"locked/"; O=B+"v3work/locked/"; X=B+"v3work/out/"
src=open(A+"22_translate_locked.py").read()
for fn in ["translation_locked.tsv","reversibility_curve.tsv","forecasts.tsv","forecast_sensitivity.tsv"]:
    src=src.replace('L+"'+fn+'"','"'+O+'chk5_'+fn+'"')
src=src.replace('L+"reversibility.json"','"'+O+'chk5_reversibility.json"')
g={}; exec(src,g)
N=g["N"]; dC=g["dC"]; dS=g["dS"]; DTAd=g["DTAd"]; R0=g["R0"]; mace_ln=g["mace_ln"]; ci_se=g["ci_se"]; OBS=g["OBS"]["MACE"]; lnObs=g["lnObs"]
bC,sC=g["bC"],g["sC"]; bS,sS=g["bS"],g["sS"]
zC=(dC-bC)/sC; zS=(dS-bS)/sS
cj=json.load(open(O+"chd_stroke_error_correlation.json")); RHO_ERR=float(cj["error_correlation_ldsc"])
c=pd.read_csv(A+"instruments_FinnGen_I9_CHD_cisLPA_r2lt0.01.tsv",sep="\t").set_index("rsid"); s=pd.read_csv(A+"instruments_FinnGen_I9_STR_cisLPA_r2lt0.01.tsv",sep="\t").set_index("rsid")
ids=c.index.intersection(s.index); c=c.loc[ids]; s=s.loc[ids]; gx=c.bx.values
DC=np.sum(gx**2/c.sy.values**2); DS=np.sum(gx**2/s.sy.values**2); sh=np.sum(gx**2/(c.sy.values*s.sy.values))
RHO_MR=float(RHO_ERR*sh/np.sqrt(DC*DS))
so=ci_se(OBS[1],OBS[2])
def stats_for(ln):
    m=float(np.median(ln)); z=(np.log(OBS[0])-m)/np.sqrt(so**2+np.var(ln)); a=abs(m)/so
    return dict(pred_HR=float(np.exp(m)),lo=float(np.exp(np.percentile(ln,2.5))),hi=float(np.exp(np.percentile(ln,97.5))),p=float(2*stats.norm.sf(abs(z))),
                power=float(stats.norm.cdf(a-1.96)+stats.norm.cdf(-a-1.96)),sd_ln=float(np.std(ln)))
# LDL-based share (own estimate, primary instrument set, vascular anchor): same construction as 54_ldl_rho.py, fixed seed
LD=pd.read_csv(O+"ldl_rho_own.tsv",sep="\t"); PRM=LD[(LD.primary)&(LD.trial_anchor.str.contains("vascular"))].iloc[0]
rg=np.random.default_rng(20261230); lt=rg.normal(np.log(0.78),(np.log(0.80)-np.log(0.76))/3.92,N); bg=rg.normal(PRM.beta_per_mmol,PRM.se,N); rho_own=np.clip(lt/(-bg),0,None)
out={"rho_mr_estimates":RHO_MR,"rho_error_ldsc":RHO_ERR,"rows":[]}
for rho in [0.0,RHO_MR,0.25,0.5]:
    dSr=bS+sS*(rho*zC+np.sqrt(1-rho**2)*zS)
    r={"rho":rho}
    r["primary_041"]=stats_for(mace_ln(dC,dSr,DTAd,R0))
    r["lifelong"]=stats_for(mace_ln(dC,dSr,DTAd,np.ones(N)))
    lnlife=mace_ln(dC,dSr,DTAd,np.ones(N)); share=lnObs/lnlife
    r["share"]=dict(est=float(np.median(share)),lo=float(np.percentile(share,2.5)),hi=float(np.percentile(share,97.5)))
    r["ldl_own_share"]=stats_for(mace_ln(dC,dSr,DTAd,rho_own))
    lnlife_d=float(np.median(lnlife)); r["design_share"]=float(np.log(0.805)/lnlife_d)
    out["rows"].append(r)
json.dump(out,open(X+"v5_covariance.json","w"),indent=1)
for r in out["rows"]:
    p=r["primary_041"]; l=r["lifelong"]; w=r["ldl_own_share"]; sh=r["share"]
    print(f"rho={r['rho']:.4f} primary {p['pred_HR']:.4f} ({p['lo']:.4f}-{p['hi']:.4f}) P={p['p']:.4f} pow={p['power']:.4f} | lifelong {l['pred_HR']:.4f} ({l['lo']:.4f}-{l['hi']:.4f}) | share {sh['est']:.4f} ({sh['lo']:.4f} to {sh['hi']:.4f}) design {r['design_share']:.4f} | ldl-own {w['pred_HR']:.4f} ({w['lo']:.4f}-{w['hi']:.4f}) P={w['p']:.4f}")

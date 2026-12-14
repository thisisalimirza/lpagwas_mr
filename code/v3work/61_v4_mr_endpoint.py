# v4: MR reporting additions (MR-PRESSO, LD-aware IVW on the primary 68 variants, leave-one-variant-out effect on the
# trial prediction) and first-event bounding of the MACE component weights.
import numpy as np, pandas as pd, json, subprocess, os
from scipy import stats
B="/workspace/lpa-horizon/v4build/"; A=B+"analysis/"; L=A+"locked/"; O=B+"v3work/locked/"; X=B+"v3work/out/"
LD=B+"data/ld/ldref"
src=open(A+"22_translate_locked.py").read()
for fn in ["translation_locked.tsv","reversibility_curve.tsv","forecasts.tsv","forecast_sensitivity.tsv"]:
    src=src.replace('L+"'+fn+'"','"'+O+'chk4_'+fn+'"')
src=src.replace('L+"reversibility.json"','"'+O+'chk4_reversibility.json"')
g={}; exec(src,g)
N=g["N"]; dC=g["dC"]; dS=g["dS"]; DTAd=g["DTAd"]; R0=g["R0"]; mace_ln=g["mace_ln"]; ci_se=g["ci_se"]; OBS=g["OBS"]; W=g["W"]; COMPEV=g["COMPEV"]
MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t")
def pick(o,s="cisLPA_r2<0.01",m="IVW (MRE)"):
    r=MR[(MR.outcome==o)&(MR.set==s)&(MR.method==m)].iloc[0]; return float(r.beta_per_nmol),float(r.se)
rng=np.random.default_rng(20261220)
out={}
def ivw(bx,by,sy):
    w=1/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2); sef=1/np.sqrt(np.sum(w*bx**2)); k=len(bx)
    Q=np.sum(((by-b*bx)/sy)**2); phi=max(1,Q/(k-1)); return b,sef*np.sqrt(phi),Q
# ---------------- MR-PRESSO (Verbanck et al. 2018), implemented from the published algorithm ----------------
def presso(bx,sx,by,sy,nsim=10000,seed=1):
    r=np.random.default_rng(seed); k=len(bx); w=1/sy**2
    def loo_fit(bxv,byv):
        bl=np.empty(k)
        for j in range(k):
            m=np.arange(k)!=j; bl[j]=np.sum(w[m]*bxv[m]*byv[m])/np.sum(w[m]*bxv[m]**2)
        return bl
    bl=loo_fit(bx,by); res_obs=(by-bl*bx)**2*w; RSSobs=res_obs.sum()
    RSSexp=np.empty(nsim); res_exp=np.empty((nsim,k))
    for s in range(nsim):
        bxs=r.normal(bx,sx); bys=r.normal(bl*bx,sy)
        bls=loo_fit(bxs,bys); re=(bys-bls*bxs)**2*w; res_exp[s]=re; RSSexp[s]=re.sum()
    pglob=(np.sum(RSSexp>=RSSobs)+1)/(nsim+1)
    pout=np.minimum(1,((res_exp>=res_obs).sum(0)+1)/(nsim+1)*k)
    outl=np.where(pout<0.05)[0]
    b_all,se_all,_=ivw(bx,by,sy)
    res=dict(k=k,RSSobs=float(RSSobs),global_p=float(pglob),n_outliers=int(len(outl)),b_raw=float(b_all),se_raw=float(se_all))
    if len(outl) and len(outl)<k-2:
        m=np.ones(k,bool); m[outl]=False; bc,sec,_=ivw(bx[m],by[m],sy[m]); res.update(b_corrected=float(bc),se_corrected=float(sec),outlier_index=outl.tolist())
        # distortion test: compare raw and corrected estimates, expected distribution by resampling non-outlier sets
        diffs=[]
        for s in range(2000):
            idx=r.choice(np.where(m)[0],size=m.sum(),replace=True); bb,_,_=ivw(bx[idx],by[idx],sy[idx]); diffs.append(bb)
        diffs=np.array(diffs); obs_d=(b_all-bc)/abs(bc); exp_d=(b_all-diffs)/np.abs(diffs)
        res["distortion_pct"]=float(100*obs_d); res["distortion_p"]=float(np.mean(np.abs(exp_d)>=abs(obs_d)))
    return res
PR={}; INST={}
for oc in ["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]:
    d=pd.read_csv(A+f"instruments_{oc}_cisLPA_r2lt0.01.tsv",sep="\t"); INST[oc]=d
    b,se,Q=ivw(d.bx.values,d.by.values,d.sy.values); bl,sl=pick(oc)
    assert abs(b-bl)<1e-12 and abs(se-sl)<1e-12, (oc,b,bl,se,sl)
    p=presso(d.bx.values,d.sx.values,d.by.values,d.sy.values,seed=20261221)
    if "outlier_index" in p: p["outliers"]=d.rsid.values[p.pop("outlier_index")].tolist()
    for kk in ["b_raw","b_corrected"]:
        if kk in p:
            s=p["se_raw" if kk=="b_raw" else "se_corrected"]; p[kk.replace("b_","OR50_")]=[float(np.exp(50*p[kk])),float(np.exp(50*(p[kk]-1.96*s))),float(np.exp(50*(p[kk]+1.96*s)))]
    PR[oc]=p
out["mr_presso"]=PR
# ---------------- LD-aware (correlated-instrument) IVW on the primary 68 variants ----------------
def ldmat(ids):
    f=A+"tmp_ld_v4"; pd.Series(ids).to_csv(f+".snps",index=False,header=False)
    subprocess.run(["plink1.9","--bfile",LD,"--extract",f+".snps","--r","square","--keep-allele-order","--out",f],capture_output=True)
    R=np.loadtxt(f+".ld"); bim=pd.read_csv(LD+".bim",sep="\t",header=None); order=[i for i in bim[1] if i in set(ids)]
    a1=dict(zip(bim[1],bim[4])); a2=dict(zip(bim[1],bim[5]))
    for e in [".snps",".ld",".log",".nosex"]:
        if os.path.exists(f+e): os.remove(f+e)
    return pd.DataFrame(np.atleast_2d(R),index=order,columns=order),a1,a2
GLS={}
for oc,d in INST.items():
    R,a1,a2=ldmat(list(d.ldid)); c=d.set_index("ldid").loc[R.index]
    sgn=np.array([1 if a1[i]==c.loc[i,"alt"] else (-1 if a2[i]==c.loc[i,"alt"] else np.nan) for i in R.index]); ok=~np.isnan(sgn)
    Rm=R.values[np.ix_(ok,ok)]*np.outer(sgn[ok],sgn[ok]); cc=c[ok]
    Om=np.outer(cc.sy.values,cc.sy.values)*Rm; Oi=np.linalg.inv(Om); bx=cc.bx.values; by=cc.by.values
    b=(bx@Oi@by)/(bx@Oi@bx); sef=np.sqrt(1/(bx@Oi@bx)); res=by-b*bx; Q=float(res@Oi@res); k=len(bx); se=sef*np.sqrt(max(1,Q/(k-1)))
    off=np.abs(Rm[np.triu_indices(k,1)])
    GLS[oc]=dict(k=int(k),b=float(b),se=float(se),OR50=[float(np.exp(50*b)),float(np.exp(50*(b-1.96*se))),float(np.exp(50*(b+1.96*se)))],max_abs_r=float(off.max()),max_r2=float((off**2).max()),Q=Q)
out["ld_aware_ivw_68"]=GLS
# predicted HR using LD-aware estimates
bCg,sCg=GLS["FinnGen_I9_CHD"]["b"],GLS["FinnGen_I9_CHD"]["se"]; bSg,sSg=GLS["FinnGen_I9_STR"]["b"],GLS["FinnGen_I9_STR"]["se"]
def summ(ln,obs=OBS["MACE"]):
    so=ci_se(obs[1],obs[2]); m=float(np.median(ln)); z=(np.log(obs[0])-m)/np.sqrt(so**2+np.var(ln))
    return dict(pred_HR=float(np.exp(m)),lo=float(np.exp(np.percentile(ln,2.5))),hi=float(np.exp(np.percentile(ln,97.5))),p_vs_observed=float(2*stats.norm.sf(abs(z))),power=float(stats.norm.cdf(abs(m)/so-1.96)+stats.norm.cdf(-abs(m)/so-1.96)))
def frac(lnlife,obs=OBS["MACE"]):
    Lm=float(np.median(lnlife)); lo=g["lnObs"]/lnlife  # same observed-HR draws as the locked reversibility analysis
    return dict(lifelong_HR=float(np.exp(Lm)),fraction_at_obs_lower_CI=float(np.log(obs[1])/Lm),fraction_est=float(np.median(lo)),fraction_est_lo=float(np.percentile(lo,2.5)),fraction_est_hi=float(np.percentile(lo,97.5)),design_fraction=float(np.log(0.805)/Lm))
dCg=rng.normal(bCg,sCg,N); dSg=rng.normal(bSg,sSg,N)
out["ld_aware_prediction"]=summ(mace_ln(dCg,dSg,DTAd,R0)); out["ld_aware_prediction"].update(frac(mace_ln(dCg,dSg,DTAd,np.ones(N))))
# PRESSO-corrected prediction (CHD outliers removed; stroke unchanged if no outliers)
def bse(oc):
    p=PR[oc]; return (p.get("b_corrected",p["b_raw"]),p.get("se_corrected",p["se_raw"]))
bCp,sCp=bse("FinnGen_I9_CHD"); bSp,sSp=bse("FinnGen_I9_STR")
dCp=rng.normal(bCp,sCp,N); dSp=rng.normal(bSp,sSp,N)
out["presso_prediction"]=summ(mace_ln(dCp,dSp,DTAd,R0)); out["presso_prediction"].update(frac(mace_ln(dCp,dSp,DTAd,np.ones(N))))
# ---------------- leave-one-variant-out: effect on the point prediction and on the bound ----------------
dc=INST["FinnGen_I9_CHD"]; ds=INST["FinnGen_I9_STR"]
assert list(dc.rsid)==list(ds.rsid)
r0=float(np.median(R0)); D=144.1
def point(bc,bs,w=W,share=0.5):
    eff=w["MI"]*bc+w["Urgent coronary revascularization"]*bc+w["Stroke"]*bs+w["CV death"]*share*bc
    return float(np.exp(-eff*D*r0)), float(np.log(0.90)/(-eff*D)), float(np.log(0.805)/(-eff*D))
LOO=[]
for j in range(len(dc)):
    m=np.arange(len(dc))!=j
    bc,_,_=ivw(dc.bx.values[m],dc.by.values[m],dc.sy.values[m]); bs,_,_=ivw(ds.bx.values[m],ds.by.values[m],ds.sy.values[m])
    hr,fb,df=point(bc,bs); LOO.append(dict(left_out=dc.rsid.values[j],b_CHD=bc,b_STR=bs,OR50_CHD=np.exp(50*bc),OR50_STR=np.exp(50*bs),point_pred_HR=hr,fraction_at_obs_lower_CI=fb,design_fraction=df))
LOO=pd.DataFrame(LOO); LOO.to_csv(X+"v4_leave_one_out_prediction.tsv",sep="\t",index=False)
hr0,fb0,df0=point(pick("FinnGen_I9_CHD")[0],pick("FinnGen_I9_STR")[0])
out["loo"]=dict(n=len(LOO),point_pred_full=hr0,point_pred_range=[float(LOO.point_pred_HR.min()),float(LOO.point_pred_HR.max())],
  fraction_bound_full=fb0,fraction_bound_range=[float(LOO.fraction_at_obs_lower_CI.min()),float(LOO.fraction_at_obs_lower_CI.max())],
  OR50_CHD_range=[float(LOO.OR50_CHD.min()),float(LOO.OR50_CHD.max())],OR50_STR_range=[float(LOO.OR50_STR.min()),float(LOO.OR50_STR.max())],
  bound_below_design_all=bool((LOO.fraction_at_obs_lower_CI<LOO.design_fraction).all()))
# ---------------- endpoint weights: reported counts and first-event bounding ----------------
comp={k:sum(v) for k,v in COMPEV.items()}; total_comp=sum(comp.values()); first_events=511+503; excess=total_comp-first_events
out["endpoint_counts"]=dict(component_counts=comp,component_total=total_comp,primary_first_events=first_events,excess_over_first_events=excess,
   weights_primary={k:comp[k]/total_comp for k in comp})
scen={"Reported component counts (primary)":comp,
      "First-event bound: excess removed from cardiovascular death":{**comp,"CV death":comp["CV death"]-excess},
      "First-event bound: excess removed from myocardial infarction (smallest predicted effect)":{**comp,"MI":comp["MI"]-excess},
      "First-event bound: excess removed from stroke (largest predicted effect)":{**comp,"Stroke":comp["Stroke"]-excess}}
EW=[]
for lab,cnt in scen.items():
    tot=sum(cnt.values()); w={k:v/tot for k,v in cnt.items()}
    s=summ(mace_ln(dC,dS,DTAd,R0,w=w)); f=frac(mace_ln(dC,dS,DTAd,np.ones(N),w=w))
    EW.append(dict(scenario=lab,n_MI=cnt["MI"],n_revasc=cnt["Urgent coronary revascularization"],n_stroke=cnt["Stroke"],n_cvdeath=cnt["CV death"],total=tot,
       w_MI=w["MI"],w_revasc=w["Urgent coronary revascularization"],w_stroke=w["Stroke"],w_cvdeath=w["CV death"],**s,**f))
EW=pd.DataFrame(EW); EW.to_csv(X+"v4_endpoint_weight_bounds.tsv",sep="\t",index=False)
out["endpoint_bounds_pred_range"]=[float(EW.pred_HR.min()),float(EW.pred_HR.max())]
out["endpoint_bounds_frac_hi_range"]=[float(EW.fraction_est_hi.min()),float(EW.fraction_est_hi.max())]
out["endpoint_bounds_all_below_design"]=bool((EW.fraction_est_hi<EW.design_fraction).all())
REVL=json.load(open(L+"reversibility.json")); r0w=EW.iloc[0]
assert abs(r0w.fraction_est_hi-REVL["rho_hi"])<1e-12 and abs(r0w.fraction_at_obs_lower_CI-REVL["max_fraction_MACE"])<1e-12, (r0w.fraction_est_hi,REVL["rho_hi"])
json.dump(out,open(X+"v4_mr_endpoint.json","w"),indent=1)
print(json.dumps({k:v for k,v in out.items()},indent=1,default=float)); print(EW.round(4).to_string())

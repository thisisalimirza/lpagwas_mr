# R4: genetic LDL-C -> FinnGen R12 CHD (UK Biobank LDL-C GWAS, Neale 30780 raw), paired with CTT 2010 trial estimates,
# to estimate the LDL-equivalence scaling fraction rho from the same outcome data used in the main analysis.
# Neale round 2 effect sizes are per ALTERNATE allele (verified empirically: 96-98% sign concordance with FinnGen CHD
# for strong LDL-C variants whether the alternate allele is minor or major).
import pandas as pd, numpy as np, json, subprocess, os
from scipy import stats
D="/workspace/lpa-horizon/v4build/data/"; A="/workspace/lpa-horizon/v4build/analysis/"; O="/workspace/lpa-horizon/v4build/v3work/locked/"
g=pd.read_csv(D+"neale_ldl_gwsig_extract.tsv",sep="\t")
fg=pd.read_csv(D+"finngen_R12_I9_CHD_ldl_gwsig_rsid.tsv",sep="\t")
fg=fg[~fg.rsids.astype(str).str.contains(",")]
fg=fg.rename(columns={"rsids":"rsid","alt":"ea","ref":"oa","beta":"by","sebeta":"sy"})
COMP={"A":"T","T":"A","C":"G","G":"C"}
m=g.merge(fg[["rsid","ea","oa","by","sy"]],on="rsid")
pal=m.apply(lambda r: COMP.get(r.ref)==r.alt,axis=1); m=m[~pal].copy()
same=(m.ea==m.alt)&(m.oa==m.ref); flip=(m.ea==m.ref)&(m.oa==m.alt)
m.loc[flip,"by"]=-m.loc[flip,"by"]; m=m[same|flip].copy()
m["bx"]=m.b_ldl                      # per alternate allele, mmol/L
m["ldid"]=m.chr.astype(str)+":"+m.pos.astype(str); m["z"]=m.bx/m.se_ldl
APOE=(m.chr.astype(str)=="19")&m.pos.between(44_400_000,46_500_000)
def ivw(bx,by,sy):
    w=1/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2); se=np.sqrt(1/np.sum(w*bx**2)); Q=np.sum(w*(by-b*bx)**2); k=len(bx)
    return float(b),float(se*np.sqrt(max(1,Q/(k-1)))),k,float(Q),float(1-stats.chi2.cdf(Q,k-1))
def egger(bx,by,sy):
    s=np.sign(bx); x=np.abs(bx); y=by*s; w=1/sy**2
    X=np.column_stack([np.ones_like(x),x]); W=np.diag(w)
    cov=np.linalg.inv(X.T@W@X); bhat=cov@(X.T@W@y); res=y-X@bhat; k=len(x); phi=max(1,np.sum(w*res**2)/(k-2))
    se=np.sqrt(np.diag(cov)*phi); return float(bhat[1]),float(se[1]),float(bhat[0]),float(2*stats.t.sf(abs(bhat[0]/se[0]),k-2))
def wmedian(bx,sx,by,sy,nboot=2000,seed=20261216):
    r=by/bx; w=(bx/sy)**2
    def wm(r,w):
        o=np.argsort(r); r=r[o]; w=w[o]/w.sum(); c=np.cumsum(w)-0.5*w; return float(np.interp(0.5,c,r))
    est=wm(r,w); rg=np.random.default_rng(seed); bs=[]
    for _ in range(nboot):
        bxb=rg.normal(bx,sx); byb=rg.normal(by,sy); bs.append(wm(byb/bxb,(bxb/sy)**2))
    return est,float(np.std(bs))
def prune(df,win):
    df=df.reindex(df.z.abs().sort_values(ascending=False).index); keep=[]; taken={}
    for i,r in df.iterrows():
        L=taken.setdefault(r.chr,[])
        if all(abs(r.pos-p)>win for p in L): keep.append(i); L.append(r.pos)
    return df.loc[keep]
sets={}; ref=D+"ld/ldlref"; info={}
assert os.path.exists(ref+".bim"), "LD reference missing: run data/ld/build_ldlref.sh"
bim=set(pd.read_csv(ref+".bim",sep="\t",header=None,usecols=[1])[1])
mm=m[m.ldid.isin(bim)].copy(); mm["P"]=10**(-np.abs(mm.z)/10)   # ranking by |z| (Neale reports P=0 for the strongest variants)
info["n_matched"]=int(len(m)); info["n_in_reference"]=int(len(mm))
for r2 in ["0.001","0.01"]:
    mm[["ldid","P"]].rename(columns={"ldid":"SNP"}).to_csv(A+"tmp_ldlrho.assoc",sep="\t",index=False)
    subprocess.run(["plink1.9","--bfile",ref,"--clump",A+"tmp_ldlrho.assoc","--clump-p1","1","--clump-p2","1","--clump-r2",r2,"--clump-kb","10000","--out",A+"tmp_ldlrho"],capture_output=True,check=True)
    cl=pd.read_csv(A+"tmp_ldlrho.clumped",sep=r"\s+")
    s=mm[mm.ldid.isin(set(cl.SNP))]
    sets[f"LD clumping r2<{r2}, 10 Mb"]=s
    if r2=="0.001": sets["LD clumping r2<0.001, 10 Mb, APOE region excluded"]=s[~((s.chr.astype(str)=="19")&s.pos.between(44_400_000,46_500_000))]
for f in os.listdir(A):
    if f.startswith("tmp_ldlrho"): os.remove(A+f)
sets["Distance pruning 1000 kb (no LD reference)"]=prune(m,1_000_000)
PRIMARY="LD clumping r2<0.001, 10 Mb"
rows=[]
rng=np.random.default_rng(20261216); NN=200_000
CTT={"CTT 2010 major coronary events, RR 0.76 (0.73-0.78) per mmol/L":(0.76,0.73,0.78),"CTT 2010 major vascular events, RR 0.78 (0.76-0.80) per mmol/L":(0.78,0.76,0.80)}
for name,c in sets.items():
    b,se,k,Q,Qp=ivw(c.bx.values,c.by.values,c.sy.values)
    eb,ese,ei,eip=egger(c.bx.values,c.by.values,c.sy.values)
    wb,wse=wmedian(c.bx.values,c.se_ldl.values,c.by.values,c.sy.values)
    for cn,(rr,lo,hi) in CTT.items():
        lt=rng.normal(np.log(rr),(np.log(hi)-np.log(lo))/3.92,NN); bg=rng.normal(b,se,NN)
        rho=lt/(-bg)
        rows.append(dict(instrument_set=name,primary=(name==PRIMARY),k=k,beta_per_mmol=b,se=se,OR_per_mmol=np.exp(b),OR_lo=np.exp(b-1.96*se),OR_hi=np.exp(b+1.96*se),Q=Q,Q_p=Qp,
            I2=max(0.0,(Q-(k-1))/Q),meanF=float(np.mean((c.bx/c.se_ldl)**2)),egger_slope=eb,egger_slope_se=ese,egger_OR=np.exp(eb),egger_intercept=ei,egger_intercept_p=eip,
            wmedian_OR=np.exp(wb),wmedian_lo=np.exp(wb-1.96*wse),wmedian_hi=np.exp(wb+1.96*wse),
            trial_anchor=cn,rho=float(np.median(rho)),rho_lo=float(np.percentile(rho,2.5)),rho_hi=float(np.percentile(rho,97.5))))
for f in os.listdir(O):
    if f.startswith("ldl_instruments_"): os.remove(O+f)
for name,c in sets.items():
    c.assign(instrument_set=name).to_csv(O+"ldl_instruments_"+name.split(" (")[0].replace(", ","_").replace(" ","_").replace("<","lt")+".tsv",sep="\t",index=False)
R=pd.DataFrame(rows); R.to_csv(O+"ldl_rho_own.tsv",sep="\t",index=False)
json.dump(info,open(O+"ldl_rho_own_info.json","w"),indent=1)
pd.set_option("display.width",250); pd.set_option("display.max_colwidth",60)
print(json.dumps(info)); print(R.drop(columns=["Q"]).round(4).to_string())
# predictions for HORIZON 4-point MACE using each estimated rho (other inputs as in the primary analysis)
src=open(A+"22_translate_locked.py").read()
for fn in ["translation_locked.tsv","reversibility_curve.tsv","forecasts.tsv","forecast_sensitivity.tsv","reversibility.json"]:
    src=src.replace('L+"'+fn+'"','"'+O+'chk_'+fn+'"')
G={}; exec(src,G)
OBS=G["OBS"]["MACE"]
def summ(ln,obs):
    so=G["ci_se"](obs[1],obs[2]); mm_=float(np.median(ln)); z=(np.log(obs[0])-mm_)/np.sqrt(so**2+np.var(ln))
    d=np.random.default_rng(7).normal(np.log(obs[0]),so,len(ln))-ln
    return dict(pred_HR=float(np.exp(mm_)),lo=float(np.exp(np.percentile(ln,2.5))),hi=float(np.exp(np.percentile(ln,97.5))),
                p_vs_observed=float(2*stats.norm.sf(abs(z))),p_vs_observed_simulation=float(2*min((d<=0).mean(),(d>=0).mean())))
pred=[]
for name,c in sets.items():
    b,se,k,Q,Qp=ivw(c.bx.values,c.by.values,c.sy.values)
    for cn,(rr,lo,hi) in CTT.items():
        rho=rng.normal(np.log(rr),(np.log(hi)-np.log(lo))/3.92,G["N"])/(-rng.normal(b,se,G["N"]))
        ln=G["mace_ln"](G["dC"],G["dS"],G["DTAd"],np.clip(rho,0,None))
        s=summ(ln,OBS); s.update(instrument_set=name,primary=(name==PRIMARY),trial_anchor=cn,rho_median=float(np.median(rho))); pred.append(s)
PR=pd.DataFrame(pred); PR.to_csv(O+"ldl_rho_own_predictions.tsv",sep="\t",index=False)
print(PR.round(4).to_string())

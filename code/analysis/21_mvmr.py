
# Multivariable MR: Lp(a) adjusted for apoB or LDL-C (UK Biobank Neale raw, both sexes)
import pandas as pd, numpy as np, subprocess, os
from scipy import stats
A="/workspace/lpa-horizon/v4build/analysis/"; D="/workspace/lpa-horizon/v4build/data/"; L=A+"locked/"
ns={}; exec(open(A+"02_mr.py").read(),ns)
g=pd.read_csv(D+"neale_lpa_apob_ldl_gwsig.tsv",sep="\t",dtype={"chr":str})
for c in ["b_lpa","se_lpa","b_apob","se_apob","b_ldl","se_ldl","p_apob","p_ldl"]: g[c]=pd.to_numeric(g[c],errors="coerce")
g=g.dropna(subset=["b_lpa","b_apob","b_ldl"]); g=g[g.maf>=0.01]
lpa_inst=pd.read_csv(A+"instruments_FinnGen_I9_CHD_cisLPA_r2lt0.01.tsv",sep="\t").rsid
leads=pd.read_csv(D+"mvmr_candidate_leads.tsv",sep="\t",dtype={"chr":str})
ref=D+"ld/mvref"
method="distance pruning (>=250 kb) only"
if os.path.exists(ref+".bim"):
    leads["ldid"]=leads.chr+":"+leads.pos.astype(str)
    leads["P"]=10**(-np.maximum(np.abs(leads.b_apob/leads.se_apob),np.abs(leads.b_ldl/leads.se_ldl))/10)
    bim=pd.read_csv(ref+".bim",sep="\t",header=None)
    inref=leads[leads.ldid.isin(set(bim[1]))]
    inref[["ldid","P"]].rename(columns={"ldid":"SNP"}).to_csv(A+"tmp_mv.assoc",sep="\t",index=False)
    subprocess.run(["plink1.9","--bfile",ref,"--clump",A+"tmp_mv.assoc","--clump-p1","1","--clump-p2","1","--clump-r2","0.01","--clump-kb","10000","--out",A+"tmp_mv"],capture_output=True)
    cl=pd.read_csv(A+"tmp_mv.clumped",sep=r"\s+")
    keep=set(cl.SNP)|set(leads.ldid[~leads.ldid.isin(set(bim[1]))])  # variants absent from 1000G kept (distance-pruned)
    leads=leads[leads.ldid.isin(keep)]
    method=f"LD clumping r2<0.01 within 10 Mb in 1000G EUR ({len(inref)} of {len(inref)+ (~leads.ldid.isin(set(bim[1]))).sum()} in reference)"
    for f in os.listdir(A):
        if f.startswith("tmp_mv"): os.remove(A+f)
sel=pd.concat([g[g.rsid.isin(set(lpa_inst))],g[g.rsid.isin(set(leads.rsid))]]).drop_duplicates("rsid")
print("instruments:",len(sel),"(cis-LPA",sel.rsid.isin(set(lpa_inst)).sum(),"; apoB/LDL leads",(~sel.rsid.isin(set(lpa_inst))).sum(),")",method)
COMP={"A":"T","T":"A","C":"G","G":"C"}
def mvivw(X,by,sy):
    w=1/sy**2; XtW=X.T*w; cov0=np.linalg.inv(XtW@X); b=cov0@(XtW@by)
    res=(by-X@b)/sy; k,m=X.shape; phi=max(1,np.sum(res**2)/(k-m)); return b,np.sqrt(np.diag(cov0)*phi),np.sum(res**2)
def condF(Xb,Xs):
    k,m=Xb.shape; out=[]
    for j in range(m):
        o=[i for i in range(m) if i!=j]
        d=np.linalg.lstsq(Xb[:,o],Xb[:,j],rcond=None)[0]
        s2=Xs[:,j]**2+np.sum((d**2)*Xs[:,o]**2,axis=1)
        out.append(np.sum((Xb[:,j]-Xb[:,o]@d)**2/s2)/(k-(m-1)))
    return out
rows=[]
for o in ["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]:
    oc=ns["load_outcome"](o) if False else None
    ep=o.split("_",1)[1]
    oc=pd.read_csv(D+f"finngen_R12_{ep}_matched2.tsv",sep="\t").rename(columns={"rsids":"rsid","alt":"ea","ref":"oa","beta":"by","sebeta":"sy"})
    oc=oc[~oc.rsid.astype(str).str.contains(",")][["rsid","ea","oa","by","sy"]]
    m=sel.merge(oc,on="rsid")
    m=m[~m.apply(lambda r: COMP.get(r.ref)==r.alt,axis=1)]
    same=(m.ea==m.alt)&(m.oa==m.ref); flip=(m.ea==m.ref)&(m.oa==m.alt)
    m.loc[flip,"by"]=-m.loc[flip,"by"]; m=m[same|flip]
    for model,cols in [("apoB",["lpa","apob"]),("LDL-C",["lpa","ldl"]),("apoB and LDL-C",["lpa","apob","ldl"])]:
        X=m[[f"b_{c}" for c in cols]].values; Xs=m[[f"se_{c}" for c in cols]].values
        b,se,Q=mvivw(X,m.by.values,m.sy.values); F=condF(X,Xs)
        for i,c in enumerate(cols):
            nm={"lpa":"Lp(a)","apob":"apoB","ldl":"LDL-C"}[c]; unit={"lpa":"per nmol/L","apob":"per g/L","ldl":"per mmol/L"}[c]
            rows.append(dict(outcome=o,model=model,exposure=nm,unit=unit,k=len(m),b=b[i],se=se[i],p=2*(1-stats.norm.cdf(abs(b[i]/se[i]))),
                             OR_per50=np.exp(50*b[i]) if c=="lpa" else np.exp(b[i]),lo=np.exp((50 if c=="lpa" else 1)*(b[i]-1.96*se[i])),hi=np.exp((50 if c=="lpa" else 1)*(b[i]+1.96*se[i])),condF=F[i]))
    # univariable IVW for Lp(a) on the same instrument set for reference
    b,se,Q=mvivw(m[["b_lpa"]].values,m.by.values,m.sy.values)
    rows.append(dict(outcome=o,model="univariable, same instruments",exposure="Lp(a)",unit="per nmol/L",k=len(m),b=b[0],se=se[0],p=2*(1-stats.norm.cdf(abs(b[0]/se[0]))),OR_per50=np.exp(50*b[0]),lo=np.exp(50*(b[0]-1.96*se[0])),hi=np.exp(50*(b[0]+1.96*se[0])),condF=np.nan))
R=pd.DataFrame(rows); R["instrument_method"]=method; R.to_csv(L+"mvmr_results.tsv",sep="\t",index=False)
pd.set_option("display.width",250)
print(R.drop(columns=["instrument_method"]).to_string(index=False,float_format=lambda x:f"{x:.4g}"))

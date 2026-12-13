
import pandas as pd, numpy as np, subprocess, json, os, sys
from scipy import stats
D="/workspace/lpa-horizon/v4build/data/"; A="/workspace/lpa-horizon/v4build/analysis/"; LD=D+"ld/ldref"
rng=np.random.default_rng(20261213)
COMP={"A":"T","T":"A","C":"G","G":"C"}

def load_exposure():
    e=pd.read_csv(D+"neale_lpa_exposure_filtered.tsv",sep="\t")
    e.columns=["variant","minor_allele","minor_AF","lowconf","n","AC","ytx","beta","se","tstat","pval","variant2","chr","pos","ref","alt","rsid","info"]
    e=e[(e.minor_AF>=0.01)&(e["info"]>=0.8)&(e.pval<5e-8)].copy()
    e["chr"]=e.chr.astype(str)
    e["locus"]=np.where((e.chr=="6")&e.pos.between(157_500_000,164_000_000),"LPA",np.where(e.chr=="19","APOE","chr1"))
    e["ldid"]=e.chr+":"+e.pos.astype(str)
    e["z"]=e.beta/e.se
    return e[["rsid","chr","pos","ref","alt","beta","se","z","pval","minor_AF","n","locus","ldid"]].rename(columns={"beta":"bx","se":"sx"})

def harmonise(e,o):
    # o: rsid, ea, oa, by, sy ; e: alt is effect allele
    m=e.merge(o,on="rsid")
    pal=m.apply(lambda r: COMP.get(r.ref)==r.alt,axis=1)
    m=m[~pal].copy()
    same=(m.ea==m.alt)&(m.oa==m.ref); flip=(m.ea==m.ref)&(m.oa==m.alt)
    sflip=(m.ea.map(COMP)==m.alt)&(m.oa.map(COMP)==m.ref)
    m.loc[flip,"by"]=-m.loc[flip,"by"]
    m=m[same|flip|sflip].copy()
    return m

def clump(m,r2,kb=2000,tag="x"):
    bim=pd.read_csv(LD+".bim",sep="\t",header=None,usecols=[1])[1]
    m=m[m.ldid.isin(set(bim))].copy()
    m["P"]=10**(-np.abs(m.z)/10)   # monotone in |z| (Neale reports p=0 for top hits)
    f=A+f"tmp_{tag}"
    m[["ldid","P"]].rename(columns={"ldid":"SNP"}).to_csv(f+".assoc",sep="\t",index=False)
    subprocess.run(["plink1.9","--bfile",LD,"--clump",f+".assoc","--clump-p1","1","--clump-p2","1","--clump-r2",str(r2),"--clump-kb",str(kb),"--out",f],capture_output=True)
    cl=pd.read_csv(f+".clumped",sep=r"\s+")
    keep=m[m.ldid.isin(set(cl.SNP))].copy()
    for ext in [".assoc",".clumped",".log",".nosex"]:
        if os.path.exists(f+ext): os.remove(f+ext)
    return keep

def ldmat(ids,tag="x"):
    f=A+f"tmp_ld_{tag}"
    pd.Series(ids).to_csv(f+".snps",index=False,header=False)
    subprocess.run(["plink1.9","--bfile",LD,"--extract",f+".snps","--r","square","--keep-allele-order","--out",f],capture_output=True)
    R=np.loadtxt(f+".ld"); bim=pd.read_csv(LD+".bim",sep="\t",header=None)
    order=[i for i in bim[1] if i in set(ids)]
    a1=dict(zip(bim[1],bim[4])); a2=dict(zip(bim[1],bim[5]))
    for ext in [".snps",".ld",".log",".nosex"]:
        if os.path.exists(f+ext): os.remove(f+ext)
    return pd.DataFrame(np.atleast_2d(R),index=order,columns=order), a1, a2

def ivw(bx,by,sy):
    w=1/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2); se_f=1/np.sqrt(np.sum(w*bx**2))
    k=len(bx); res=(by-b*bx)/sy; Q=np.sum(res**2); phi=max(1,Q/(k-1)) if k>1 else 1
    return dict(b=b,se=se_f*np.sqrt(phi),se_fixed=se_f,Q=Q,Q_p=1-stats.chi2.cdf(Q,k-1) if k>1 else np.nan,k=k)

def egger(bx,by,sy):
    s=np.sign(bx); bx2=np.abs(bx); by2=by*s; w=1/sy**2
    X=np.column_stack([np.ones_like(bx2),bx2]); W=np.diag(w)
    XtWX=X.T@W@X; beta=np.linalg.solve(XtWX,X.T@W@by2)
    res=by2-X@beta; k=len(bx); sig2=max(1,np.sum(w*res**2)/(k-2))
    cov=np.linalg.inv(XtWX)*sig2; se=np.sqrt(np.diag(cov))
    t=beta/se; p=2*(1-stats.t.cdf(np.abs(t),k-2))
    return dict(b=beta[1],se=se[1],p=p[1],intercept=beta[0],int_se=se[0],int_p=p[0],k=k)

def wmedian_est(r,w):
    o=np.argsort(r); r=r[o]; w=w[o]/np.sum(w); c=np.cumsum(w)-0.5*w
    j=np.searchsorted(c,0.5)
    if j==0: return r[0]
    if j>=len(r): return r[-1]
    return r[j-1]+(r[j]-r[j-1])*(0.5-c[j-1])/(c[j]-c[j-1])

def wmedian(bx,sx,by,sy,nboot=2000):
    r=by/bx; se_r=sy/np.abs(bx); w=1/se_r**2
    est=wmedian_est(r,w); bs=[]
    for _ in range(nboot):
        bxb=rng.normal(bx,sx); byb=rng.normal(by,sy); rb=byb/bxb; wb=1/(sy/np.abs(bxb))**2
        bs.append(wmedian_est(rb,wb))
    return dict(b=est,se=np.std(bs),k=len(bx))

def gls_ivw(bx,by,sy,R):
    # correlated-instrument IVW (Burgess, Dudbridge, Thompson 2016)
    Om=np.outer(sy,sy)*R; Oi=np.linalg.inv(Om)
    b=(bx@Oi@by)/(bx@Oi@bx); se=np.sqrt(1/(bx@Oi@bx))
    res=by-b*bx; Q=res@Oi@res; k=len(bx); phi=max(1,Q/(k-1))
    return dict(b=b,se=se*np.sqrt(phi),se_fixed=se,Q=Q,k=k)

def summarize(name,d,unit=50):
    b,se=d["b"],d["se"]
    out=dict(method=name,k=d.get("k"),beta_per_nmol=b,se=se,
      OR_per10=np.exp(10*b),OR_per10_lo=np.exp(10*(b-1.96*se)),OR_per10_hi=np.exp(10*(b+1.96*se)),
      OR_per50=np.exp(50*b),OR_per50_lo=np.exp(50*(b-1.96*se)),OR_per50_hi=np.exp(50*(b+1.96*se)),
      OR_per100=np.exp(100*b),OR_per100_lo=np.exp(100*(b-1.96*se)),OR_per100_hi=np.exp(100*(b+1.96*se)),
      p=2*(1-stats.norm.cdf(abs(b/se))))
    for k in ["Q","Q_p","intercept","int_se","int_p"]:
        if k in d: out[k]=d[k]
    return out

def load_outcome(name):
    if name.startswith("FinnGen"):
        ep=name.split("_",1)[1]
        o=pd.read_csv(D+f"finngen_R12_{ep}_matched.tsv",sep="\t")
        o=o.rename(columns={"rsids":"rsid","alt":"ea","ref":"oa","beta":"by","sebeta":"sy"})[["rsid","ea","oa","by","sy"]]
        o=o[~o.rsid.astype(str).str.contains(",")]
        return o
    if name=="Aragam2022_CAD":
        o=pd.read_csv(D+"aragam_lpa_matched.tsv",sep="\t")
        return o
    raise ValueError(name)

def run(outcome):
    e=load_exposure(); o=load_outcome(outcome)
    m=harmonise(e,o)
    res=[]; inst={}
    for label,sub,r2 in [("cisLPA_r2<0.01",m[m.locus=="LPA"],0.01),("cisLPA_r2<0.1",m[m.locus=="LPA"],0.1),("genomewide_r2<0.01",m,0.01)]:
        c=clump(sub,r2,tag=outcome+label.replace("<","lt"))
        inst[label]=c
        bx,sx,by,sy=c.bx.values,c.sx.values,c.by.values,c.sy.values
        if len(c)>=2: res.append(dict(set=label,**summarize("IVW (MRE)",ivw(bx,by,sy))))
        if len(c)>=3: res.append(dict(set=label,**summarize("Weighted median",wmedian(bx,sx,by,sy))))
        if len(c)>=3: res.append(dict(set=label,**summarize("MR-Egger",egger(bx,by,sy))))
    if "genomewide_r2<0.01" in inst:
        c=inst["genomewide_r2<0.01"]; c2=c[c.locus!="APOE"]
        if len(c2)>=2: res.append(dict(set="genomewide_noAPOE_r2<0.01",**summarize("IVW (MRE)",ivw(c2.bx.values,c2.by.values,c2.sy.values))))
    # correlated IVW with LD matrix at r2<0.3 within LPA
    c=clump(m[m.locus=="LPA"],0.2,tag=outcome+"gls"); c=c.reindex(c.z.abs().sort_values(ascending=False).index).head(40)
    R,a1,a2=ldmat(list(c.ldid),tag=outcome)
    c=c.set_index("ldid").loc[R.index]
    # align LD signs to exposure effect allele (alt): plink --keep-allele-order uses A1=ALT? bim col5=A1 (ALT under keep-allele-order)
    sgn=np.array([1 if a1[i]==c.loc[i,"alt"] else (-1 if a2[i]==c.loc[i,"alt"] else np.nan) for i in R.index])
    ok=~np.isnan(sgn); Rm=R.values[np.ix_(ok,ok)]*np.outer(sgn[ok],sgn[ok]); cc=c[ok]
    res.append(dict(set="cisLPA_top40_r2<0.2_LDcorrected",**summarize("Correlated IVW (GLS)",gls_ivw(cc.bx.values,cc.by.values,cc.sy.values,Rm))))
    # single-variant Wald ratios
    for rs in ["rs10455872","rs3798220"]:
        s=m[m.rsid==rs]
        if len(s):
            s=s.iloc[0]; b=s.by/s.bx; se=s.sy/abs(s.bx)
            res.append(dict(set=f"single:{rs}",**summarize("Wald ratio",dict(b=b,se=se,k=1))))
    df=pd.DataFrame(res); df.insert(0,"outcome",outcome)
    for k,v in inst.items():
        v.assign(outcome=outcome,set=k).to_csv(A+f"instruments_{outcome}_{k.replace('<','lt')}.tsv",sep="\t",index=False)
    # F statistics
    fst={k:float(np.mean((v.bx/v.sx)**2)) for k,v in inst.items()}
    return df,fst

if __name__=="__main__":
    outs=sys.argv[1:] or ["FinnGen_I9_CHD"]
    allr=[]; F={}
    for o in outs:
        df,f=run(o); allr.append(df); F[o]=f
    R=pd.concat(allr); R.to_csv(A+"mr_results.tsv",sep="\t",index=False)
    pd.set_option("display.width",250); pd.set_option("display.max_columns",30)
    print(R[["outcome","set","method","k","beta_per_nmol","se","OR_per50","OR_per50_lo","OR_per50_hi","p","Q_p","int_p"]].to_string(index=False,float_format=lambda x:f"{x:.4g}"))
    print("mean F:",json.dumps(F,indent=0))

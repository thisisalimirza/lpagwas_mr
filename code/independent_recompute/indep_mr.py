
# Independent recompute (auditor code; does not import any builder script)
import numpy as np, pandas as pd, subprocess, json, os
from scipy import stats
B="/workspace/lpa-horizon/v4build/"; D=B+"analysis/locked/"
rng=np.random.default_rng(777)
def load(o): return pd.read_csv(D+f"instruments_diag_{o}.tsv",sep="\t")
def ivw(bx,sx,by,sy,w=None):
    w=1/sy**2; k=len(bx); b=np.sum(w*bx*by)/np.sum(w*bx**2); se0=1/np.sqrt(np.sum(w*bx**2))
    Q=np.sum(w*(by-b*bx)**2); phi=max(1,Q/(k-1)); return b,se0*np.sqrt(phi),Q,k
def egger(bx,by,sy):
    s=np.sign(bx); x=bx*s; y=by*s; w=1/sy**2; k=len(x)
    X=np.c_[np.ones(k),x]; W=np.diag(w); XtWX=X.T@W@X; beta=np.linalg.solve(XtWX,X.T@W@y)
    res=y-X@beta; s2=np.sum(w*res**2)/(k-2); cov=np.linalg.inv(XtWX)*max(1,s2)
    se=np.sqrt(np.diag(cov)); return beta,se,s2,k
def wmedian(bx,sx,by,sy,nb=2000):
    def est(bx_,by_,sy_):
        r=by_/bx_; sr=sy_/np.abs(bx_); w=1/sr**2; w=w/w.sum(); o=np.argsort(r); r=r[o]; w=w[o]
        p=np.cumsum(w)-0.5*w; i=np.max(np.where(p<0.5)[0]); return r[i]+(r[i+1]-r[i])*(0.5-p[i])/(p[i+1]-p[i])
    b=est(bx,by,sy); bs=[]
    for _ in range(nb): bs.append(est(rng.normal(bx,sx),rng.normal(by,sy),sy))
    return b,np.std(bs,ddof=1)
def ld_matrix(d):
    ids=d.ldid.tolist(); open("/tmp/ids.txt","w").write("\n".join(ids))
    subprocess.run(["plink1.9","--bfile",B+"data/ld/ldref","--extract","/tmp/ids.txt","--r","square","--keep-allele-order","--out","/tmp/ldaud"],capture_output=True)
    R=np.loadtxt("/tmp/ldaud.ld"); bim=pd.read_csv(B+"data/ld/ldref.bim",sep="\t",header=None,names=["c","id","cm","pos","a1","a2"])
    order=[bim.index[bim.id==i][0] for i in ids]
    # plink writes in bim order; reorder
    sub=bim[bim.id.isin(ids)].reset_index(drop=True); pos={r.id:j for j,r in sub.iterrows()}
    idx=[pos[i] for i in ids]; R=R[np.ix_(idx,idx)]; a1=np.array([sub.loc[pos[i],"a1"] for i in ids])
    sgn=np.where(a1==d.ea.values,1.0,-1.0); R=R*np.outer(sgn,sgn); np.fill_diagonal(R,1); return R
def gls(bx,by,sy,R):
    Om=np.outer(sy,sy)*R; Oi=np.linalg.inv(Om); den=bx@Oi@bx; b=(bx@Oi@by)/den
    res=by-b*bx; Qg=res@Oi@res; k=len(bx); phi=max(1,Qg/(k-1)); return b,np.sqrt(phi/den),Qg
def presso(bx,sx,by,sy,nb=10000):
    k=len(bx); w=1/sy
    def rss(bx_,by_,sy_,ret_res=False):
        res=np.empty(k)
        for i in range(k):
            m=np.arange(k)!=i; ww=1/sy_[m]**2; b=np.sum(ww*bx_[m]*by_[m])/np.sum(ww*bx_[m]**2)
            res[i]=(by_[i]-b*bx_[i])/sy_[i]
        return res
    r=rss(bx,by,sy); obs=np.sum(r**2)
    # expected residual distribution
    sims=np.empty((nb,k)); sr=np.empty(nb)
    for t in range(nb):
        bxs=rng.normal(bx,sx); m=np.ones(k,bool)
        # model-based: by_sim ~ N(b_{-i} * bxs_i, sy)
        bys=np.empty(k)
        for i in range(k): 
            mm=np.arange(k)!=i; ww=1/sy[mm]**2; b=np.sum(ww*bx[mm]*by[mm])/np.sum(ww*bx[mm]**2); bys[i]=rng.normal(b*bxs[i],sy[i])
        rr=rss(bxs,bys,sy); sims[t]=rr**2; sr[t]=rr@rr
    gp=(np.sum(sr>obs)+1)/(nb+1)
    pv=np.array([(np.sum(sims[:,i]>r[i]**2)+1)/(nb+1) for i in range(k)]); pbonf=np.minimum(1,pv*k)
    return gp,pbonf,r
out={}
for o in ["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]:
    d=load(o); bx,sx,by,sy=[d[c].values for c in ["bx","sx","by","sy"]]
    s=np.sign(bx); res={}
    b,se,Q,k=ivw(bx,sx,by,sy); res["k"]=k; res["IVW_b"]=b; res["IVW_se_mre"]=se
    res["IVW_OR50"]=[float(np.exp(50*(b+f*se))) for f in (0,-1.96,1.96)]
    res["Q"]=Q; res["Q_p"]=float(stats.chi2.sf(Q,k-1)); res["I2"]=(Q-(k-1))/Q
    be,sb,s2,_=egger(bx,by,sy); res["egger_int"]=be[0]; res["egger_int_se"]=sb[0]; res["egger_int_p_norm"]=float(2*stats.norm.sf(abs(be[0]/sb[0]))); res["egger_int_p_t"]=float(2*stats.t.sf(abs(be[0]/sb[0]),k-2))
    res["egger_OR50"]=[float(np.exp(50*(be[1]+f*sb[1]))) for f in (0,-1.96,1.96)]; res["egger_resid_s2"]=s2
    wm,wse=wmedian(bx,sx,by,sy); res["WM_OR50"]=[float(np.exp(50*(wm+f*wse))) for f in (0,-1.96,1.96)]
    R=ld_matrix(d); res["maxabs_offdiag_r"]=float(np.max(np.abs(R-np.eye(k)))); bg,sg,Qg=gls(bx,by,sy,R); res["GLS_OR50"]=[float(np.exp(50*(bg+f*sg))) for f in (0,-1.96,1.96)]; res["GLS_Q"]=Qg
    loo=[]
    for i in range(k):
        m=np.arange(k)!=i; bb,ss,_,_=ivw(bx[m],sx[m],by[m],sy[m]); loo.append(np.exp(50*bb))
    res["LOO_OR50_range"]=[float(min(loo)),float(max(loo))]
    gp,pb,r=presso(bx,sx,by,sy,nb=4000); res["PRESSO_global_p"]=float(gp); out_idx=np.where(pb<0.05)[0]; res["PRESSO_outliers"]=d.rsid.values[out_idx].tolist()
    if len(out_idx):
        m=np.ones(k,bool); m[out_idx]=False; bb,ss,_,_=ivw(bx[m],sx[m],by[m],sy[m]); res["PRESSO_corrected_OR50"]=[float(np.exp(50*(bb+f*ss))) for f in (0,-1.96,1.96)]
    out[o]=res
json.dump(out,open("/workspace/lpa-horizon/v4audit/indep_mr.json","w"),indent=1)
print(json.dumps(out,indent=1))

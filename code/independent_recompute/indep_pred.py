
import numpy as np, json, pandas as pd
from scipy import stats
rng=np.random.default_rng(4242); N=1_000_000
M=json.load(open("/workspace/lpa-horizon/v4audit/indep_mr.json"))
bC,sC=M["FinnGen_I9_CHD"]["IVW_b"],M["FinnGen_I9_CHD"]["IVW_se_mre"]; bS,sS=M["FinnGen_I9_STR"]["IVW_b"],M["FinnGen_I9_STR"]["IVW_se_mre"]
def se_ci(lo,hi): return (np.log(hi)-np.log(lo))/(2*1.959964)
SEt=se_ci(0.90,1.15)
comp=dict(MI=227+230,rev=108+104,str=119+113,cvd=124+134)
def W(c): t=sum(c.values()); return {k:v/t for k,v in c.items()}
D=144.1; Dse=(146.9-141.3)/(2*1.959964)
lnctt=np.log(0.78); sctt=se_ci(.76,.80); lng=3.867*np.log(0.855); sg=3.867*se_ci(.818,.893)
def run(bc,sc,bs_,ss,w,rho_fixed=None,bmi=None,bmi_se=None,label=""):
    dC=rng.normal(bc,sc,N); dS=rng.normal(bs_,ss,N); dl=rng.normal(D,Dse,N)
    rho=rng.normal(lnctt,sctt,N)/rng.normal(lng,sg,N) if rho_fixed is None else rho_fixed
    eff=(w["MI"]+w["rev"]+0.5*w["cvd"])*dC+w["str"]*dS
    ln=-(eff*dl*rho); med=np.median(ln); hr=np.exp(med); lo,hi=np.exp(np.percentile(ln,[2.5,97.5]))
    # lifelong
    Lm=np.median(-(eff*dl)); frac_lo=np.log(0.90)/Lm; fe=np.log(1.02)/Lm
    z=(np.log(1.02)-med)/np.sqrt(se_ci(.9,1.15)**2+np.var(ln)); p=2*stats.norm.sf(abs(z)); pw=stats.norm.cdf(abs(med)/SEt-1.959964)+stats.norm.cdf(-abs(med)/SEt-1.959964)
    fe_hi=np.percentile(np.log(1.02)/(-(eff*dl)),97.5) if False else None
    flife=np.log(1.02)/(-(eff*dl)); fhi=np.percentile(flife,97.5); flo=np.percentile(flife,2.5)
    return dict(label=label,HR=hr,lo=lo,hi=hi,p=p,power=pw,frac_bound=frac_lo,fe_hi=fhi,design=np.log(0.805)/Lm)
w=W(comp)
print("w",w)
res=[]
res.append(run(bC,sC,bS,sS,w,label="primary"))
L=M["FinnGen_I9_CHD"]["GLS_OR50"]; Ls=M["FinnGen_I9_STR"]["GLS_OR50"]
def b_se(t): return np.log(t[0])/50,(np.log(t[2])-np.log(t[1]))/(2*1.959964*50)
res.append(run(*b_se(L),*b_se(Ls),w,label="LD-aware (68, CHD+STR GLS)"))
# presso corrected CHD, stroke raw
res.append(run(*b_se(M["FinnGen_I9_CHD"]["PRESSO_corrected_OR50"]),bS,sS,w,label="PRESSO CHD corrected"))
for r_ in res: print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r_.items()})
# first-event bounds
for lab,c in [("cvd excess removed",dict(MI=457,rev=212,str=232,cvd=113)),("MI",dict(MI=312,rev=212,str=232,cvd=258)),("stroke",dict(MI=457,rev=212,str=87,cvd=258))]:
    r_=run(bC,sC,bS,sS,W(c),label=lab); print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r_.items()})
# LOO prediction range (point pred): approximate using medians
lo=[]
dd=pd.read_csv("/workspace/lpa-horizon/v4build/analysis/locked/instruments_diag_FinnGen_I9_CHD.tsv",sep="\t"); ds=pd.read_csv("/workspace/lpa-horizon/v4build/analysis/locked/instruments_diag_FinnGen_I9_STR.tsv",sep="\t")
def iv(d,m):
    bx,by,sy=d.bx.values[m],d.by.values[m],d.sy.values[m]; w_=1/sy**2; return np.sum(w_*bx*by)/np.sum(w_*bx**2)
rho0=np.log(.78)/lng; pr=[];fb=[]
for i in range(68):
    m=np.arange(68)!=i; c=iv(dd,m); s=iv(ds,m); eff=(w["MI"]+w["rev"]+0.5*w["cvd"])*c+w["str"]*s
    pr.append(np.exp(-eff*D*rho0)); fb.append(np.log(0.9)/(-(eff*D)))
print("LOO point pred range",min(pr),max(pr),"frac bound range (point)",min(fb),max(fb))

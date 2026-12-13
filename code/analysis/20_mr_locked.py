
# Locked MR analysis (v1.1). Primary specification fixed; all else labelled sensitivity.
import pandas as pd, numpy as np, json, os
from scipy import stats
A="/workspace/lpa-horizon/v4build/analysis/"; D="/workspace/lpa-horizon/v4build/data/"; L=A+"locked/"
os.makedirs(L,exist_ok=True)
ns={}; exec(open(A+"02_mr.py").read(),ns)
def load_outcome(name):
    if name.startswith("FinnGen"):
        ep=name.split("_",1)[1]
        o=pd.read_csv(D+f"finngen_R12_{ep}_matched2.tsv",sep="\t")
        o=o.rename(columns={"rsids":"rsid","alt":"ea","ref":"oa","beta":"by","sebeta":"sy","af_alt":"eaf_out"})
        o=o[~o.rsid.astype(str).str.contains(",")]
        return o[["rsid","ea","oa","by","sy","eaf_out"]]
    o=pd.read_csv(D+"aragam_lpa_matched.tsv",sep="\t"); return o
ns["load_outcome"]=load_outcome
OUT={"FinnGen_I9_CHD":"Coronary heart disease (FinnGen R12)","FinnGen_I9_STR":"Stroke (FinnGen R12)","FinnGen_I9_MI_STRICT":"Myocardial infarction (FinnGen R12)","Aragam2022_CAD":"Coronary artery disease (Aragam 2022)"}
CASES={"FinnGen_I9_CHD":(56650,443698),"FinnGen_I9_STR":(34110,450023),"FinnGen_I9_MI_STRICT":(31666,416171),"Aragam2022_CAD":(181522,984168)}
allr=[]; F={}; inst={}
for o in OUT:
    df,f=ns["run"](o); allr.append(df); F[o]=f
    inst[o]=pd.read_csv(A+f"instruments_{o}_cisLPA_r2lt0.01.tsv",sep="\t")
MR=pd.concat(allr)
ivw,egger,wmed=ns["ivw"],ns["egger"],ns["wmedian"]; summ=ns["summarize"]
diag=[]; loo_all=[]; extra=[]
for o,c in inst.items():
    c=c.copy(); bx,sx,by,sy=c.bx.values,c.sx.values,c.by.values,c.sy.values; k=len(c)
    full=ivw(bx,by,sy)
    # leave-one-out
    for i in range(k):
        m=np.ones(k,bool); m[i]=False; r=ivw(bx[m],by[m],sy[m])
        loo_all.append(dict(outcome=o,left_out=c.rsid.iloc[i],b=r["b"],se=r["se"],OR50=np.exp(50*r["b"]),lo=np.exp(50*(r["b"]-1.96*r["se"])),hi=np.exp(50*(r["b"]+1.96*r["se"]))))
    # radial / Q-contribution outliers (Bonferroni, as in radial MR)
    ratio=by/bx; w=(bx/sy)**2; q=w*(ratio-full["b"])**2; qp=1-stats.chi2.cdf(q,1)
    out_q=qp<0.05/k
    # Cook's distance from weighted no-intercept regression of by on bx
    W=1/sy**2; h=W*bx**2/np.sum(W*bx**2); e=(by-full["b"]*bx)/sy; s2=np.sum(e**2)/(k-1)
    cook=(e**2/s2)*h/(1-h)**2; out_c=cook>4/k
    # Steiger
    n_exp=c.n.values if "n" in c else 273896
    t=bx/sx; r2x=t**2/(t**2+n_exp-2)
    if "eaf_out" in c and o.startswith("FinnGen"):
        p=c.eaf_out.values
    else:
        p=c.minor_AF.values
    v=by**2*2*p*(1-p); r2y=v/(v+np.pi**2/3)
    steiger_snp=(r2x>r2y).mean()
    zx=np.arctanh(np.sqrt(r2x.sum())); zy=np.arctanh(np.sqrt(r2y.sum()))
    ncas,nctl=CASES[o]; zst=(zx-zy)/np.sqrt(1/(273896-3)+1/(ncas+nctl-3)); pst=1-stats.norm.cdf(zst)
    res_out=ivw(bx[~out_q],by[~out_q],sy[~out_q]); res_cook=ivw(bx[~out_c],by[~out_c],sy[~out_c])
    lo=pd.DataFrame([l for l in loo_all if l["outcome"]==o])
    diag.append(dict(outcome=o,k=k,meanF=float(np.mean(t**2)),minF=float(np.min(t**2)),Q=full["Q"],Q_p=full["Q_p"],I2=max(0,(full["Q"]-(k-1))/full["Q"]),
        n_outlier_Q=int(out_q.sum()),outliers_Q=";".join(c.rsid[out_q]),n_outlier_cook=int(out_c.sum()),outliers_cook=";".join(c.rsid[out_c]),
        LOO_OR50_min=lo.OR50.min(),LOO_OR50_max=lo.OR50.max(),
        steiger_r2x=r2x.sum(),steiger_r2y=r2y.sum(),steiger_frac_correct=steiger_snp,steiger_p=pst))
    extra.append(dict(outcome=o,set="cisLPA_r2<0.01_Q-outliers-removed",**summ("IVW (MRE)",res_out)))
    extra.append(dict(outcome=o,set="cisLPA_r2<0.01_Cook-outliers-removed",**summ("IVW (MRE)",res_cook)))
    c.assign(Q_contrib=q,Q_p=qp,cook=cook,r2x=r2x,r2y=r2y).to_csv(L+f"instruments_diag_{o}.tsv",sep="\t",index=False)
MR=pd.concat([MR,pd.DataFrame(extra)]); MR.to_csv(L+"mr_results_locked.tsv",sep="\t",index=False)
pd.DataFrame(diag).to_csv(L+"mr_diagnostics.tsv",sep="\t",index=False)
pd.DataFrame(loo_all).to_csv(L+"leave_one_out.tsv",sep="\t",index=False)
json.dump(F,open(L+"F_stats.json","w"),indent=1)
pd.set_option("display.width",250); pd.set_option("display.max_columns",30); pd.set_option("display.max_colwidth",40)
print(MR[["outcome","set","method","k","OR_per50","OR_per50_lo","OR_per50_hi","p","Q_p","int_p"]].to_string(index=False,float_format=lambda x:f"{x:.4g}"))
print(pd.DataFrame(diag).drop(columns=["outliers_Q","outliers_cook"]).to_string(index=False,float_format=lambda x:f"{x:.4g}"))

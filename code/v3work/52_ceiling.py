import pandas as pd, numpy as np, json
D="/workspace/lpa-horizon/v4build/data/"; L="/workspace/lpa-horizon/v4build/analysis/locked/"; O="/workspace/lpa-horizon/v4build/v3work/locked/"
ir=pd.read_csv(D+"neale_30790_irnt_LPA_region.tsv",sep="	")
ir["pos"]=ir.variant.str.split(":").str[1].astype(int); ir["chr"]=ir.variant.str.split(":").str[0]
ir["vref"]=ir.variant.str.split(":").str[2]; ir["valt"]=ir.variant.str.split(":").str[3]   # Neale effect sizes are per alternate allele
def ivw(bx,by,sy):
    w=1/sy**2; b=np.sum(w*bx*by)/np.sum(w*bx**2); se=np.sqrt(1/np.sum(w*bx**2)); Q=np.sum(w*(by-b*bx)**2); k=len(bx)
    return float(b),float(se*np.sqrt(max(1,Q/(k-1)))),k
NMOL_PER_MGDL=235.6/108.4   # HORIZON Table 1 pelacarsen-arm baseline medians (nmol/L / mg/dL)
out={}
for o in ["FinnGen_I9_CHD","FinnGen_I9_STR"]:
    ins=pd.read_csv(L+f"instruments_diag_{o}.tsv",sep="	")
    m=ins.merge(ir[["pos","vref","valt","beta","se"]],on="pos",how="left")
    m["bx_ir"]=[np.nan if pd.isna(b) else (b if (vr==rf and va==a) else -b if (vr==a and va==rf) else np.nan) for b,vr,va,a,rf in zip(m.beta,m.vref,m.valt,m.alt,m.ref)]
    ok=m.dropna(subset=["bx_ir"])
    slope=float(np.sum(ok.bx*ok.bx_ir/ok.sx**2)/np.sum(ok.bx_ir**2/ok.sx**2))
    r={}
    r["raw_all"]=ivw(ins.bx.values,ins.by.values,ins.sy.values)
    r["raw_same_variants_as_irnt"]=ivw(ok.bx.values,ok.by.values,ok.sy.values)
    r["irnt_exposure_rescaled_to_nmol"]=ivw(ok.bx_ir.values*slope,ok.by.values,ok.sy.values)
    r["n_irnt_matched"]=len(ok); r["slope_nmol_per_irnt_sd"]=slope
    for thr in [20,10]:
        s=ins[ins.bx.abs()<thr]; r[f"raw_variants_abs_bx_below_{thr}"]=ivw(s.bx.values,s.by.values,s.sy.values)
    s=ins[ins.rsid=="rs10455872"].iloc[0]; b=s.by/s.bx; se=np.sqrt(s.sy**2/s.bx**2+s.by**2*s.sx**2/s.bx**4); r["wald_rs10455872"]=(float(b),float(se),1)
    out[o]=r
out["Burgess2018_published_coronary_per_nmol"]=[float(-np.log(0.942)/(10*NMOL_PER_MGDL)), float(((np.log(0.951)-np.log(0.933))/3.92)/(10*NMOL_PER_MGDL))]
json.dump(out,open(O+"ceiling_sensitivity_MR.json","w"),indent=1)
print(json.dumps(out,indent=1))

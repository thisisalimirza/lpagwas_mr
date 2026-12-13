
import pandas as pd, numpy as np, subprocess, os
D="/workspace/lpa-horizon/v4build/data/"
g=pd.read_csv(D+"neale_lpa_apob_ldl_gwsig.tsv",sep="\t",dtype={"chr":str})
for c in ["p_lpa","p_apob","p_ldl"]: g[c]=pd.to_numeric(g[c],errors="coerce")
g["z_apob"]=g.b_apob/g.se_apob; g["z_ldl"]=g.b_ldl/g.se_ldl; g["z_lpa"]=g.b_lpa/g.se_lpa
def dist_prune(df,zcol,win=250_000):
    df=df.reindex(df[zcol].abs().sort_values(ascending=False).index); keep=[]
    taken={}
    for i,r in df.iterrows():
        L=taken.setdefault(r.chr,[])
        if all(abs(r.pos-p)>win for p in L): keep.append(i); L.append(r.pos)
    return df.loc[keep]
cand=set()
for p,z in [("p_apob","z_apob"),("p_ldl","z_ldl")]:
    s=g[g[p]<5e-8]; s=s[~((s.chr=="6")&s.pos.between(157_500_000,164_000_000))]  # LPA locus handled separately
    pr=dist_prune(s,z); print(p,"GW-sig",len(s),"distance-pruned leads",len(pr)); cand|=set(pr.index)
# also include all variants within 50kb of those leads? keep leads only (+LPA cis instruments added later)
c=g.loc[sorted(cand)]
c.to_csv(D+"mvmr_candidate_leads.tsv",sep="\t",index=False)
# sites file for 1000G remote fetch
c[["chr","pos"]].sort_values(["chr","pos"]).to_csv(D+"ld/mvmr_sites.tsv",sep="\t",header=False,index=False)
print("candidates",len(c), c.chr.value_counts().sort_index().to_dict())

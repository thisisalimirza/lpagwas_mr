# v4: instrument selection and harmonization flow, counted step by step for each FinnGen outcome
import pandas as pd, numpy as np, json
B="/workspace/lpa-horizon/v4build/"; A=B+"analysis/"
g={"__name__":"mrlib"}; exec(open(A+"02_mr.py").read(),g)
D=g["D"]
raw=pd.read_csv(D+"neale_lpa_exposure_filtered.tsv",sep="\t"); raw.columns=["variant","minor_allele","minor_AF","lowconf","n","AC","ytx","beta","se","tstat","pval","variant2","chr","pos","ref","alt","rsid","info"]
raw["chr"]=raw.chr.astype(str)
flow={"exposure_rows_extracted":len(raw),"exposure_n":int(raw.n.max())}
s1=raw[raw.pval<5e-8]; flow["P<5e-8"]=len(s1)
s2=s1[s1.minor_AF>=0.01]; flow["MAF>=0.01"]=len(s2)
s3=s2[s2["info"]>=0.8]; flow["INFO>=0.8"]=len(s3)
s4=s3[(s3.chr=="6")&s3.pos.between(157_500_000,164_000_000)]; flow["LPA_region"]=len(s4)
e=g["load_exposure"](); eL=e[e.locus=="LPA"]; assert len(eL)==len(s4)
bim=set(pd.read_csv(g["LD"]+".bim",sep="\t",header=None,usecols=[1])[1])
def load_outcome2(name):
    ep=name.split("_",1)[1]
    o=pd.read_csv(D+f"finngen_R12_{ep}_matched2.tsv",sep="\t")
    o=o.rename(columns={"rsids":"rsid","alt":"ea","ref":"oa","beta":"by","sebeta":"sy"})[["rsid","ea","oa","by","sy"]]
    return o[~o.rsid.astype(str).str.contains(",")]
FL={}
for oc in ["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]:
    o=load_outcome2(oc); f=dict(flow)
    m0=eL.merge(o,on="rsid"); f["matched_by_rsID"]=len(m0)
    pal=m0.apply(lambda r: g["COMP"].get(r.ref)==r.alt,axis=1); f["palindromic_removed"]=int(pal.sum())
    m=g["harmonise"](eL,o); f["after_allele_alignment"]=len(m); f["allele_mismatch_removed"]=int(len(m0)-pal.sum()-len(m))
    f["in_LD_reference"]=int(m.ldid.isin(bim).sum())
    inst=pd.read_csv(A+f"instruments_{oc}_cisLPA_r2lt0.01.tsv",sep="\t"); f["clumped_r2<0.01_2Mb"]=len(inst)
    FL[oc]=f
json.dump(FL,open(B+"v3work/out/v4_instrument_flow.json","w"),indent=1)
print(json.dumps(FL,indent=1))

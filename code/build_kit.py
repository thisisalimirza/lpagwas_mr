# Build the run_on_mac kit (and later copied into the package). Run on the box.
import os, shutil, glob, gzip, csv, hashlib
B="/workspace/lpa-horizon/v4build/"; K=B+"kit/run_on_mac/"
shutil.rmtree(B+"kit",ignore_errors=True); os.makedirs(K+"code/analysis"); os.makedirs(K+"code/v3work"); os.makedirs(K+"data/ld"); os.makedirs(K+"expected")
AN=["02_mr.py","10_prepare_mvmr.py","20_mr_locked.py","21_mvmr.py","22_translate_locked.py"]
VW=["50_v3_analyses.py","51_v3_new.py","52_ceiling.py","53_more.py","54_ldl_rho.py","60_v3_extras.py","61_v4_mr_endpoint.py","62_v4_instrument_flow.py","63_v5_covariance.py","93_ledger_v4.py"]
def port(src,dst):
    s=open(src).read().replace("/workspace/lpa-horizon/v4build/","__ROOT__/")
    assert "/workspace/" not in s, src
    open(dst,"w").write(s)
for f in AN: port(B+"analysis/"+f,K+"code/analysis/"+f)
for f in VW: port(B+"v3work/"+f,K+"code/v3work/"+f)
# derived extracts (row subsets of public summary statistics)
EXTRACTS=["neale_lpa_exposure_filtered.tsv","neale_30790_irnt_LPA_region.tsv","neale_lpa_apob_ldl_gwsig.tsv","neale_ldl_gwsig_extract.tsv","finngen_R12_I9_CHD_ldl_gwsig_rsid.tsv",
 "finngen_R12_I9_CHD_matched.tsv","finngen_R12_I9_CHD_matched2.tsv","finngen_R12_I9_STR_matched2.tsv","finngen_R12_I9_MI_STRICT_matched.tsv","finngen_R12_I9_MI_STRICT_matched2.tsv","aragam_lpa_matched.tsv","mvmr_candidate_leads.tsv"]
for f in EXTRACTS:
    with open(B+"data/"+f,"rb") as a, gzip.open(K+"data/"+f+".gz","wb") as z: shutil.copyfileobj(a,z)
for f in ["ldref","ldlref","mvref"]:
    for e in [".bed",".bim",".fam"]: shutil.copy2(B+"data/ld/"+f+e,K+"data/ld/")
shutil.copy2(B+"data/ld/mvmr_sites.tsv",K+"data/ld/")
# ischemic stroke files: keep the header and every row whose rsID is an Lp(a) exposure variant (same order as the original file)
ex=set(); 
for line in open(B+"data/neale_lpa_exposure_filtered.tsv"):
    p=line.rstrip("\n").split("\t"); ex.add(p[16])
for fn,col in [("gigastroke_IS_EUR_GCST90104540.h.tsv.gz","rsid"),("megastroke_AIS_EUR_GCST006908.h.tsv.gz","hm_rsid")]:
    with gzip.open(B+"data/"+fn,"rt") as a, gzip.open(K+"data/"+fn,"wt") as z:
        h=a.readline(); z.write(h); i=h.rstrip("\n").split("\t").index(col); n=0
        for line in a:
            if line.rstrip("\n").split("\t")[i] in ex: z.write(line); n+=1
    print(fn,"rows kept",n)
shutil.copy2(B+"v3work/locked/chd_stroke_error_correlation.json",K+"data/chd_stroke_error_correlation.json")
shutil.copy2(B+"v3/numbers_ledger.csv",K+"expected/numbers_ledger.csv")
# checksums of the uncompressed extracts
with open(K+"data/SHA256SUMS.txt","w") as o:
    for f in EXTRACTS: o.write(hashlib.sha256(open(B+"data/"+f,"rb").read()).hexdigest()+"  "+f+"\n")
print("ok")

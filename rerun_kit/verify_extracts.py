# Optional provenance check (bash run_all.sh --check-downloads): download the raw public summary statistics into data_raw/
# (about 5 GB; skipped for files already present) and confirm that every row of each bundled extract matches the raw file.
import sys, os, gzip, subprocess, math
K,W=sys.argv[1],sys.argv[2]; R=os.path.join(K,"data_raw"); os.makedirs(R,exist_ok=True)
NB="https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/"
FG="https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
EB="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
RAW={"neale_30790_raw.tsv.bgz":NB+"additive-tsvs/30790_raw.gwas.imputed_v3.both_sexes.varorder.tsv.bgz",
 "neale_30790_irnt.tsv.bgz":NB+"additive-tsvs/30790_irnt.gwas.imputed_v3.both_sexes.varorder.tsv.bgz",
 "neale_30640_apob_raw.tsv.bgz":NB+"additive-tsvs/30640_raw.gwas.imputed_v3.both_sexes.varorder.tsv.bgz",
 "neale_30780_ldl_raw.tsv.bgz":NB+"additive-tsvs/30780_raw.gwas.imputed_v3.both_sexes.varorder.tsv.bgz",
 "neale_variants.tsv.bgz":NB+"annotations/variants.tsv.bgz",
 "finngen_R12_I9_CHD.gz":FG+"finngen_R12_I9_CHD.gz","finngen_R12_I9_STR.gz":FG+"finngen_R12_I9_STR.gz","finngen_R12_I9_MI_STRICT.gz":FG+"finngen_R12_I9_MI_STRICT.gz",
 "gigastroke_IS_EUR_GCST90104540.h.tsv.gz":EB+"GCST90104001-GCST90105000/GCST90104540/harmonised/GCST90104540.h.tsv.gz",
 "megastroke_AIS_EUR_GCST006908.h.tsv.gz":EB+"GCST006001-GCST007000/GCST006908/harmonised/29531354-GCST006908-HP_0002140.h.tsv.gz"}
for f,u in RAW.items():
    p=os.path.join(R,f)
    if not os.path.exists(p) or os.path.getsize(p)==0:
        print("downloading",f); r=subprocess.run(["curl","-sSL","--retry","3","-o",p+".part",u])
        if r.returncode: print("FAIL download",u); sys.exit(1)
        os.replace(p+".part",p)
def rows(fn):
    with gzip.open(os.path.join(R,fn),"rt") as h:
        hdr=h.readline().rstrip("\n").split("\t"); yield hdr
        for line in h: yield line.rstrip("\n").split("\t")
def rd(fn):
    with open(os.path.join(W,"data",fn)) as h:
        hdr=h.readline().rstrip("\n").split("\t"); return hdr,[l.rstrip("\n").split("\t") for l in h]
def same(a,b):
    if a==b: return True
    try: x,y=float(a),float(b); return math.isclose(x,y,rel_tol=1e-5,abs_tol=1e-12)
    except: return str(a).lower()==str(b).lower()
fails=0
def report(name,n,bad):
    global fails; fails+=bad; print(("PASS " if not bad else "FAIL ")+name+": %d rows checked, %d mismatches"%(n,bad))
def lookup(fn,keyf,keys):
    it=rows(fn); hdr=next(it); out={}
    for r in it:
        k=keyf(r)
        if k in keys: out[k]=r
    return hdr,out
# 1 Neale exposure extract: summary statistics (first 11 columns) and variant annotation
h,E=rd("neale_lpa_exposure_filtered.tsv"); keys={r[0] for r in E}
_,S=lookup("neale_30790_raw.tsv.bgz",lambda r:r[0],keys); hv,V=lookup("neale_variants.tsv.bgz",lambda r:r[0],keys)
iv=[hv.index(c) for c in ["variant","chr","pos","ref","alt","rsid","info"]]
bad=sum(1 for r in E if r[0] not in S or not all(same(a,b) for a,b in zip(r[:11],S[r[0]][:11])) or r[0] not in V or not all(same(r[11+j],V[r[0]][i]) for j,i in enumerate(iv)))
report("neale_lpa_exposure_filtered.tsv",len(E),bad)
# 2 inverse-rank normalized Lp(a), LPA region
h,E=rd("neale_30790_irnt_LPA_region.tsv"); _,S=lookup("neale_30790_irnt.tsv.bgz",lambda r:r[0],{r[0] for r in E})
report("neale_30790_irnt_LPA_region.tsv",len(E),sum(1 for r in E if r[0] not in S or not all(same(a,b) for a,b in zip(r,S[r[0]]))))
# 3 combined Lp(a)/apoB/LDL extracts
for fn in ["neale_lpa_apob_ldl_gwsig.tsv","neale_ldl_gwsig_extract.tsv"]:
    h,E=rd(fn); keys={r[0] for r in E}; bad=0
    for raw,tag in [("neale_30790_raw.tsv.bgz","lpa"),("neale_30640_apob_raw.tsv.bgz","apob"),("neale_30780_ldl_raw.tsv.bgz","ldl")]:
        hr,S=lookup(raw,lambda r:r[0],keys); ib,ise,ip=hr.index("beta"),hr.index("se"),hr.index("pval")
        cb,cs,cp=h.index("b_"+tag),h.index("se_"+tag),h.index("p_"+tag)
        bad+=sum(1 for r in E if r[0] not in S or not (same(r[cb],S[r[0]][ib]) and same(r[cs],S[r[0]][ise]) and same(r[cp],S[r[0]][ip])))
    report(fn,len(E),bad)
# 4 FinnGen extracts: whole rows identical to the release files
for fn,raw in [("finngen_R12_I9_CHD_matched2.tsv","finngen_R12_I9_CHD.gz"),("finngen_R12_I9_STR_matched2.tsv","finngen_R12_I9_STR.gz"),("finngen_R12_I9_MI_STRICT_matched2.tsv","finngen_R12_I9_MI_STRICT.gz"),
               ("finngen_R12_I9_CHD_matched.tsv","finngen_R12_I9_CHD.gz"),("finngen_R12_I9_MI_STRICT_matched.tsv","finngen_R12_I9_MI_STRICT.gz"),("finngen_R12_I9_CHD_ldl_gwsig_rsid.tsv","finngen_R12_I9_CHD.gz")]:
    h,E=rd(fn); kf=lambda r:(r[0],r[1],r[2],r[3]); _,S=lookup(raw,kf,{kf(r) for r in E})
    report(fn,len(E),sum(1 for r in E if kf(r) not in S or S[kf(r)]!=r))
# 5 ischemic stroke files: every kept row present verbatim in the GWAS Catalog file
for fn in ["gigastroke_IS_EUR_GCST90104540.h.tsv.gz","megastroke_AIS_EUR_GCST006908.h.tsv.gz"]:
    with gzip.open(os.path.join(W,"data",fn),"rt") as h: kept=h.read().splitlines()
    want=set(kept[1:]); seen=set(); hdr=None
    with gzip.open(os.path.join(R,fn),"rt") as h:
        hdr=h.readline().rstrip("\n")
        for line in h:
            l=line.rstrip("\n")
            if l in want: seen.add(l)
    report(fn,len(want),len(want-seen)+(0 if hdr==kept[0] else 1))
print("Not checked against raw files: aragam_lpa_matched.tsv (sensitivity analysis; harmonised subset of GWAS Catalog GCST90132314) and mvmr_candidate_leads.tsv (rebuilt by the pipeline).")
print("PROVENANCE: PASS" if not fails else "PROVENANCE: FAIL"); sys.exit(1 if fails else 0)

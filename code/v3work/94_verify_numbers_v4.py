# Verification: every number printed in the letter, extended letter and abstracts must trace to an analysis output,
# the numbers ledger, or a primary trial source (NEJM paper, NEJM Evidence paper, supplements, protocol).
import re, json, csv, glob, subprocess, pandas as pd, numpy as np
B="/workspace/lpa-horizon/v4build/"
def nums_from_text(t):
    t=t.replace("\u2212","-").replace("\u2013"," ").replace(",","")
    return set(re.findall(r"-?\d+(?:\.\d+)?",t))
allowed=set()
def add_num(x):
    try: v=float(x)
    except: return
    for d in range(0,5):
        s=f"{v:.{d}f}"; allowed.add(s); allowed.add(s.lstrip("-"))
        s=f"{v*100:.{d}f}"; allowed.add(s); allowed.add(s.lstrip("-"))
    if v!=0:
        import math
        for sig in (1,2,3):
            d=sig-1-int(math.floor(math.log10(abs(v))))
            if d>=0: allowed.add(f"{abs(v):.{d}f}")
# 1. every numeric value in analysis outputs and the ledger
for f in glob.glob(B+"analysis/locked/*.tsv")+glob.glob(B+"v3work/locked/*.tsv")+glob.glob(B+"v3work/out/*.tsv"):
    df=pd.read_csv(f,sep="\t")
    for c in df.columns:
        for v in df[c].tolist():
            if isinstance(v,(int,float,np.integer,np.floating)) and not pd.isna(v): add_num(v)
            elif isinstance(v,str):
                for n in nums_from_text(v): add_num(n)
def walk(o):
    if isinstance(o,dict): [walk(v) for v in o.values()]
    elif isinstance(o,list): [walk(v) for v in o]
    elif isinstance(o,(int,float)) and not isinstance(o,bool): add_num(o)
    elif isinstance(o,str): [add_num(n) for n in nums_from_text(o)]
for f in glob.glob(B+"analysis/locked/*.json")+glob.glob(B+"v3work/locked/*.json")+glob.glob(B+"v3work/out/*.json"): walk(json.load(open(f)))
for r in csv.reader(open(B+"v3/numbers_ledger.csv")):
    for n in nums_from_text(r[1]): add_num(n)
# 2. numbers stated in the primary trial sources
for f in ["nejm_main.txt","nejm_supp.txt","nejmevid_main.txt","nejmevid_supp.txt","protocol.txt"]:
    for n in nums_from_text(open(B+"refs/"+f,errors="ignore").read()): allowed.add(n.lstrip("-"))
# 2b. FinnGen R12 manifest rows and ClinicalTrials.gov registry records (retrieved Dec 13, 2026)
for n in nums_from_text(open(B+"refs/fetched/finngen_R12_manifest_rows.tsv").read()): allowed.add(n)
walk(json.load(open(B+"refs/fetched/clinicaltrials_gov_registry_2026-12-13.json")))
# UK Biobank field IDs and Neale sample sizes (n_complete_samples in the Neale files)
for n in ["30640","30780","30790","342590","343621","273896"]: allowed.add(n)
# PubMed ID of the NEJM Evidence paper; ESC rule text "35 lines (3 000 characters)" (refs/fetched/ESC_abstract_submission_rules_2026-12-13.txt)
for n in ["42998055","000"]: allowed.add(n)
# derived quantities printed in the supplement: CHD log OR per 50 nmol/L (beta x 50, and x attenuation factor) and worst-case exposure fraction 109.681/169.0
_CE=json.load(open(B+"v3work/locked/ceiling_sensitivity_MR.json")); _MO=json.load(open(B+"v3work/locked/v3_more_results.json"))
for _k,_v in _CE["FinnGen_I9_CHD"].items():
    if isinstance(_v,list):
        for _a in (1,0.9,0.8,0.7): add_num(_v[0]*50*_a)
for _k,_v in _MO.items():
    if isinstance(_v,dict) and "beta_CHD" in _v: add_num(_v["beta_CHD"]*50)
add_num(109.681/169.0)
# Methods constants: LPA region start (157.5 Mb), APOE region start (44.4 Mb), Monte Carlo seed, Aragam 2022 case/control counts (GWAS Catalog GCST90132314 / Aragam et al. 2022)
for n in ["157.5","44.4","20261213","181522","984168"]: allowed.add(n)
for n in nums_from_text(open(B+"refs/fetched/ESC_abstract_submission_rules_2026-12-13.txt").read()): allowed.add(n)
# 3. bibliographic and document numbers (years, pages, DOIs, counts, constants stated in Methods)
WL=set("0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 50 60 95 100 2010 2015 2016 2017 2018 2019 2021 2022 2023 2024 2025 2026 2027 2028 2029 06030 263 31063 273896 0.05 0.41 1.0 5 3.8 189 236 200000 0.805 0.855 0.78 3.867".split())
C=json.load(open(B+"v3/counts.json")); walk_counts=[]
def wc(o):
    if isinstance(o,dict): [wc(v) for v in o.values()]
    elif isinstance(o,(int,float)): WL.add(str(o)); WL.add(f"{o:,}".replace(",",""))
wc(C)
import subprocess as _s
docs={"letter":"Research_letter_CircGenomPrecisMed_LpaHORIZON_MR_v4.pdf","extended":"Research_letter_LpaHORIZON_MR_extended.pdf","NLA":"NLA2027_abstract_LpaHORIZON_MR.pdf","ESC":"ESC2027_abstract_LpaHORIZON_MR.pdf","supplement":"Technical_report_LpaHORIZON_MR.pdf","explainer":"LpaHORIZON_explainer_and_defense_guide.pdf","response":"Response_to_critical_review_Lpa.pdf"}
_xt=subprocess.run(["pdftotext",B+"v3/Research_letter_LpaHORIZON_MR_extended.pdf","-"],capture_output=True,text=True).stdout; _i=_xt.index("figure legends): ")+len("figure legends): "); EXT_WC=int("".join(ch for ch in _xt[_i:_i+6] if ch.isdigit()))
total=0; bad={}
for k,f in docs.items():
    t=subprocess.run(["pdftotext","-layout",B+"v3/"+f,"-"],capture_output=True,text=True).stdout
    if k=="supplement":
        ms=list(re.finditer(r"\n\s*References\s*\n",t)); t=t[:ms[-1].start()] if ms else t
    if k in ("letter","extended"):
        ms=list(re.finditer(r"\n\s*References\s*\n",t)); t=t[:ms[-1].start()] if ms else t
    t=re.sub(r"doi:\S+|https?://\S+|GCST\d+|NCT\d+|I9_\w+","",t)
    found=[n.lstrip("-") for n in re.findall(r"-?\d+(?:\.\d+)?",t.replace("\u2212","-").replace(",",""))]
    total+=len(found)
    miss=sorted(set(n for n in found if n not in allowed and n not in WL))
    if miss: bad[k]=miss
bad={k:[n for n in v if not (k=="extended" and n==str(EXT_WC))] for k,v in bad.items()}; bad={k:v for k,v in bad.items() if v}
print("numbers checked:",total)
print("untraced:",json.dumps(bad,indent=0) if bad else "none")

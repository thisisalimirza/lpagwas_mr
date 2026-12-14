
exec(open("/workspace/lpa-horizon/v4build/analysis/docs_common.py").read())
import datetime, zipfile, shutil
V3="/workspace/lpa-horizon/v4build/v3/"; FIG=V3+"figures/"; X="/workspace/lpa-horizon/v4build/v3work/out/"; VW="/workspace/lpa-horizon/v4build/v3work/locked/"
EX=json.load(open(X+"v3_extras.json")); NEW=json.load(open(X+"v3_new_results.json")); MORE=json.load(open(VW+"v3_more_results.json"))
CEIL=json.load(open(VW+"ceiling_sensitivity_MR.json"))
HS=pd.read_csv(X+"sensitivity_all_with_holm.tsv",sep="\t"); DES=pd.read_csv(X+"design_tests.tsv",sep="\t")
NF=pd.read_csv(X+"fraction_bounds_new_specs.tsv",sep="\t")
LDL=pd.read_csv(VW+"ldl_rho_own.tsv",sep="\t"); LDLP=pd.read_csv(VW+"ldl_rho_own_predictions.tsv",sep="\t")
S90=NEW["subpop90"]; ISM=NEW["ischemic_stroke_MR"]
GS=ISM["GIGASTROKE 2022 ischemic stroke, European (GCST90104540)"]; MS=ISM["MEGASTROKE 2018 ischemic stroke, European (GCST006908)"]
def sg(x,d=2): return f"{x:.{d}f}".replace("-","−")
def p3(p): return _p2(p)
def pp(p): return _pP(p)
def h3(d): return f"{d['pred_HR']:.3f} ({d['lo']:.3f}–{d['hi']:.3f})" if (d['hi']-d['lo'])<0.01 else f"{d['pred_HR']:.2f} ({d['lo']:.2f}–{d['hi']:.2f})"
def set_props(path):
    import docx
    d=docx.Document(path); cp=d.core_properties
    cp.author="Ali Mirza"; cp.last_modified_by="Ali Mirza"; cp.title=cp.title or ""
    now=datetime.datetime(2026,12,14,16,0,0); cp.created=now; cp.modified=now; cp.revision=1
    cp.comments=""; d.save(path)
def to_pdf(path):
    subprocess.run(["soffice","--headless","--convert-to","pdf","--outdir",os.path.dirname(path),path],capture_output=True,timeout=180)
import subprocess
AI_STATEMENT=("Use of artificial intelligence: An AI assistant (Claude Opus 5.5) was used to write and run the analysis code, check the statistics and draft the text. "
 "The author reviewed the code, outputs and text and takes full responsibility for the content. The AI assistant does not meet authorship criteria and is not an author.")
TITLE="Share of the Lifelong Genetic Effect of Lipoprotein(a) Compatible With the Lp(a)HORIZON Pelacarsen Trial Result: A Mendelian Randomization Analysis"
P_DES=float(DES.iloc[0].p_vs_design); P_DES90=float(DES.iloc[1].p_vs_design)
DFRAC=EX["design_fraction_primary"]
FB_LO,FB_HI=EX["fraction_bound_range"]; DFR_LO,DFR_HI=EX["design_fraction_range"]; FE_LO,FE_HI=EX["fraction_est_hi_range"]
OWNR=LDL[(LDL.primary)&(LDL.trial_anchor.str.contains("vascular"))].iloc[0]
OWNP=LDLP[(LDLP.primary)&(LDLP.trial_anchor.str.contains("vascular"))].iloc[0]

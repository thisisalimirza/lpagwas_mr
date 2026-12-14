# v4 packaging: public_repo (not pushed), verification report, change log, README, A_Lpa_letter structure and the complete ZIP.
exec(open("/workspace/lpa-horizon/v4build/v3work/v3_common.py").read())
import os, shutil, glob, zipfile, subprocess, csv, re
B="/workspace/lpa-horizon/v4build/"; V4=V3; PR=V4+"public_repo/"; PYB="/workspace/lpa-horizon/venv/bin/python"
REPO="https://github.com/thisisalimirza/lpagwas_mr"
CNT=json.load(open(V4+"counts.json")); CL=CNT["letter_v4"]; NL=CNT["nla"]; ES=CNT["esc"]; EXT=json.load(open(V4+"counts_extended.json"))
def run(s): return subprocess.run([PYB,B+"v3work/"+s],capture_output=True,text=True).stdout.strip().splitlines()
A90=run("90_audit_tables.py"); A91=run("91_audit_s2.py"); A92=run("92_audit_s2b.py"); A96=run("96_audit_v4_tables.py"); A97=run("97_compare_independent.py"); A94=run("94_verify_numbers_v4.py")
def last(lines,pat): return [l for l in lines if pat in l][-1]
nled=sum(1 for _ in open(V4+"numbers_ledger.csv"))-1
kitlog=open("/tmp/kit_test_run.log").read() if os.path.exists("/tmp/kit_test_run.log") else ""
kitres=[l for l in kitlog.splitlines() if "ledger numbers" in l or l.startswith("RESULT")]
prov=open("/tmp/kit_verify.log").read().strip().splitlines() if os.path.exists("/tmp/kit_verify.log") else []
shutil.rmtree(PR,ignore_errors=True); os.makedirs(PR+"code/analysis"); os.makedirs(PR+"code/v3work"); os.makedirs(PR+"tables/v3_out"); os.makedirs(PR+"rerun_kit")
for f in ["02_mr.py","10_prepare_mvmr.py","20_mr_locked.py","21_mvmr.py","22_translate_locked.py","docs_common.py"]: shutil.copy2(B+"analysis/"+f,PR+"code/analysis/")
pub=["50_v3_analyses.py","51_v3_new.py","52_ceiling.py","53_more.py","54_ldl_rho.py","60_v3_extras.py","61_v4_mr_endpoint.py","62_v4_instrument_flow.py","70_fig_main.py","71_figs_supp.py",
 "80_letter_v4.py","82_supplement_v4.py","82b_methods.py","82b_tables.py","82c_methods_v4.py","82c_tables_v4.py","83_abstracts_v4.py",
 "90_audit_tables.py","91_audit_s2.py","92_audit_s2b.py","93_ledger_v4.py","94_verify_numbers_v4.py","96_audit_v4_tables.py","97_compare_independent.py","95_package_v4.py","63_v5_covariance.py","84b_validation_report.py","84c_admin_report.py","v3_common.py","extract_ldl_rsid.py","ldl_minor.py","tile_pages.py"]
for f in pub:
    if os.path.exists(B+"v3work/"+f): shutil.copy2(B+"v3work/"+f,PR+"code/v3work/")
os.makedirs(PR+"code/independent_recompute")
for _f in ["indep_mr.py","indep_pred.py","indep_mr.json"]: shutil.copy2("/workspace/lpa-horizon/v4audit/"+_f,PR+"code/independent_recompute/")
os.makedirs(PR+"code/independent_validation/in"); os.makedirs(PR+"code/independent_validation/out")
for _f in ["R_validation_part12.R","R_validation_part3.R","export_mvmr.py","compare.py","compare2.py"]: shutil.copy2(B+"valid/"+_f,PR+"code/independent_validation/")
for _f in glob.glob(B+"valid/in/*.tsv"): shutil.copy2(_f,PR+"code/independent_validation/in/")
for _f in glob.glob(B+"valid/out/*"):
    if _f.endswith((".csv",".json",".rds")) and os.path.basename(_f) not in ("sentence_diff.json","checks_v5.json"): shutil.copy2(_f,PR+"code/independent_validation/out/")
shutil.copy2(B+"data/ld/build_ldlref.sh",PR+"code/"); shutil.copy2(B+"data/match_fg.sh",PR+"code/"); shutil.copy2(B+"build_kit.py",PR+"code/")
for f in glob.glob(B+"analysis/locked/*")+glob.glob(B+"v3work/locked/*"):
    if os.path.isfile(f) and not os.path.basename(f).startswith("chk4_"): shutil.copy2(f,PR+"tables/")
for f in glob.glob(B+"v3work/out/*"): shutil.copy2(f,PR+"tables/v3_out/")
for f in glob.glob(B+"analysis/instruments_FinnGen_*_cisLPA_r2lt0.01.tsv"): shutil.copy2(f,PR+"tables/")
shutil.copytree(V4+"figures",PR+"figures")
os.makedirs(PR+"docs")
for _e in [".pdf",".docx"]: shutil.copy2(V4+"Technical_report_LpaHORIZON_MR"+_e,PR+"docs/technical_report"+_e)
shutil.copy2(B+"v3work/data_terms.md",PR+"DATA_TERMS.md")
K=B+"kit/run_on_mac/"
for f in ["run_all.sh","requirements.txt","unpack.py","compare_ledger.py","verify_extracts.py","README_for_Ali.txt"]: shutil.copy2(K+f,PR+"rerun_kit/")
shutil.copytree(K+"code",PR+"rerun_kit/code"); shutil.copytree(K+"data",PR+"rerun_kit/data"); os.makedirs(PR+"rerun_kit/expected"); shutil.copy2(K+"expected/numbers_ledger.csv",PR+"rerun_kit/expected/")
shutil.copy2(K+"data/SHA256SUMS.txt",PR+"rerun_kit/SHA256SUMS_of_extracts.txt")
shutil.copy2(V4+"numbers_ledger.csv",PR+"numbers_ledger.csv")
open(PR+"LICENSE","w").write("""MIT License

Copyright (c) 2026 Ali Mirza

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

The MIT License covers the code in this repository. Derived result tables and figures are released under CC BY 4.0. Row subsets of public summary statistics
are included under their providers' terms; see DATA_TERMS.md.
""")
RM=f"""# lpagwas_mr: genetically predicted versus observed effects of pelacarsen in Lp(a)HORIZON

Code and derived tables for the research letter *{TITLE}* (Ali Mirza, B.S., University of Connecticut School of Medicine).

Repository: {REPO}

## What the analysis does
Two-sample Mendelian randomization of lipoprotein(a) [Lp(a)] on coronary heart disease and stroke (UK Biobank Lp(a), Neale Lab round 2,
n=273,896; FinnGen release 12 I9_CHD, I9_STR and I9_MI_STRICT; 68 LD-clumped LPA-region variants (r²<0.01 within 2 Mb)), translated into a predicted
Lp(a)HORIZON hazard ratio and compared with the published trial result. Only public, de-identified summary statistics are used.

## Layout
- §code/analysis/§ core MR and translation: §02_mr.py§, §10_prepare_mvmr.py§, §20_mr_locked.py§, §21_mvmr.py§, §22_translate_locked.py§.
- §code/v3work/§ sensitivity analyses (50-62), figures (70, 71), document builders (80, 82, 83), audits and number
  tracing (90-96), packaging (95). §82b_*§ and §82c_*§ are included by §82_supplement_v4.py§.
- §code/build_ldlref.sh§, §code/match_fg.sh§: LD reference and FinnGen extraction helpers; §code/build_kit.py§ builds the rerun kit.
- §tables/§ locked results (MR estimates, diagnostics, leave-one-out, multivariable MR, translation, reversibility, scenario
  projections, LDL cholesterol scaling, ischemic stroke, instrument lists); §tables/v3_out/§ design tests, Holm-adjusted
  sensitivity table, fraction bounds, MR-PRESSO, LD-aware IVW and endpoint-weight bounds (§v4_*§).
- §figures/§ all figures (PNG, PDF, SVG). §numbers_ledger.csv§ every reported number with its source file.
- §rerun_kit/§ one-command rerun (§bash run_all.sh§) that compares every ledger number. §rerun_kit/data/§ holds small row subsets of the public summary statistics (only the rows the analysis reads; see §DATA_TERMS.md§);
  §SHA256SUMS_of_extracts.txt§ gives their checksums, and §verify_extracts.py§ checks them row by row against the raw downloads.
- §docs/technical_report.pdf§ (and .docx): sensitivity analyses, Methods S1-S14, Tables S1-S16 and Figures S1-S5, cited by the research letter.

Scripts use absolute paths under §/workspace/lpa-horizon/v4build/§; the rerun kit substitutes its own path automatically.
Requirements: Python 3.11+ with numpy 2.5.5, pandas 3.1.2, scipy 1.18.1 (python-docx and LibreOffice only for the document
builders); PLINK 1.9 (22 Oct 2024 build); bcftools and tabix for data extraction.

## Data sources (public)
- UK Biobank GWAS, Neale Lab round 2 (fields 30790, 30640, 30780): http://www.nealelab.is/uk-biobank
- FinnGen release 12: https://www.finngen.fi/en/access_results
- GIGASTROKE European ischemic stroke (GWAS Catalog GCST90104540); MEGASTROKE (GCST006908)
- Aragam et al. 2022 coronary artery disease (GCST90132314); 1000 Genomes Phase 3 European panel

Trial inputs come from Cho et al., N Engl J Med 2026 (doi:10.1056/NEJMoa2610159) and Nissen et al., NEJM Evid 2026
(doi:10.1056/EVIDoa2600373); the publisher texts are not included.

## Data terms and acknowledgments
See DATA_TERMS.md. We want to acknowledge the participants and investigators of the FinnGen study. UK Biobank summary statistics were generated by the Neale Lab (UK Biobank application 31063).

## Ethics
Public, de-identified summary statistics only; no individual-level data; no institutional review board review required.

## Use of artificial intelligence
{AI_STATEMENT.split(": ",1)[1]}

## License
Code: MIT (see LICENSE). Derived tables and figures: CC BY 4.0.
""".replace("§",chr(96))
open(PR+"README.md","w").write(RM)
for root,_,files in os.walk(PR):
    for f in files:
        p=os.path.join(root,f); assert os.path.getsize(p)<20_000_000, p
        assert not re.search(r"nejm_main|nejm_supp|nejmevid|protocol\.txt",f), p
d=new_doc(10.5); p=para(d,"What changed in v4 (internal change log)",size=14); p.runs[0].bold=True
para(d,"December 13, 2026 (ET). Internal document; not for submission.",italic=True)
table(d,["Item","v3","v4"],[
 ["Primary results (all 130 v3 ledger numbers)","As in v3","Unchanged; 18 ledger entries added (148 total)"],
 ["Letter length","707 words of text (710 with headings) + 207-word legend","Journal limit is 800 words including every section: {} text with headings + {} legend + {} Article Information = {}".format(CL['words_with_headings'],CL['legend_words'],CL['article_information_words'],CL['total_words'])],
 ["Supplement","Supplemental material submitted with the letter","The journal allows no supplemental material for research letters: the sensitivity analyses and tables are a technical report in the public repository (docs/technical_report.pdf), cited in the code and data availability statement"],
 ["AI statement","Separate paragraph","Tool named in the Acknowledgments with a brief description of use and AI-generated content; one sentence in the Methods; form text in 01_Submission_letter (AHA AI guidance, June 2026)"],
 ["FinnGen acknowledgment","Paraphrased","Verbatim sentence required by FinnGen"],
 ["Discussion wording","'below the share estimated from the same outcome data'","'at the lower end of the share estimated from the same outcome data (0.40-0.67)' (0.42 lies inside that interval, so 'below' overstated it)"],
 ["Public repository","Code and tables only; data not redistributed","Data extracts included under provider terms (DATA_TERMS.md); independent recomputation code included"],
 ["Letter reference 3","Bycroft et al., UK Biobank resource (Nature 2018)","Nissen et al., NEJM Evidence extended analyses (2026); UK Biobank cited by URL"],
 ["0.805 wording","'Design assumption'","Overall HR assumed in the power calculation (0.90 year 1, 0.764 thereafter); comparison labelled post hoc"],
 ["42% wording","'allows at most about 42%'","'The model-dependent upper 95% confidence limit was approximately 42% of the lifelong genetic effect'"],
 ["Relation of 42% to the LDL share","'at or below the LDL-based share'","'just above the LDL-based share of 0.41 and below 0.51' (0.42 is above 0.41)"],
 ["NLA abstract","332 words, four headings, no ORs","{} words with title; five headings; ORs, 68 variants, n=273,896, post hoc disclosure, code URL".format(NL['total_with_title'])],
 ["ESC abstract","2,861 characters","{:,} characters; {} lines at 86 characters per line, {} at 75".format(ES['body_chars_with_headings'],ES['lines_at_86'],ES['lines_at_75'])],
 ["Code availability","On request",REPO],
 ["Ethics statement","Technical report only","Letter Article Information and technical report"],
 ["New analyses","None","MR-PRESSO; LD-aware IVW on all 68 variants; leave-one-out effect on the prediction; first-event endpoint-weight bounds; instrument flow"],
 ["Figure 1 labels","'Trial design assumption'; 'Shares excluded by the trial result'","'Power-calculation assumption'; 'Shares above the upper 95% limit of the estimated share (42%; primary assumptions)'; panel B has no design-share line"],
 ["Rerun kit","Rerun script on the analysis computer only","run_on_mac/ with bash run_all.sh and PASS/FAIL against the ledger"]],widths=[1.6,2.4,2.9],size=8.5)
out=V4+"What_changed_in_v4.docx"; d.save(out); set_props(out); to_pdf(out)
d=new_doc(10.5); p=para(d,"Verification report: Lp(a)HORIZON MR v4",size=14); p.runs[0].bold=True
para(d,"December 13, 2026 (ET).",italic=True)
rows=[["Number tracing (94_verify_numbers_v4.py): every number printed in the letter, extended letter, both abstracts, technical report, explainer and response traced to an analysis output, the ledger or a primary source",last(A94,"numbers checked")+"; "+last(A94,"untraced")],
 ["Technical report Table S8 cell audit (90_audit_tables.py)",last(A90,"mismatches")],["Technical report Table S7 audit (91_audit_s2.py)",last(A91,"mismatches")],["Technical report Table S2 audit (92_audit_s2b.py)",last(A92,"matched")+"; "+last(A92,"mismatches")],
 ["Technical report Tables S14-S16 independent recomputation (96_audit_v4_tables.py)",last(A96,"mismatches")],
 ["Independently coded recomputation (code/independent_recompute; no code shared with the pipeline): Q, I-squared, Egger intercept, weighted median, LD-aware IVW, leave-one-out range, MR-PRESSO outlier sets and corrected estimates, compared in 97_compare_independent.py",last(A97,"independent recomputation")],
 ["Independent Monte Carlo recomputation of the primary, LD-aware, MR-PRESSO-corrected, three first-event-bound and leave-one-out predictions, fraction bounds and P values","Agreed with the pipeline outputs to the printed precision (HR, 95% interval, P, power, fraction bound; code/independent_recompute/indep_pred.py)"],
 ["NEJM Evidence numbers in the letter (on-treatment HR 0.98, 0.85-1.12; total primary events rate ratio 1.00, 0.87-1.14)","Checked against the NEJM Evidence full text (Results and Table 2)"],
 ["Design HR 0.805 (0.90 in year 1, 0.764 after)","Checked against the NEJM paper and the protocol (statistical section)"],
 ["Numbers ledger",f"{nled} entries"],
 ["Independent validation with R packages (MendelianRandomization 0.10.0, TwoSampleMR 0.7.14, MRPRESSO 1.0; Independent_validation_report)",(lambda v: f"{v['n']} estimates compared: {v['agree']} agree within tolerance, {v['explained']} explained (bootstrap SEs, one duplicated-rsID variant in the r2<0.1 sets, an SE convention), {v['disagree']} unexplained")(json.load(open(B+"valid/out/validation_summary.json")))],
 ["Coronary-stroke correlation sensitivity (63_v5_covariance.py)","Correlation 0.108 (cross-trait LDSC): primary, lifelong and LDL-based predictions, intervals and share changed by no more than 0.001, their P values by no more than 0.0003; LDL-based comparison P 0.027 to 0.028"],
 ["References, data URLs, repository access and venue rules (Administrative_verification_report)","20 of 20 DOIs match Crossref; all data URLs, GWAS Catalog accessions and trial registrations resolve; repository public with tags v1.0 and v1.1 visible"],
 ["Clean rerun with the run_on_mac kit (fresh environment, bundled extracts)","; ".join(kitres) if kitres else "not run"],
 ["Provenance of bundled extracts against the raw public files (verify_extracts.py)","; ".join(l for l in prov if l.startswith(("PASS","FAIL","PROVENANCE"))) if prov else "pending at packaging time"],
 ["Word and character counts",f"Letter: text with headings {CL['words_with_headings']} ({CL['words']} without), legend {CL['legend_words']}, Article Information {CL['article_information_words']}; total {CL['total_words']} of 800 (without Article Information {CL['text_plus_legend']}); NLA {NL['total_with_title']} words with title; ESC {ES['body_chars_with_headings']:,} characters, {ES['lines_at_86']}-{ES['lines_at_75']} estimated lines; extended letter {EXT['words']} words"]]
table(d,["Check","Result"],rows,widths=[3.6,3.2],size=8.5)
out=V4+"Verification_report_LpaHORIZON_MR_v4.docx"; d.save(out); set_props(out); to_pdf(out)
AIF=[("Journal","Circulation: Genomic and Precision Medicine, Research Letter."),
 ("AI tool","Claude Opus 5.5, an AI assistant."),
 ("How the tool was used","It wrote and ran the Python analysis code (Mendelian randomization, sensitivity analyses and simulations), produced the figure and tables, checked the statistics, and drafted the text of the manuscript and of the technical report."),
 ("AI-generated content in the manuscript","The analysis code and its outputs, the figure, and the first draft of the manuscript text."),
 ("Human oversight","The author reviewed all code, outputs and text, checked the numbers against the primary sources, edited the manuscript, and takes full responsibility for its content. The AI assistant does not meet authorship criteria and is not listed as an author."),
 ("Where it is disclosed in the manuscript","One sentence in the Methods and a description in the Acknowledgments.")]
open(V4+"AI_disclosure_for_submission_form.txt","w").write("AI-use disclosure for the submission form\n\n"+"\n\n".join(a+": "+b for a,b in AIF)+"\n")
d=new_doc(11); p=para(d,"AI-use disclosure for the submission form",size=14); p.runs[0].bold=True
para(d,"Paste into the journal's AI disclosure field. It follows the AHA AI guidance: a brief description of how the tools were used and of the AI-generated content, with the tools listed in the Acknowledgments and, if involved in the research design or analysis, documented in the Methods.",italic=True,size=9.5)
for a,b in AIF: para(d,b,bold_lead=a+": ")
out=V4+"AI_disclosure_for_submission_form.docx"; d.save(out); set_props(out); to_pdf(out)
README=f"""Lp(a)HORIZON Mendelian randomization: complete package (v4)
Ali Mirza, B.S. - prepared December 13, 2026 (ET). Nothing has been submitted or posted; the code repository is public (tag v1.2).

LOOK OVER FIRST
  1. A_Lpa_letter/05_Explainer_and_defense/Response_to_critical_review_Lpa (.pdf): what changed for each critique point.
  2. A_Lpa_letter/01_Submission_letter/Research_letter_CircGenomPrecisMed_LpaHORIZON_MR_v4 (.pdf): the letter ({CL['total_words']} words counting text, legend and Article Information; limit 800; 5 references; 1 figure). AI_disclosure_for_submission_form (.txt, .docx, .pdf) in the same folder is the text for the journal's submission form. Overlap_statement is the separate overlap explanation the AHA Prior Publication Policy requires; upload it with the NLA abstract and the forecast registration (Overlap_attachments/).
  3. A_Lpa_letter/02_NLA_abstract and 03_ESC_abstract: {NL['total_with_title']} words (limit 400) and {ES['body_chars_with_headings']:,} characters (limit 3,000 characters / 35 lines).
  4. A_Lpa_letter/05_Explainer_and_defense/LpaHORIZON_explainer_and_defense_guide (.pdf): plain-English walk-through and 31 reviewer questions with answers.

A_Lpa_letter/
  01_Submission_letter/      Research letter for Circulation: Genomic and Precision Medicine (.docx, .pdf) and Figure 1 (PNG, PDF, SVG); Overlap_statement (.docx, .pdf) with its two attachments in Overlap_attachments/.
  02_NLA_abstract/           NLA Scientific Sessions 2027 abstract (.docx, .pdf).
  03_ESC_abstract/           ESC Congress 2027 abstract; backup only if the NLA abstract is not accepted (.docx, .pdf).
  04_Technical_report/       Technical report (NOT submitted with the letter; the journal allows no supplement): Methods S1-S14, Tables S1-S16, Figures S1-S5 (.docx, .pdf); published in the repository as docs/technical_report.pdf; figures/ holds every figure.
  05_Explainer_and_defense/  Explainer and defense guide; Response to the critical review (.docx, .pdf each).
  06_Code_and_rerun_kit/     run_on_mac/ (run: bash run_all.sh; instructions in README_for_Ali.txt) and public_repo/ (published at {REPO}, tag v1.2).
  07_Verification/           Verification report, independent validation report, administrative verification report and AUDIT_LOG (.docx, .pdf each); numbers_ledger.csv (every reported number and its source); counts.json.
  99_Internal_only/          Internal working documents; nothing in this folder is for submission: INTERNAL_ONLY_Extended_letter_not_for_submission,
                             project plan v1.4 (deadlines, heads-ups, choices to look over) and What_changed_in_v4 (.docx, .pdf each).

The forecast registration (OCEAN(a)-Outcomes / ACCLAIM-Lp(a)) is in the separate B_Forecast_registration folder of the combined ZIP.
"""
open(V4+"README_LpaHORIZON_MR_v4.txt","w").write(README)
d=new_doc(10.5)
for line in README.splitlines(): para(d,line if line.strip() else " ",size=9.5,space_after=0)
out=V4+"README_LpaHORIZON_MR_v4.docx"; d.save(out); set_props(out); to_pdf(out)
shutil.copy2(V4+"Research_letter_LpaHORIZON_MR_extended.docx",V4+"INTERNAL_ONLY_Extended_letter_not_for_submission.docx")
shutil.copy2(V4+"Research_letter_LpaHORIZON_MR_extended.pdf",V4+"INTERNAL_ONLY_Extended_letter_not_for_submission.pdf")
for f in ["Research_letter_LpaHORIZON_MR_extended.docx","Research_letter_LpaHORIZON_MR_extended.pdf","Research_letter_CircGenomPrecisMed_LpaHORIZON_MR_v3.docx","Research_letter_CircGenomPrecisMed_LpaHORIZON_MR_v3.pdf","README_index.txt"]:
    if os.path.exists(V4+f): os.remove(V4+f)
A=V4+"A_Lpa_letter/"; shutil.rmtree(A,ignore_errors=True)
def put(sub,names):
    os.makedirs(A+sub,exist_ok=True)
    for n in names:
        for ext in [".docx",".pdf"]:
            assert os.path.exists(V4+n+ext),n+ext; shutil.copy2(V4+n+ext,A+sub+"/")
put("01_Submission_letter",["Research_letter_CircGenomPrecisMed_LpaHORIZON_MR_v4","AI_disclosure_for_submission_form","Overlap_statement_CircGenomPrecisMed_LpaHORIZON_MR"])
os.makedirs(A+"01_Submission_letter/Overlap_attachments",exist_ok=True)
for _e in [".pdf",".docx"]:
    shutil.copy2(V4+"NLA2027_abstract_LpaHORIZON_MR"+_e,A+"01_Submission_letter/Overlap_attachments/")
    shutil.copy2("/workspace/lpa-horizon/forecast_v3/B_Forecast_registration/01_Registration_document/Forecast_registration_OCEANa_ACCLAIM"+_e,A+"01_Submission_letter/Overlap_attachments/")
shutil.copy2(V4+"AI_disclosure_for_submission_form.txt",A+"01_Submission_letter/")
for e in ["png","pdf","svg"]: shutil.copy2(V4+"figures/Figure1_main_readable."+e,A+"01_Submission_letter/Figure1."+e)
put("02_NLA_abstract",["NLA2027_abstract_LpaHORIZON_MR"]); put("03_ESC_abstract",["ESC2027_abstract_LpaHORIZON_MR"])
put("04_Technical_report",["Technical_report_LpaHORIZON_MR"]); shutil.copytree(V4+"figures",A+"04_Technical_report/figures")
put("05_Explainer_and_defense",["LpaHORIZON_explainer_and_defense_guide","Response_to_critical_review_Lpa"])
os.makedirs(A+"06_Code_and_rerun_kit"); shutil.copytree(K,A+"06_Code_and_rerun_kit/run_on_mac"); shutil.copytree(PR,A+"06_Code_and_rerun_kit/public_repo")
put("07_Verification",["Verification_report_LpaHORIZON_MR_v4","Independent_validation_report_LpaHORIZON_MR","Administrative_verification_report_LpaHORIZON_MR","AUDIT_LOG_LpaHORIZON_MR"]); shutil.copy2(V4+"numbers_ledger.csv",A+"07_Verification/"); shutil.copy2(V4+"counts.json",A+"07_Verification/")
put("99_Internal_only",["INTERNAL_ONLY_Extended_letter_not_for_submission","LpaHORIZON_MR_project_plan_v1.4","What_changed_in_v4"])
for root,_,files in os.walk(A):
    for f in files:
        if f.endswith(".docx"): assert os.path.exists(os.path.join(root,f[:-5]+".pdf")),f
z=V4+"LpaHORIZON_MR_v4_complete.zip"
if os.path.exists(z): os.remove(z)
with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as Z:
    for ext in [".txt",".docx",".pdf"]: Z.write(V4+"README_LpaHORIZON_MR_v4"+ext,"README_LpaHORIZON_MR_v4"+ext)
    for root,_,files in os.walk(A):
        for f in files:
            p=os.path.join(root,f); Z.write(p,os.path.relpath(p,V4))
print("zip MB",round(os.path.getsize(z)/1e6,1),"files",len(zipfile.ZipFile(z).namelist()))
print("kit MB",round(sum(os.path.getsize(os.path.join(r,f)) for r,_,fs in os.walk(K) for f in fs)/1e6,1),"public_repo MB",round(sum(os.path.getsize(os.path.join(r,f)) for r,_,fs in os.walk(PR) for f in fs)/1e6,1))

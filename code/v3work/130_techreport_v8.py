
exec(open("/workspace/lpa-v8/b/v3_common.py").read())
import docx, copy, shutil
from docx.text.paragraph import Paragraph
SRC="/workspace/lpa-v7/base/Lpa_Project_Complete_v3.1_2026-12-14/A_Lpa_letter/04_Technical_report/Technical_report_LpaHORIZON_MR.docx"
O=json.load(open("/workspace/lpa-v8/or_hr_sensitivity.json"))
NF=pd.read_csv("/workspace/lpa-horizon/v4build/v3work/out/fraction_bounds_new_specs.tsv",sep="\t")
giga=NF[NF.specification.str.contains("GIGASTROKE")].iloc[0]; mega=NF[NF.specification.str.contains("MEGASTROKE")].iloc[0]
d=docx.Document(SRC)
anchor=[p for p in d.paragraphs if p.text=="Use of artificial intelligence" and p.style.name.startswith("Heading")][0]
hstyle=[p for p in d.paragraphs if p.text.startswith("S14.")][0]
bstyle=[p for p in d.paragraphs if p.text.startswith("MR-PRESSO was implemented")][0]
def ins_before(anchor, text, style_src, bold_lead=None):
    newp=copy.deepcopy(style_src._p); anchor._p.addprevious(newp)
    p=Paragraph(newp, anchor._parent)
    for r in list(p.runs)[1:]: r._r.getparent().remove(r._r)
    p.runs[0].text=text
    return p
ins_before(anchor,"S15. Sensitivity of the compatible share to converting odds ratios into hazard ratios",hstyle)
P=O["primary_OR_treated_as_HR"]; T=O["trial_rate_conversion_placebo"]; T2=O["trial_rate_conversion_overall"]; G=O["gwas_case_fraction_conversion"]; B=O["both_conversions"]
txt1=("The primary analysis uses the genetic odds ratios as approximations to hazard ratios (S6). None of the 28 specifications changes this assumption, so we added two conversions. "
 f"Trial side: the predicted odds ratio for the lifelong contrast was converted to a risk ratio at the placebo primary-endpoint proportion, 503/4,165 = {O['placebo_event_proportion']*100:.1f}% (NEJM Table 2), with the standard formula RR = OR / [(1 − p0) + p0 × OR], and the risk ratio was used as the hazard ratio. "
 f"GWAS side: each component case-control odds ratio for the drawn exposure contrast was converted to a risk ratio with the same formula, using the FinnGen case fractions as illustrative baseline risks (coronary heart disease 56,650/500,348 = {G['case_fraction_chd']*100:.1f}%, stroke 34,110/484,133 = {G['case_fraction_stroke']*100:.1f}%); per 50 nmol/L this changes the coronary odds ratio from {G['or50_chd']:.3f} to {G['rr50_chd']:.3f} and the stroke odds ratio from {G['or50_stroke']:.3f} to {G['rr50_stroke']:.3f}, multiplying the log odds ratios by {G['log_multiplier50_chd']:.3f} and {G['log_multiplier50_stroke']:.3f}. A GWAS case fraction is not a population risk, so this conversion is illustrative. "
 "The same Monte Carlo draws as the primary analysis were used, so the primary values below reproduce the reported ones exactly.")
ins_before(anchor,txt1,bstyle)
rows=[["Primary: odds ratios used as hazard ratios",f"{sg(P['share'],3)}",f"{sg(P['lo'],3)} to {P['hi']:.3f}",f"{P['lifelong_effect']:.3f}","—"],
 ["Trial-side conversion, placebo event proportion 12.1%",f"{sg(T['share'],3)}",f"{sg(T['lo'],3)} to {T['hi']:.3f}",f"{T['lifelong_effect']:.3f}",f"{T['change_in_upper_limit_vs_primary']:+.3f}".replace("+","+")],
 ["Trial-side conversion, overall event proportion 12.2% (1,014/8,322)",f"{sg(T2['share'],3)}",f"{sg(T2['lo'],3)} to {T2['hi']:.3f}",f"{T2['lifelong_effect']:.3f}",f"{T2['change_in_upper_limit_vs_primary']:+.3f}"],
 ["GWAS-side conversion, FinnGen case fractions",f"{sg(G['share'],3)}",f"{sg(G['lo'],3)} to {G['hi']:.3f}",f"{G['lifelong_effect']:.3f}",f"{G['change_in_upper_limit_vs_primary']:+.3f}".replace('-','−')],
 ["Both conversions",f"{sg(B['share'],3)}",f"{sg(B['lo'],3)} to {B['hi']:.3f}",f"{B['lifelong_effect']:.3f}",f"{B['change_in_upper_limit_vs_primary']:+.3f}"]]
rows=[[c.replace("+","+") for c in r] for r in rows]
# build table by cloning an existing table
src_tbl=d.tables[0]
tbl=copy.deepcopy(src_tbl._tbl)
anchor._p.addprevious(tbl)
from docx.table import Table
T_=Table(tbl,anchor._parent)
hdr=["Analysis","Share (median)","95% interval","Lifelong predicted effect","Change in upper limit"]
# resize rows: need 6 rows
while len(T_.rows)<6:
    T_._tbl.append(copy.deepcopy(T_.rows[-1]._tr))
while len(T_.rows)>6:
    T_._tbl.remove(T_.rows[-1]._tr)
ncol=len(T_.columns)
print("cols",ncol)
def setcell(c,text):
    ps=c.paragraphs
    for p in ps[1:]: p._p.getparent().remove(p._p)
    p=ps[0]
    for r in list(p.runs)[1:]: r._r.getparent().remove(r._r)
    if p.runs: p.runs[0].text=text
    else: p.add_run(text)
for j in range(ncol):
    setcell(T_.rows[0].cells[j], hdr[j] if j<len(hdr) else "")
for i,r in enumerate(rows,1):
    for j in range(ncol):
        setcell(T_.rows[i].cells[j], r[j] if j<len(r) else "")
txt2=(f"Converting the predicted odds ratio to a risk ratio at the trial event rate moves the lifelong predicted effect from {P['lifelong_effect']:.2f} to {T['lifelong_effect']:.2f} and the upper 95% limit of the share from {P['hi']:.2f} to {T['hi']:.2f} ({T['change_in_upper_limit_vs_primary']:+.2f}); using the overall event proportion gives {T2['hi']:.2f}. "
 f"The GWAS–side conversion moves the upper limit to {G['hi']:.2f} ({G['change_in_upper_limit_vs_primary']:+.2f})".replace('-','−') + f", and both conversions together give {B['hi']:.2f} ({B['change_in_upper_limit_vs_primary']:+.2f}). "
 f"All of these upper limits lie within the range of {FE_LO:.2f} to {FE_HI:.2f} across the 28 specifications. "
 f"Ischemic stroke: the 28 specifications do not include an ischemic-stroke phenotype, but an ischemic-stroke sensitivity analysis with public summary statistics is reported in S12 and Table S10. Replacing the FinnGen stroke estimate with the GIGASTROKE ischemic stroke estimate gave an upper 95% limit of {giga.fraction_est_hi:.3f}, and MEGASTROKE gave {mega.fraction_est_hi:.3f}, against {P['hi']:.3f} in the primary analysis.")
ins_before(anchor,txt2,bstyle)
out="/workspace/lpa-v8/out/Technical_report_LpaHORIZON_MR.docx"
d.save(out); set_props(out); to_pdf(out); print("ok")

from docx.oxml.ns import qn
W=[3300,1400,1800,1550,1600]
g=T_._tbl.find(qn('w:tblGrid'))
for c,w in zip(g.findall(qn('w:gridCol')),W): c.set(qn('w:w'),str(w))
for row in T_.rows:
    for c,w in zip(row._tr.findall(qn('w:tc')),W):
        tcW=c.find(qn('w:tcPr')).find(qn('w:tcW'))
        if tcW is not None: tcW.set(qn('w:w'),str(w)); tcW.set(qn('w:type'),'dxa')
d.save(out); set_props(out); to_pdf(out); print("widths ok")


import pandas as pd, numpy as np, json, os, re
from docx import Document
from docx.shared import Pt, Inches, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
A="/workspace/lpa-horizon/v4build/analysis/"; L=A+"locked/"; OUT="/workspace/lpa-horizon/v4build/final/"; FIG=OUT+"figures/"
TR=pd.read_csv(L+"translation_locked.tsv",sep="\t"); MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t")
REV=json.load(open(L+"reversibility.json")); FC=pd.read_csv(L+"forecasts.tsv",sep="\t"); FS=pd.read_csv(L+"forecast_sensitivity.tsv",sep="\t")
DG=pd.read_csv(L+"mr_diagnostics.tsv",sep="\t"); MV=pd.read_csv(L+"mvmr_results.tsv",sep="\t"); LOO=pd.read_csv(L+"leave_one_out.tsv",sep="\t")
def mr(o,s="cisLPA_r2<0.01",m="IVW (MRE)"): return MR[(MR.outcome==o)&(MR.set==s)&(MR.method==m)].iloc[0]
def tr(g,s): return TR[(TR.group==g)&(TR.scenario.str.startswith(s))].iloc[0]
def f2(x): return f"{x:.2f}"
def f3(x): return f"{x:.3f}"
def orci(r,d=2): return f"{r.OR_per50:.{d}f} ({r.OR_per50_lo:.{d}f}–{r.OR_per50_hi:.{d}f})"
def orc(r,d=2): return f"{r.OR_per50:.{d}f}, 95% CI {r.OR_per50_lo:.{d}f}–{r.OR_per50_hi:.{d}f}"
def hrci(r,d=2): return f"{r.pred_HR:.{d}f} ({r.lo:.{d}f}–{r.hi:.{d}f})"
def pfmt(p): return _p2(p)
CHD,STR,MI,AR=mr("FinnGen_I9_CHD"),mr("FinnGen_I9_STR"),mr("FinnGen_I9_MI_STRICT"),mr("Aragam2022_CAD")
EG=mr("FinnGen_I9_CHD","cisLPA_r2<0.01","MR-Egger"); EGS=mr("FinnGen_I9_STR","cisLPA_r2<0.01","MR-Egger")
WM=mr("FinnGen_I9_CHD","cisLPA_r2<0.01","Weighted median")
P=tr("Primary","4-point"); COR=tr("Secondary endpoint","Coronary"); ONT=tr("Secondary endpoint","On-treatment"); STK=tr("Secondary endpoint","Stroke"); MIp=tr("Secondary endpoint","Myocardial")
LIFE=tr("Sensitivity: scaling model","Lifelong"); FER=tr("Sensitivity: scaling model","LDL rule, Ference"); CUM=tr("Sensitivity: scaling model","Cumulative")
sens=TR[TR.group.isin(["Sensitivity: discontinuation and exposure","Sensitivity: MR method","Sensitivity: genetic source","Sensitivity: endpoint weighting"])]
SR=(sens.pred_HR.min(),sens.pred_HR.max())
DGc=DG[DG.outcome=="FinnGen_I9_CHD"].iloc[0]; DGs=DG[DG.outcome=="FinnGen_I9_STR"].iloc[0]
MVc=MV[(MV.outcome=="FinnGen_I9_CHD")&(MV.model=="apoB")&(MV.exposure=="Lp(a)")].iloc[0]
MVs=MV[(MV.outcome=="FinnGen_I9_STR")&(MV.model=="apoB")&(MV.exposure=="Lp(a)")].iloc[0]
MVl=MV[(MV.outcome=="FinnGen_I9_CHD")&(MV.model=="LDL-C")&(MV.exposure=="Lp(a)")].iloc[0]
def fc(t,m): return FC[(FC.trial.str.startswith(t))&(FC.model.str.startswith(m))].iloc[0]
OC_L,AC_L=fc("OCEAN","LDL"),fc("ACCLAIM","LDL")
OC_0,AC_0=fc("OCEAN","No short"),fc("ACCLAIM","No short")
PRT=tr("Sensitivity: scaling model","Protocol")
def pex(p): return _pP(p)
SENS_ALL=TR[TR.group.str.startswith("Sensitivity")]
NSIG=int((sens.p_consistency<0.05).sum()); NSENS=len(sens)
sigrows=sens[sens.p_consistency<0.05]
def fsr(t,m):
    x=FS[(FS.trial.str.startswith(t))&(FS.model.str.startswith(m))]; return x.pred_HR.min(),x.pred_HR.max(),x.power.min(),x.power.max()
OC_R=fsr("OCEAN","LDL"); AC_R=fsr("ACCLAIM","LDL")
DBL=DESIGN_HR=0.805
W=REV["weights"]
def new_doc(base=11, margins=2.54):
    d=Document(); st=d.styles["Normal"]; st.font.name="Arial"; st.font.size=Pt(base)
    st.element.rPr.rFonts.set(qn("w:eastAsia"),"Arial")
    for s in d.sections: s.top_margin=s.bottom_margin=s.left_margin=s.right_margin=Cm(margins)
    for h,sz in [("Heading 1",14),("Heading 2",12),("Heading 3",11)]:
        hs=d.styles[h]; hs.font.name="Arial"; hs.font.size=Pt(sz); hs.font.color.rgb=RGBColor(0,0,0); hs.font.bold=True
        hs.element.rPr.rFonts.set(qn("w:eastAsia"),"Arial")
    st.paragraph_format.space_after=Pt(6)
    return d
def para(d,text,bold_lead=None,size=None,italic=False,align=None,space_after=None):
    p=d.add_paragraph()
    if bold_lead:
        r=p.add_run(bold_lead); r.bold=True
        if size: r.font.size=Pt(size)
    # simple superscript/subscript markup: ^{..} and _{..}
    for part in re.split(r"(\^\{[^}]*\}|\^\[[^\]]*\]|_\{[^}]*\})",text):
        if not part: continue
        if part.startswith("^{") or part.startswith("^["): r=p.add_run(part[2:-1]); r.font.superscript=True
        elif part.startswith("_{"): r=p.add_run(part[2:-1]); r.font.subscript=True
        else: r=p.add_run(part)
        r.italic=italic
        if size: r.font.size=Pt(size)
    if align=="center": p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    if space_after is not None: p.paragraph_format.space_after=Pt(space_after)
    return p
def shade(cell,hexcol):
    tcPr=cell._tc.get_or_add_tcPr(); sh=OxmlElement("w:shd"); sh.set(qn("w:val"),"clear"); sh.set(qn("w:color"),"auto"); sh.set(qn("w:fill"),hexcol); tcPr.append(sh)
def table(d,header,rows,widths=None,size=8.5):
    t=d.add_table(rows=1,cols=len(header)); t.style="Table Grid"; t.alignment=WD_TABLE_ALIGNMENT.CENTER
    for i,h in enumerate(header):
        c=t.rows[0].cells[i]; c.text=""; r=c.paragraphs[0].add_run(str(h)); r.bold=True; r.font.size=Pt(size); shade(c,"E7E6E6")
    for row in rows:
        cells=t.add_row().cells
        for i,v in enumerate(row):
            cells[i].text=""; r=cells[i].paragraphs[0].add_run(str(v)); r.font.size=Pt(size)
    if widths:
        t.autofit=False
        for i,w in enumerate(widths): t.columns[i].width=Inches(w)
        for row in t.rows:
            for i,w in enumerate(widths): row.cells[i].width=Inches(w)
    for row in t.rows:
        for c in row.cells:
            for p in c.paragraphs: p.paragraph_format.space_after=Pt(0)
    d.add_paragraph().paragraph_format.space_after=Pt(2)
    return t
def figure(d,name,width=6.3,caption=None):
    d.add_picture(FIG+name+".png",width=Inches(width)); d.paragraphs[-1].alignment=WD_ALIGN_PARAGRAPH.CENTER
    if caption: para(d,caption,size=9)

# ---- one P-value convention for every document: P<0.001, otherwise two significant digits ----
def _p2(p):
    import math
    p=float(p)
    if p<0.001: return "<0.001"
    d=1-int(math.floor(math.log10(p))); s=round(p,d)
    if s>=1: return ">0.99"
    d=1-int(math.floor(math.log10(s))); return f"{s:.{d}f}"
def _pP(p): return "P<0.001" if float(p)<0.001 else "P="+_p2(p)
pfmt=p3=_p2; pex=pp=_pP

def words(s): return len(re.findall(r"\S+",s))

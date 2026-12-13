# Independent cell-by-cell audit of Tables S14-S16 against the raw v4 outputs and locked MR files
import docx, pandas as pd, json, math
B="/workspace/lpa-horizon/v4build/"; X=B+"v3work/out/"; L=B+"analysis/locked/"
d=docx.Document(B+"v3/Technical_report_LpaHORIZON_MR.docx")
T=[[[c.text.strip() for c in r.cells] for r in t.rows] for t in d.tables]
def find(h0): return [t for t in T if t[0][0]==h0]
def p2(p):
    p=float(p)
    if p<0.001: return "<0.001"
    dd=1-int(math.floor(math.log10(p))); s=round(p,dd)
    if s>=1: return ">0.99"
    dd=1-int(math.floor(math.log10(s))); return f"{s:.{dd}f}"
def P(p): return "P<0.001" if float(p)<0.001 else "P="+p2(p)
bad=[]; n=0
def chk(tag,exp,got):
    global n; n+=1
    if exp!=got: bad.append((tag,exp,got))
# S14
EW=pd.read_csv(X+"v4_endpoint_weight_bounds.tsv",sep="\t"); t=find("Weighting")[0]
assert len(t)-1==len(EW)
for r,(_,s) in zip(t[1:],EW.iterrows()):
    chk("S14 counts",f"{s.n_MI} / {s.n_revasc} / {s.n_stroke} / {s.n_cvdeath} ({s.total:,})",r[1])
    chk("S14 weights"," / ".join(f"{x:.4f}" for x in [s.n_MI/s.total,s.n_revasc/s.total,s.n_stroke/s.total,s.n_cvdeath/s.total]),r[2])
    chk("S14 HR",f"{s.pred_HR:.3f} ({s.lo:.3f}–{s.hi:.3f})",r[3]); chk("S14 P",p2(s.p_vs_observed),r[4])
    chk("S14 frac",f"{s.fraction_est_hi:.3f}",r[5]); chk("S14 design",f"{s.design_fraction:.3f}",r[6])
assert EW.iloc[0][["n_MI","n_revasc","n_stroke","n_cvdeath"]].tolist()==[227+230,108+104,119+113,124+134]
assert all(EW.iloc[1:].total==511+503)
# S15
V=json.load(open(X+"v4_mr_endpoint.json")); MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t"); DG=pd.read_csv(L+"mr_diagnostics.tsv",sep="\t")
t=find("Statistic")[0]; rows={r[0]:r[1:] for r in t[1:]}
OCS=["FinnGen_I9_CHD","FinnGen_I9_STR","FinnGen_I9_MI_STRICT"]
for j,o in enumerate(OCS):
    def m(meth): return MR[(MR.outcome==o)&(MR.set=="cisLPA_r2<0.01")&(MR.method==meth)].iloc[0]
    g=DG[DG.outcome==o].iloc[0]; iv=m("IVW (MRE)")
    z=iv.beta_per_nmol/iv.se; pex=2*0.5*math.erfc(abs(z)/math.sqrt(2))
    chk("S15 IVW",f"{iv.OR_per50:.3f} ({iv.OR_per50_lo:.3f}–{iv.OR_per50_hi:.3f}); {P(pex)}",rows["IVW, multiplicative random effects"][j])
    chk("S15 Q",f"{g.Q:.1f}, {P(g.Q_p)}",rows["Cochran's Q (67 df), P"][j])
    chk("S15 I2",f"{max(0,(g.Q-67)/g.Q)*100:.1f}%",rows["I²"][j])
    e=m("MR-Egger"); chk("S15 Egger",f"{e.OR_per50:.3f} ({e.OR_per50_lo:.3f}–{e.OR_per50_hi:.3f})",rows["MR-Egger slope"][j])
    chk("S15 Egger int",f"{e.intercept:.4f} ({p2(e.int_p)})",rows["MR-Egger intercept (P)"][j])
    w=m("Weighted median"); chk("S15 WM",f"{w.OR_per50:.3f} ({w.OR_per50_lo:.3f}–{w.OR_per50_hi:.3f})",rows["Weighted median"][j])
    pr=V["mr_presso"][o]; chk("S15 PRESSO P",P(pr["global_p"]),rows["MR-PRESSO global test P"][j])
    chk("S15 PRESSO n",(f"{pr['n_outliers']}: "+", ".join(pr.get("outliers",[]))) if pr["n_outliers"] else "0",rows["MR-PRESSO outliers"][j])
    if pr["n_outliers"]:
        b,s=pr["b_corrected"],pr["se_corrected"]
        chk("S15 PRESSO corr",f"{math.exp(50*b):.3f} ({math.exp(50*(b-1.96*s)):.3f}–{math.exp(50*(b+1.96*s)):.3f})",rows["MR-PRESSO outlier-corrected IVW"][j])
        chk("S15 dist",f"{pr['distortion_p']:.2f}",rows["MR-PRESSO distortion test P"][j])
    gl=V["ld_aware_ivw_68"][o]; b,s=gl["b"],gl["se"]
    chk("S15 GLS",f"{math.exp(50*b):.3f} ({math.exp(50*(b-1.96*s)):.3f}–{math.exp(50*(b+1.96*s)):.3f})",rows["LD-aware IVW (68×68 LD matrix)"][j])
    chk("S15 LOO",f"{g.LOO_OR50_min:.3f}–{g.LOO_OR50_max:.3f}",rows["Leave-one-out IVW range"][j])
LOO=pd.read_csv(X+"v4_leave_one_out_prediction.tsv",sep="\t"); assert len(LOO)==68
assert abs(LOO.OR50_CHD.min()-DG[DG.outcome=="FinnGen_I9_CHD"].iloc[0].LOO_OR50_min)<1e-9
# S16
F=json.load(open(X+"v4_instrument_flow.json"))["FinnGen_I9_CHD"]; t=find("Step")[0]
keys=["exposure_rows_extracted","P<5e-8","MAF>=0.01","INFO>=0.8","LPA_region","matched_by_rsID","palindromic_removed","allele_mismatch_removed","after_allele_alignment","in_LD_reference","clumped_r2<0.01_2Mb"]
for r,k in zip(t[1:],keys): chk("S16 "+k,f"{F[k]:,}",r[1])
assert F["matched_by_rsID"]-F["palindromic_removed"]-F["allele_mismatch_removed"]==F["after_allele_alignment"] and F["clumped_r2<0.01_2Mb"]==68 and F["exposure_n"]==273896
for b in bad: print(b)
print("v4 table cells checked",n,"mismatches",len(bad))

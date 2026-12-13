# Extended-letter figure and Supplemental Figures S1-S5. Reads locked outputs only.
import pandas as pd, numpy as np, json, os, sys, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
sys.path.insert(0,"/workspace/lpa-horizon/v4build/analysis"); from docs_common import _p2, _pP
A="/workspace/lpa-horizon/v4build/analysis/"; L=A+"locked/"; FIG="/workspace/lpa-horizon/v4build/v3/figures/"; X="/workspace/lpa-horizon/v4build/v3work/out/"
plt.rcParams.update({"font.family":"Liberation Sans","font.size":8.5,"axes.titlesize":9.5,"axes.labelsize":8.5,"xtick.labelsize":8,"ytick.labelsize":8,
  "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":0.6,"legend.frameon":False,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
OK={"black":"#000000","orange":"#E69F00","sky":"#56B4E9","green":"#009E73","blue":"#0072B2","verm":"#D55E00","purple":"#CC79A7","grey":"#7F7F7F"}
BLUE=OK["blue"]; VERM=OK["verm"]; GREY="#6E6E6E"; GREEN=OK["green"]
GEN="this study, UK Biobank Lp(a) + FinnGen R12 genetic data"
def save(fig,name):
    for ext in ["png","pdf","svg"]: fig.savefig(FIG+name+"."+ext,bbox_inches="tight",dpi=600 if ext=="png" else None)
    plt.close(fig)
def fmt(m,lo,hi,fixed=False):
    if fixed: return "1.00 (fixed)"
    d=3 if (hi-lo)<0.01 else 2
    return f"{m:.{d}f} ({lo:.{d}f}–{hi:.{d}f})"
TR=pd.read_csv(L+"translation_locked.tsv",sep="\t"); MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t")
REV=json.load(open(L+"reversibility.json")); FC=pd.read_csv(L+"forecasts.tsv",sep="\t"); EX=json.load(open(X+"v3_extras.json"))
MV=pd.read_csv(L+"mvmr_results.tsv",sep="\t") if os.path.exists(L+"mvmr_results.tsv") else None
def row(g,s): r=TR[(TR.group==g)&(TR.scenario.str.startswith(s))].iloc[0]; return float(r.pred_HR),float(r.lo),float(r.hi),float(r.p_consistency)
# ================= Extended-letter Figure 1 =================
fig=plt.figure(figsize=(11.0,6.4)); gs=fig.add_gridspec(1,2,width_ratios=[1.25,1.0],wspace=0.8)
ax=fig.add_subplot(gs[0])
items=[("Observed: 4-point MACE",(1.02,0.90,1.15),None,"obs"),
 ("Predicted: LDL-equivalence rule (primary)",row("Primary","4-point"),"prim"),
 ("Predicted: LDL rule, Ference anchor",row("Sensitivity: scaling model","LDL rule, Ference"),"pred"),
 ("Predicted: cumulative exposure",row("Sensitivity: scaling model","Cumulative"),"pred"),
 ("Predicted: lifelong (no scaling)",row("Sensitivity: scaling model","Lifelong"),"pred"),
 ("Predicted: protocol rule of thumb, linear",row("Sensitivity: scaling model","Protocol"),"pred"),
 None,
 ("Observed: coronary composite",(0.97,0.85,1.12),None,"obs"),
 ("Predicted: LDL-equivalence rule",row("Secondary endpoint","Coronary"),"prim"),
 None,
 ("Observed: on-treatment MACE",(0.98,0.85,1.12),None,"obs"),
 ("Predicted: LDL rule, no discontinuation",row("Secondary endpoint","On-treatment"),"prim")]
y=0; ys=[]; labels=[]
for it in items:
    if it is None: y+=0.6; continue
    if it[-1]=="obs": lab,(m,lo,hi),p,kind=it
    else: lab,(m,lo,hi,p),kind=it
    col={"obs":"black","prim":BLUE,"pred":OK["sky"]}[kind]; mk={"obs":"s","prim":"D","pred":"o"}[kind]
    ax.plot([lo,hi],[y,y],color=col,lw=1.4); ax.plot(m,y,mk,color=col,ms=6 if kind!="pred" else 5,mec="white",mew=0.5,zorder=3)
    ax.text(1.47,y,fmt(m,lo,hi)+(f"   {_pP(p)}" if p is not None else ""),va="center",ha="left",fontsize=8,fontweight="bold" if kind!="pred" else "normal")
    ys.append(y); labels.append(lab); y+=1
ax.axvline(1,color=OK["grey"],lw=0.6); ax.axvline(0.805,color=VERM,lw=0.9,ls=(0,(3,2)))
ax.text(0.805,y-0.1,"Power-calculation\nassumption (overall HR 0.805)",color=VERM,ha="center",va="top",fontsize=7.8)
ax.set_xscale("log"); ax.set_xlim(0.66,1.45); ax.set_xticks([0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4]); ax.set_xticklabels(["0.7","0.8","0.9","1.0","1.1","1.2","1.3","1.4"])
ax.minorticks_off(); ax.set_yticks(ys); ax.set_yticklabels(labels,fontsize=8.3); ax.invert_yaxis(); ax.set_ylim(y+1.0,-1.2)
ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
ax.set_xlabel("Hazard ratio, pelacarsen vs placebo (log scale)")
ax.text(1.47,-1.0,"HR (95% interval)   P vs observed",fontsize=8,fontweight="bold",ha="left")
ax.set_title("A   Observed and genetically predicted hazard ratios",loc="left",fontweight="bold",fontsize=10.5)
HA=[Line2D([0],[0],marker="s",color="black",lw=1.4,ms=6),Line2D([0],[0],marker="D",color=BLUE,lw=1.4,ms=6),Line2D([0],[0],marker="o",color=OK["sky"],lw=1.4,ms=5)]
ax.legend(HA,["Observed: Lp(a)HORIZON (Cho et al., NEJM 2026; Nissen et al., NEJM Evid 2026)","Predicted, primary scaling: "+GEN,"Predicted, alternative scaling: "+GEN],loc="upper left",bbox_to_anchor=(-0.55,-0.12),fontsize=8)
# ---------------- Panel B ----------------
ax=fig.add_subplot(gs[1])
cv=pd.read_csv(L+"reversibility_curve.tsv",sep="\t")
fhi=REV["rho_hi"]; f0=REV["ldl_rule_fraction"]; fd=EX["design_fraction_primary"]
ax.axvspan(fhi,1.0,color="#F4D6C4",alpha=0.55,lw=0,zorder=0)
ax.axhspan(0.90,1.15,color="#D9D9D9",alpha=0.65,lw=0,zorder=0)
ax.axhline(1.02,color="black",lw=1.2)
ax.fill_between(cv.fraction,cv.lo,cv.hi,color=BLUE,alpha=0.22,lw=0)
ax.plot(cv.fraction,cv.med,color=BLUE,lw=2.4)
ax.axvline(f0,color=GREEN,lw=1.5,ls=(0,(5,3)))
ax.axvline(fd,color=VERM,lw=1.5,ls=(0,(2,2)))
ax.axhline(1.0,color=GREY,lw=0.6,ls=":")

ax.text(f0-0.012,0.735,f"LDL-based\nscaling: {f0*100:.0f}%",color="#007A5A",fontsize=9,ha="right",va="bottom")
ax.text(fd-0.025,1.147,f"Power-\ncalculation\nassumption:\n{fd*100:.0f}%",color=VERM,fontsize=9,ha="right",va="top")

ax.set_xlim(0,1); ax.set_ylim(0.72,1.17)
ax.set_xticks([0,0.2,0.4,0.6,0.8,1.0]); ax.set_xticklabels(["0%\n(none)","20%","40%","60%","80%","100%\n(all)"])
ax.set_xlabel("Share of the lifelong genetic effect expressed during the trial",labelpad=6)
ax.set_ylabel("Predicted hazard ratio, major adverse cardiovascular events")
ax.set_title("B   Share of the lifelong genetic effect\ncompatible with the trial result",loc="left",fontweight="bold",fontsize=10.5,pad=8)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
H=[Line2D([0],[0],color="black",lw=1.2,label="Observed HR 1.02 (Lp(a)HORIZON, Cho et al., NEJM 2026)"),
   Patch(facecolor="#D9D9D9",label="Observed 95% CI, 0.90–1.15"),
   (Patch(facecolor=BLUE,alpha=0.22),Line2D([0],[0],color=BLUE,lw=2.4)),
   Patch(facecolor="#F4D6C4",label=f"Shares above the upper 95% limit of the\nestimated share ({fhi*100:.0f}%; primary assumptions)")]
labs=[H[0].get_label(),H[1].get_label(),"Genetic prediction (95% interval); this study,\nUK Biobank Lp(a) + FinnGen R12 genetic data",H[3].get_label()]
ax.legend(H,labs,loc="upper left",bbox_to_anchor=(-0.02,-0.16),fontsize=8.6,frameon=False,handlelength=2.2)
save(fig,"Figure_extended_predicted_vs_observed")
mr_get=lambda o,s,m: MR[(MR.outcome==o)&(MR.set==s)&(MR.method==m)].iloc[0]
# ================= S1 scatter =================
fig,axs=plt.subplots(1,2,figsize=(8.0,3.8))
for ax,(o,tt) in zip(axs,[("FinnGen_I9_CHD","A   Coronary heart disease (FinnGen R12)"),("FinnGen_I9_STR","B   Stroke (FinnGen R12)")]):
    c=pd.read_csv(L+f"instruments_diag_{o}.tsv",sep="\t"); s=np.sign(c.bx); bx=c.bx*s; by=c.by*s
    ax.errorbar(bx,by,xerr=1.96*c.sx,yerr=1.96*c.sy,fmt="o",ms=2.8,color="#4D4D4D",ecolor="#BDBDBD",elinewidth=0.5,capsize=0,zorder=2)
    xx=np.linspace(0,bx.max()*1.05,50)
    iv=mr_get(o,"cisLPA_r2<0.01","IVW (MRE)"); wm=mr_get(o,"cisLPA_r2<0.01","Weighted median"); eg=mr_get(o,"cisLPA_r2<0.01","MR-Egger")
    ax.plot(xx,iv.beta_per_nmol*xx,color=BLUE,lw=1.4,label=f"IVW: OR {iv.OR_per50:.3f}")
    ax.plot(xx,wm.beta_per_nmol*xx,color=OK["orange"],lw=1.4,ls=(0,(4,2)),label=f"Weighted median: OR {wm.OR_per50:.3f}")
    ax.plot(xx,eg.intercept+eg.beta_per_nmol*xx,color=GREEN,lw=1.4,ls=(0,(1,1.2)),label=f"MR-Egger: OR {eg.OR_per50:.3f}\n(intercept {_pP(eg.int_p)})")
    ax.axhline(0,color=OK["grey"],lw=0.5); ax.set_title(tt,loc="left",fontweight="bold")
    ax.set_xlabel("Variant effect on Lp(a), nmol/L per allele\n(UK Biobank)"); ax.set_ylabel("Variant effect on outcome, log OR (FinnGen R12)")
    ax.legend(fontsize=7.5,loc="lower right",title="ORs per 50 nmol/L",title_fontsize=7.5)
fig.tight_layout(); save(fig,"FigureS1_scatter")
# ================= S2 MR forest =================
outs=[("FinnGen_I9_CHD","Coronary heart disease, FinnGen R12"),("FinnGen_I9_MI_STRICT","Myocardial infarction, FinnGen R12"),("FinnGen_I9_STR","Stroke, FinnGen R12"),("Aragam2022_CAD","Coronary artery disease, Aragam 2022*")]
meths=[("cisLPA_r2<0.01","IVW (MRE)","IVW, r²<0.01 (primary)"),("cisLPA_r2<0.01","Weighted median","Weighted median"),("cisLPA_r2<0.01","MR-Egger","MR-Egger"),
       ("cisLPA_top40_r2<0.2_LDcorrected","Correlated IVW (GLS)","LD-corrected IVW"),("cisLPA_r2<0.1","IVW (MRE)","IVW, r²<0.1"),
       ("cisLPA_r2<0.01_Q-outliers-removed","IVW (MRE)","IVW, outliers removed"),("genomewide_r2<0.01","IVW (MRE)","IVW, + APOE/chr1 variants")]
fig,ax=plt.subplots(figsize=(7.0,8.0)); y=0; ys=[]; labs=[]
cols=[BLUE,OK["orange"],GREEN,OK["purple"],OK["sky"],VERM,OK["grey"],"black"]
for o,ot in outs:
    ax.text(0.952,y,ot,fontweight="bold",fontsize=8.3,va="center"); y+=1
    for j,(s_,m,lab) in enumerate(meths):
        r=MR[(MR.outcome==o)&(MR.set==s_)&(MR.method==m)]
        if not len(r): continue
        r=r.iloc[0]; ax.plot([r.OR_per50_lo,r.OR_per50_hi],[y,y],color=cols[j],lw=1.3); ax.plot(r.OR_per50,y,"o",color=cols[j],ms=4.5)
        ax.text(1.255,y,f"{r.OR_per50:.3f} ({r.OR_per50_lo:.3f}–{r.OR_per50_hi:.3f})",fontsize=7.8,va="center")
        ys.append(y); labs.append(lab); y+=1
    if MV is not None and o in set(MV.outcome):
        r=MV[(MV.outcome==o)&(MV.model=="apoB")&(MV.exposure=="Lp(a)")].iloc[0]
        ax.plot([r.lo,r.hi],[y,y],color="black",lw=1.3); ax.plot(r.OR_per50,y,"o",color="black",ms=4.5)
        ax.text(1.255,y,f"{r.OR_per50:.3f} ({r.lo:.3f}–{r.hi:.3f})",fontsize=7.8,va="center"); ys.append(y); labs.append("Multivariable, apoB-adjusted"); y+=1
    y+=0.5
ax.axvline(1,color=OK["grey"],lw=0.6); ax.set_yticks(ys); ax.set_yticklabels(labs,fontsize=8); ax.invert_yaxis()
ax.set_xlim(0.95,1.25); ax.set_xlabel("Odds ratio per 50 nmol/L higher genetically predicted Lp(a)\n(this study; Lp(a) instruments from UK Biobank)"); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
ax.text(1.255,-1.0,"OR (95% CI)",fontsize=8,fontweight="bold")
fig.text(0.02,0.0,"*Shares UK Biobank participants with the exposure GWAS (sensitivity analysis only).",fontsize=7.5,color="#444444")
save(fig,"FigureS2_MR_forest")
# ================= S3 leave-one-out + funnel =================
lo=pd.read_csv(L+"leave_one_out.tsv",sep="\t"); lo=lo[lo.outcome=="FinnGen_I9_CHD"].sort_values("OR50").reset_index(drop=True)
c=pd.read_csv(L+"instruments_diag_FinnGen_I9_CHD.tsv",sep="\t"); iv=mr_get("FinnGen_I9_CHD","cisLPA_r2<0.01","IVW (MRE)")
fig,axs=plt.subplots(1,2,figsize=(8.4,3.9),gridspec_kw={"width_ratios":[1.15,1]})
ax=axs[0]; xs=np.arange(len(lo))
ax.fill_between(xs,lo["lo"],lo["hi"],color=OK["sky"],alpha=0.35,lw=0); ax.plot(xs,lo.OR50,color=BLUE,lw=1.3)
ax.axhline(iv.OR_per50,color="black",lw=0.8,ls=(0,(3,2))); ax.axhline(1,color=OK["grey"],lw=0.5)
ax.set_xlabel(f"Analyses, each omitting one of {len(c)} variants\n(sorted by estimate)"); ax.set_ylabel("OR per 50 nmol/L (95% CI)")
ax.set_title("A   Leave-one-out, coronary heart disease\n      (UK Biobank Lp(a) + FinnGen R12)",loc="left",fontweight="bold"); ax.set_ylim(1.0,1.2)
ax.text(1,iv.OR_per50+0.003,f"All {len(c)} variants: {iv.OR_per50:.3f}",fontsize=7.8,va="bottom")
ax=axs[1]; ratio=c.by/c.bx; prec=np.abs(c.bx)/c.sy; out=c.Q_p<0.05/len(c)
ax.scatter(np.exp(50*ratio[~out]),prec[~out],s=10,color="#4D4D4D",lw=0,label="Variant")
ax.scatter(np.exp(50*ratio[out]),prec[out],s=16,color=VERM,lw=0,label="Outlier (radial Q, Bonferroni)")
ax.axvline(iv.OR_per50,color=BLUE,lw=1,label=f"IVW estimate ({iv.OR_per50:.3f})"); ax.axvline(1,color=OK["grey"],lw=0.5)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("Single-variant OR per 50 nmol/L (log scale)"); ax.set_ylabel("Precision, |β exposure| / SE outcome (log scale)")
ax.set_title("B   Funnel plot, coronary heart disease\n      (UK Biobank Lp(a) + FinnGen R12)",loc="left",fontweight="bold"); ax.legend(fontsize=7.5,loc="upper left")
ax.set_xticks([0.5,0.75,1,1.5,2,3]); ax.set_xticklabels(["0.5","0.75","1","1.5","2","3"]); ax.minorticks_off()
fig.tight_layout(); save(fig,"FigureS3_leave_one_out_funnel")
# ================= S4 sensitivity forest =================
S=TR[TR.compare_to=="MACE"].copy()
order=["Primary","Sensitivity: scaling model","Sensitivity: discontinuation and exposure","Sensitivity: MR method","Sensitivity: genetic source","Sensitivity: endpoint weighting"]
fig,ax=plt.subplots(figsize=(8.2,9.6)); y=0; ys=[]; labs=[]
for g in order:
    sub=S[S.group==g]
    if not len(sub): continue
    ax.text(0.722,y,g,fontweight="bold",fontsize=8.3,va="center"); y+=1
    for _,r in sub.iterrows():
        col=BLUE if g=="Primary" else "#4D4D4D"
        ax.plot([r.lo,r.hi],[y,y],color=col,lw=1.2); ax.plot(r.pred_HR,y,"D" if g=="Primary" else "o",color=col,ms=4.5)
        ax.text(1.215,y,fmt(r.pred_HR,r.lo,r.hi),fontsize=7.6,va="center"); ax.text(1.375,y,_p2(r.p_consistency),fontsize=7.6,va="center")
        lab=(r.scenario if g!="Primary" else "Primary specification").replace("Protocol 4.1 rule of thumb","Protocol rule of thumb").replace(" (v1.0 approach)","")
        ys.append(y); labs.append(lab[:66]); y+=1
    y+=0.4
ax.axvspan(0.90,1.15,color="#D9D9D9",alpha=0.5,lw=0); ax.axvline(1.02,color="black",lw=0.8); ax.axvline(0.805,color=VERM,lw=0.8,ls=(0,(3,2)))
ax.set_yticks(ys); ax.set_yticklabels(labs,fontsize=7.6); ax.invert_yaxis(); ax.set_xlim(0.72,1.2)
ax.text(1.215,-1.0,"Predicted HR (95% interval)",fontsize=7.6,fontweight="bold"); ax.text(1.375,-1.0,"P vs observed",fontsize=7.6,fontweight="bold")
ax.set_xlabel("Predicted Lp(a)HORIZON hazard ratio, 4-point MACE ("+GEN+")\nGrey band and black line: observed 95% CI and HR (Cho et al., NEJM 2026); orange dashed line: design assumption 0.805")
ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
save(fig,"FigureS4_sensitivity_forest")
# ================= S5 forecasts =================
fig,ax=plt.subplots(figsize=(7.6,4.8)); y=0; ys=[]; labs=[]
mcol={"LDL rule (rho=0.41)":BLUE,"Half of LDL rule (rho=0.20)":OK["sky"],"No short-term effect (rho=0)":VERM,"Cumulative exposure":OK["orange"],"Lifelong (no scaling)":OK["grey"]}
mlab={"LDL rule (rho=0.41)":"LDL-equivalence rule (ρ=0.41)","Half of LDL rule (rho=0.20)":"Half of that (ρ=0.20)","No short-term effect (rho=0)":"No short-term effect (ρ=0)","Cumulative exposure":"Cumulative exposure (ρ≈0.03)","Lifelong (no scaling)":"Lifelong, no scaling (ρ=1)"}
for tname in FC.trial.unique():
    sub=FC[FC.trial==tname]; ev=int(round(sub.events.iloc[0])); dn=sub.delta_nmol.iloc[0]
    ax.text(0.505,y,f"{tname}: about {ev} events assumed; {dn:.0f} nmol/L time-averaged",fontweight="bold",fontsize=8.3,va="center"); y+=1
    for _,r in sub.iterrows():
        fixed=r.model.startswith("No short")
        ax.plot([r.lo,r.hi],[y,y],color=mcol[r.model],lw=1.3); ax.plot(r.pred_HR,y,"o",color=mcol[r.model],ms=5)
        ax.text(1.27,y,fmt(r.pred_HR,r.lo,r.hi,fixed=fixed),fontsize=7.8,va="center"); ax.text(1.80,y,(f"{r.power*100:.1f}%" if r.power<0.1 else f"{r.power*100:.0f}%"),fontsize=7.8,va="center",ha="right")
        ys.append(y); labs.append(mlab[r.model]); y+=1
    y+=0.5
ax.axvline(1,color=OK["grey"],lw=0.6); ax.set_xscale("log"); ax.set_xlim(0.5,1.26)
ax.set_xticks([0.5,0.6,0.7,0.8,0.9,1.0,1.2]); ax.set_xticklabels(["0.5","0.6","0.7","0.8","0.9","1.0","1.2"]); ax.minorticks_off()
ax.set_yticks(ys); ax.set_yticklabels(labs,fontsize=8); ax.invert_yaxis(); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
ax.text(1.27,-1.0,"Scenario HR (95% interval)",fontsize=7.8,fontweight="bold"); ax.text(1.80,-1.0,"Power",fontsize=7.8,fontweight="bold",ha="right")
ax.set_xlabel("Scenario-projected hazard ratio for the primary endpoint (log scale)\n("+GEN+")")
save(fig,"FigureS5_forecasts")
print("figures done", sorted(os.listdir(FIG)))

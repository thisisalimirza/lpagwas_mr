# Figure for the research letter (Figure 1, two panels). Reads locked outputs only.
import pandas as pd, numpy as np, json, os, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
A="/workspace/lpa-horizon/v4build/analysis/"; L=A+"locked/"; FIG="/workspace/lpa-horizon/v4build/v3/figures/"; X="/workspace/lpa-horizon/v4build/v3work/out/"
plt.rcParams.update({"font.family":"Liberation Sans","font.size":9.5,"axes.labelsize":10,"xtick.labelsize":9.5,"ytick.labelsize":9.5,
  "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":0.7,"pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none"})
BLUE="#0072B2"; VERM="#D55E00"; GREY="#6E6E6E"; GREEN="#009E73"
TR=pd.read_csv(L+"translation_locked.tsv",sep="\t"); REV=json.load(open(L+"reversibility.json")); EX=json.load(open(X+"v3_extras.json"))
def row(g,s):
    r=TR[(TR.group==g)&(TR.scenario.str.startswith(s))].iloc[0]; return float(r.pred_HR),float(r.lo),float(r.hi)
P=row("Primary","4-point"); LIFE=row("Sensitivity: scaling model","Lifelong")
SRC="This study: UK Biobank Lp(a) + FinnGen R12 genetic data"
fig=plt.figure(figsize=(11.0,6.0))
gs=fig.add_gridspec(1,2,width_ratios=[1.15,1.0],wspace=0.62)
# ---------------- Panel A ----------------
ax=fig.add_subplot(gs[0])
rows=[("Observed trial result",1.02,0.90,1.15,"s","black","Lp(a)HORIZON (Cho et al., NEJM 2026);\n8,322 patients, median 4.7 years"),
      (f"Genetic prediction, scaled to\ntrial duration ({REV['ldl_rule_fraction']*100:.0f}% of lifelong effect)",P[0],P[1],P[2],"D",BLUE,SRC.replace(": ",":\n")),
      ("Power-calculation assumption",0.805,None,None,"v",VERM,"Overall HR assumed in the\ntrial's power calculation (NEJM)"),
      ("Genetic prediction,\nfull lifelong effect",LIFE[0],LIFE[1],LIFE[2],"o",GREY,SRC.replace(": ",":\n"))]
n=len(rows)
for i,(lab,m,lo,hi,mk,col,cap) in enumerate(rows):
    y=n-1-i
    if lo is not None: ax.plot([lo,hi],[y,y],color=col,lw=2.0,solid_capstyle="butt")
    ax.plot(m,y,mk,color=col,ms=9,mec="white",mew=0.6,zorder=3)
    txt=f"{m:.2f} ({lo:.2f}–{hi:.2f})" if lo is not None else "0.805"
    ax.text(1.36,y,txt,va="center",ha="left",fontsize=10,fontweight="bold",color=col if col!=GREY else "#4D4D4D")
ax.axvline(1.0,color=GREY,lw=0.9)
ax.set_xscale("log"); ax.set_xlim(0.68,1.30); ax.set_xticks([0.7,0.8,0.9,1.0,1.1,1.2]); ax.set_xticklabels(["0.7","0.8","0.9","1.0","1.1","1.2"])
ax.minorticks_off(); ax.set_yticks([n-1-i for i in range(n)]); ax.set_ylim(-0.6,n-0.4)
ax.set_yticklabels([r[0] for r in rows],fontsize=10,fontweight="bold")
for i,t in enumerate(ax.get_yticklabels()):
    c=rows[i][5]; t.set_color("#4D4D4D" if c==GREY else c)
for i,(lab,m,lo,hi,mk,col,cap) in enumerate(rows):
    ax.annotate(cap,xy=(0,n-1-i-0.36),xycoords=("axes fraction","data"),xytext=(-8,0),textcoords="offset points",ha="right",va="center",fontsize=8.3,color="#333333")
ax.tick_params(axis="y",length=0,pad=8)
ax.set_xlabel("Hazard ratio for major adverse cardiovascular events,\npelacarsen vs placebo (log scale; below 1.0 = fewer events)",labelpad=6)
ax.text(1.36,n-0.55,"HR (95% interval)",fontsize=9.5,fontweight="bold",ha="left")
ax.set_title("A   Observed result and genetic predictions",loc="left",fontweight="bold",fontsize=11.5,pad=12)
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
ax.set_title("B   Share of the lifelong genetic effect\ncompatible with the trial result",loc="left",fontweight="bold",fontsize=11.5,pad=8)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
H=[Line2D([0],[0],color="black",lw=1.2,label="Observed HR 1.02 (Lp(a)HORIZON, Cho et al., NEJM 2026)"),
   Patch(facecolor="#D9D9D9",label="Observed 95% CI, 0.90–1.15"),
   (Patch(facecolor=BLUE,alpha=0.22),Line2D([0],[0],color=BLUE,lw=2.4)),
   Patch(facecolor="#F4D6C4",label=f"Shares above the upper 95% limit of the\nestimated share ({fhi*100:.0f}%; primary assumptions)")]
labs=[H[0].get_label(),H[1].get_label(),"Genetic prediction (95% interval); this study,\nUK Biobank Lp(a) + FinnGen R12 genetic data",H[3].get_label()]
ax.legend(H,labs,loc="upper left",bbox_to_anchor=(-0.02,-0.16),fontsize=8.6,frameon=False,handlelength=2.2)
for ext in ["png","pdf","svg"]:
    fig.savefig(FIG+"Figure1_main_readable."+ext,bbox_inches="tight",dpi=600 if ext=="png" else None)
print("ok")

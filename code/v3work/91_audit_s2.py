import docx, pandas as pd, json, math
B="/workspace/lpa-horizon/v4build/"; L=B+"analysis/locked/"
d=docx.Document(B+"v3/Technical_report_LpaHORIZON_MR.docx")
T=[[[c.text.strip().replace("\n"," ") for c in r.cells] for r in t.rows] for t in d.tables]
def _p2(p):
    import math
    p=float(p)
    if p<0.001: return "<0.001"
    d=1-int(math.floor(math.log10(p))); s=round(p,d)
    if s>=1: return ">0.99"
    d=1-int(math.floor(math.log10(s))); return f"{s:.{d}f}"
p3=pq=p2=_p2
def hr(a,b,c): return f"{a:.3f} ({b:.3f}–{c:.3f})" if c-b<0.01 else f"{a:.2f} ({b:.2f}–{c:.2f})"
bad=[]
MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t")
for i,(r,(_,s)) in enumerate(zip([],[])):  # Table S2 is checked by row matching in 92_audit_s2b.py
    e=[str(int(s.k)),f"{s.OR_per50:.3f} ({s.OR_per50_lo:.3f}–{s.OR_per50_hi:.3f})",p3(s.p)]
    g=[r[3],r[4],r[5]]
    if e!=g: bad.append(("S2",i,e,g,r[:3]))
    if r[2]!=s.method: bad.append(("S2 method",i,r[2],s.method))
    if s.method=="MR-Egger" and r[7]!=p3(s.int_p): bad.append(("S2 egger",i,r[7],s.int_p))
    if s.method.startswith("IVW") and not pd.isna(s.Q_p) and r[6] not in (p3(s.Q_p),): bad.append(("S2 Q",i,r[6],s.Q_p))
DG=pd.read_csv(L+"mr_diagnostics.tsv",sep="\t")
for r,(_,s) in zip(T[4][1:],DG.iterrows()):
    e=[str(int(s.k)),f"{s.meanF:,.0f}",f"{s.Q:.0f} ({p3(s.Q_p)})",f"{s.I2*100:.0f}%",str(int(s.n_outlier_Q)),str(int(s.n_outlier_cook)),
       f"{s.LOO_OR50_min:.3f}–{s.LOO_OR50_max:.3f}",f"{s.steiger_r2x:.3f} / {s.steiger_r2y:.4f}",p3(s.steiger_p)]
    if e!=r[1:]: bad.append(("S3",r[0],e,r[1:]))
MV=pd.read_csv(L+"mvmr_results.tsv",sep="\t"); print("mv rows",len(MV),len(T[5])-1)
def f2(x): return f"{x:.2f}"
for i,(r,(_,s)) in enumerate(zip(T[5][1:],MV.iterrows())):
    orv = (s.OR_per50,s.lo,s.hi)
    cand=[f"{orv[0]:.3f} ({orv[1]:.3f}–{orv[2]:.3f})", f"{orv[0]:.2f} ({orv[1]:.2f}–{orv[2]:.2f})"]
    if r[4] not in cand or r[3]!=str(int(s.k)) or r[6]!=p3(s.p): bad.append(("S4",i,r,cand,s.p))
    if not pd.isna(s.condF) and r[7] not in (f"{s.condF:,.1f}",f"{s.condF:.1f}"): bad.append(("S4 F",i,r[7],s.condF))
TR=pd.read_csv(L+"translation_locked.tsv",sep="\t"); print("S5 rows",len(T[6])-1,len(TR))
for i,(r,(_,s)) in enumerate(zip(T[6][1:],TR.iterrows())):
    e=[f"{s.pred_HR:.3f} ({s.lo:.3f}–{s.hi:.3f})",f"{s.power*100:.0f}%",p3(s.p_consistency)]
    if e!=r[3:]: bad.append(("S5",i,r[1],e,r[3:]))
RV=json.load(open(L+"reversibility.json"))
for r in T[7][1:]: print("S6",r)
FC=pd.read_csv(L+"forecasts.tsv",sep="\t"); print("S7",len(T[8])-1,len(FC))
for i,(r,(_,s)) in enumerate(zip(T[8][1:],FC.iterrows())):
    e=[f"{s.delta_nmol:.0f}",f"{s.events:.0f}",f"{s.pred_HR:.2f} ({s.lo:.2f}–{s.hi:.2f})",f"{s.power*100:.0f}%"]
    if e!=r[2:]: bad.append(("S7",i,e,r))
for r in T[9]: print("S7b",r)
for b in bad: print(b)
print("mismatches",len(bad))

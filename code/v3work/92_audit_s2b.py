import docx, pandas as pd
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
bad=[]
MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t")
used=set()
for i,r in enumerate(T[3][1:]):
    m=[j for j,s in MR.iterrows() if j not in used and str(int(s.k))==r[3] and f"{s.OR_per50:.3f} ({s.OR_per50_lo:.3f}–{s.OR_per50_hi:.3f})"==r[4] and s.method==r[2]]
    if not m: bad.append(("S2 unmatched",i,r)); continue
    j=m[0]; used.add(j); s=MR.loc[j]
    if r[5]!=p3(s.p): bad.append(("S2 p",i,r[5],s.p))
    if s.method=="MR-Egger" and r[7] not in (p3(s.int_p),p2(s.int_p)): bad.append(("S2 egger",i,r[7],s.int_p))
    if r[6] and r[6] not in (p3(s.Q_p),pq(s.Q_p)): bad.append(("S2 Q",i,r[6],s.Q_p))
print("S2 matched",len(used))
TR=pd.read_csv(L+"translation_locked.tsv",sep="\t")
for i,(r,(_,s)) in enumerate(zip(T[6][1:],TR.iterrows())):
    e=[f"{s.pred_HR:.3f} ({s.lo:.3f}–{s.hi:.3f})",f"{s.power*100:.0f}%"]
    if e!=r[3:5] or r[5] not in (p3(s.p_consistency),pq(s.p_consistency),f"{s.p_consistency:.3f}"): bad.append(("S5",i,e,r))
FS=pd.read_csv(L+"forecast_sensitivity.tsv",sep="\t")
for b in bad: print(b)
print("mismatches",len(bad))

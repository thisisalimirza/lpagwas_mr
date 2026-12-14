
import pandas as pd, numpy as np, os, re, sys
A="/workspace/lpa-horizon/v4build/analysis/"; V="/workspace/lpa-horizon/v4build/valid/in/"
src=open(A+"21_mvmr.py").read()
a1=r'R.to_csv(L+"mvmr_results.tsv",sep="\t",index=False)'
a2=r'    m.loc[flip,"by"]=-m.loc[flip,"by"]; m=m[same|flip]'+"\n"
assert a1 in src and a2 in src
src=src.replace(a1,r'R.to_csv(V+"mvmr_custom_rerun.tsv",sep="\t",index=False)')
src=src.replace(a2,a2+r'    m.to_csv(V+"mvmr_matrix_"+o+".tsv",sep="\t",index=False)'+"\n")
g={"V":V}; exec(src,g)
a=pd.read_csv(V+"mvmr_custom_rerun.tsv",sep="\t"); b=pd.read_csv(A+"locked/mvmr_results.tsv",sep="\t")
print(len(a),len(b),np.abs(a.b-b.b).max(), np.abs(a.se-b.se).max())

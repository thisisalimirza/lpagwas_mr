# OR-to-HR conversion sensitivity for the upper limit of the compatible share (technical report only).
# Replays the locked analysis (22_translate_locked.py) up to the share calculation so the Monte Carlo draws are identical to the reported ones.
import numpy as np, pandas as pd, json
from scipy import stats, integrate, optimize
SRC=open("/workspace/lpa-horizon/v4build/analysis/22_translate_locked.py").read().split("# ---------- forecasts ----------")[0]
exec(SRC)
assert abs(rho_ci[2]-0.42213142453579994)<1e-9
p_plac=503/4165; p_all=(511+503)/(4157+4165)
def or_to_rr(OR,p0): return OR/((1-p0)+p0*OR)
def share(lnL):
    r=lnObs/lnL; q=np.percentile(r,[2.5,50,97.5])
    return dict(share=float(q[1]),lo=float(q[0]),hi=float(q[2]),lifelong_effect=float(np.exp(np.median(lnL))))
out={"placebo_event_proportion":p_plac,"overall_event_proportion":p_all,
     "primary_OR_treated_as_HR":share(lnLife)}
for lab,p0 in [("placebo",p_plac),("overall",p_all)]:
    out["trial_rate_conversion_"+lab]=share(np.log(or_to_rr(np.exp(lnLife),p0)))
# GWAS side: each component case-control OR for the drawn exposure contrast is converted to a risk ratio
# with RR = OR / [(1 - p0) + p0 * OR], using the FinnGen case fraction as an illustrative baseline risk
# (CHD 56,650/500,348 = 11.3%; stroke 34,110/484,133 = 7.0%).
fC=56650/(56650+443698); fS=34110/(34110+450023)
lrr=lambda d,f: np.log(or_to_rr(np.exp(d*DTAd),f))   # log RR for the contrast, per draw
wC=W["MI"]+W["Urgent coronary revascularization"]+0.5*W["CV death"]; wS=W["Stroke"]
lnLifeG=-(wC*lrr(dC,fC)+wS*lrr(dS,fS))
out["gwas_case_fraction_conversion"]=dict(share(lnLifeG),case_fraction_chd=fC,case_fraction_stroke=fS,
   or50_chd=float(np.exp(bC*50)),or50_stroke=float(np.exp(bS*50)),
   rr50_chd=float(or_to_rr(np.exp(bC*50),fC)),rr50_stroke=float(or_to_rr(np.exp(bS*50),fS)),
   log_multiplier50_chd=float(np.log(or_to_rr(np.exp(bC*50),fC))/(bC*50)),
   log_multiplier50_stroke=float(np.log(or_to_rr(np.exp(bS*50),fS))/(bS*50)))
out["both_conversions"]=share(np.log(or_to_rr(np.exp(lnLifeG),p_plac)))
for k,v in out.items():
    if isinstance(v,dict): v["change_in_upper_limit_vs_primary"]=v["hi"]-out["primary_OR_treated_as_HR"]["hi"]
json.dump(out,open("/workspace/lpa-horizon/v4build/v3work/out/or_hr_sensitivity.json","w"),indent=1)
print(json.dumps(out,indent=1))

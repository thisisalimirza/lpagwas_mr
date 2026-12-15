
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
# GWAS side: case-control ORs converted to risk ratios at the FinnGen case fractions (CHD 11.3%, stroke 7.0%)
fC,fS=0.113,0.070
kC=(1-fC)/(1-fC*np.exp(bC*50)); kS=(1-fS)/(1-fS*np.exp(bS*50))
lnG=-((W["MI"]*dC+W["Urgent coronary revascularization"]*dC+W["Stroke"]*dS+W["CV death"]*0.5*dC)*DTAd)  # placeholder, replaced below
effC=lambda k: None
lnLifeG=-(((W["MI"]+W["Urgent coronary revascularization"]+0.5*W["CV death"])*dC*kC+W["Stroke"]*dS*kS)*DTAd)
out["gwas_case_fraction_conversion"]=dict(share(lnLifeG),k_chd=float(kC),k_stroke=float(kS),case_fraction_chd=fC,case_fraction_stroke=fS)
out["both_conversions"]=share(np.log(or_to_rr(np.exp(lnLifeG),p_plac)))
for k,v in out.items():
    if isinstance(v,dict): v["change_in_upper_limit_vs_primary"]=v["hi"]-out["primary_OR_treated_as_HR"]["hi"]
json.dump(out,open("/workspace/lpa-horizon/v4build/v3work/out/or_hr_sensitivity.json","w"),indent=1)
print(json.dumps(out,indent=1))


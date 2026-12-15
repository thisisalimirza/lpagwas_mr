# Independent recomputation of the OR-to-HR sensitivity (hostile-reviewer audit).
# Does not import the analysis code: rebuilds the lifelong log HR from the locked draws is not possible without them,
# so this check re-derives the conversions analytically and compares the log-scale multipliers and the direction.
import numpy as np, json
O=json.load(open("/workspace/lpa-horizon/v4build/v3work/out/or_hr_sensitivity.json"))
bC,bS=0.0022476566864446,0.0008533137742135
fC=56650/(56650+443698); fS=34110/(34110+450023)
res={}
for lab,b,f in [("chd",bC,fC),("stroke",bS,fS)]:
    OR=np.exp(b*50); RR=OR/((1-f)+f*OR)
    res[lab]=dict(OR50=OR,RR50=RR,mult=np.log(RR)/(b*50),inverse_factor=(1-f)/(1-f*OR))
    assert RR<OR, "RR must be closer to 1 than OR"
    assert res[lab]["mult"]<1
print(json.dumps(res,indent=1,default=float))
G=O["gwas_case_fraction_conversion"]
assert abs(G["log_multiplier50_chd"]-res["chd"]["mult"])<1e-12
assert abs(G["log_multiplier50_stroke"]-res["stroke"]["mult"])<1e-12
# direction check on the share: shrinking the predicted lifelong effect (denominator) must move the share away from zero
P=O["primary_OR_treated_as_HR"]
for k in ["gwas_case_fraction_conversion","both_conversions","trial_rate_conversion_placebo"]:
    v=O[k]
    assert v["lifelong_effect"]>P["lifelong_effect"], k   # converting OR to RR reduces predicted benefit, so lifelong predicted HR rises toward 1
    assert abs(v["share"])>abs(P["share"]) and v["hi"]>P["hi"], k
print("AUDIT PASS: conversions shrink effects; GWAS-side and combined shares move away from zero; upper limits rise")

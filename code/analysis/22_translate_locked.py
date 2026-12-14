
# Locked translation of MR estimates into Lp(a)HORIZON predictions + forecasts (v1.1)
import numpy as np, pandas as pd, json, os
from scipy import stats, integrate, optimize
A="/workspace/lpa-horizon/v4build/analysis/"; L=A+"locked/"
rng=np.random.default_rng(20261213); N=200_000
MR=pd.read_csv(L+"mr_results_locked.tsv",sep="\t")
MV=pd.read_csv(L+"mvmr_results.tsv",sep="\t") if os.path.exists(L+"mvmr_results.tsv") else None
def pick(o,s="cisLPA_r2<0.01",m="IVW (MRE)"):
    r=MR[(MR.outcome==o)&(MR.set==s)&(MR.method==m)].iloc[0]; return float(r.beta_per_nmol),float(r.se)
def ci_se(lo,hi): return (np.log(hi)-np.log(lo))/3.92
# ---------- trial facts (primary sources: Cho et al., NEJM 2026 [NEJMoa2610159]; Nissen et al., NEJM Evid 2026) ----------
OBS={"MACE":(1.02,0.90,1.15),"Coronary composite":(0.97,0.85,1.12),"MI":(0.99,0.82,1.18),"Stroke":(1.06,0.82,1.37),
     "Urgent coronary revascularization":(1.04,0.80,1.36),"CV death":(0.93,0.73,1.19),"On-treatment MACE":(0.98,0.85,1.12),"Lp(a) >=90 mg/dL subgroup MACE":(1.00,0.87,1.15)}
SE_T=ci_se(0.90,1.15); T=4.7
# component event counts as REPORTED in NEJM 2026 Table 2 (pelacarsen + placebo; a patient can contribute to more than one component)
COMPEV={"MI":(227,230),"Stroke":(119,113),"Urgent coronary revascularization":(108,104),"CV death":(124,134)}
comp={k:float(sum(v)) for k,v in COMPEV.items()}
W={k:v/sum(comp.values()) for k,v in comp.items()}
CVD_CORONARY_SHARE=0.5
# ---------- exposure scenarios (placebo-adjusted nmol/L difference experienced on average) ----------
D12=233.4-64.4   # 169.0: between-group difference of 12-month median Lp(a) (NEJM 2026 Results text/Fig 1A)
DTA=161.2-17.1   # 144.1: time-averaged change from baseline, arithmetic (NEJM 2026 Table 2); 95% CI -146.9 to -141.3
DTA_SE=(146.9-141.3)/3.92
DGEO=164.2       # geometric time-averaged postbaseline difference 229.4 vs 65.2 (NEJM 2026 Table 2); 95% CI 159.4-169.0
DTAd=rng.normal(DTA,DTA_SE,N)
def weib_frac(k,d=0.351,T=4.7):
    eta=T/(-np.log(1-d))**(1/k); return integrate.quad(lambda t: np.exp(-(t/eta)**k),0,T)[0]/T
kexp=optimize.brentq(lambda k:(4.0*(1-0.351*k))-(3.5*(1-0.183*k)),0,1.5)  # time lost per discontinuer, from mean exposure 3.5 vs 4.0 y
Fpot=4.0/(1-0.183*kexp); f_exp=3.5/Fpot
EXPO={"Primary: time-averaged ITT difference (144.1 nmol/L)":DTA,
 "Geometric time-averaged post-baseline difference (164.2 nmol/L)":DGEO,
 "On treatment, no discontinuation (169.0 x 1.00)":D12,
 "AE-driven stops only, 20.6%, even timing":D12*(1-0.206/2),
 "Any-reason stops 35.1%, even timing":D12*(1-0.351/2),
 "35.1%, constant hazard":D12*weib_frac(1.0),
 "35.1%, front-loaded (Weibull k=0.5)":D12*weib_frac(0.5),
 "35.1%, back-loaded (Weibull k=2)":D12*weib_frac(2.0),
 f"Exposure-derived (3.5 vs 4.0 y mean exposure; f={f_exp:.2f})":D12*f_exp,
 "Worst case: all 35.1% stop at day 1":D12*(1-0.351)}
# ---------- scaling (fraction of lifelong genetic effect expressed in trial) ----------
LN_CTT=np.log(0.78); SE_CTT=ci_se(0.76,0.80)
LN_GEN=3.867*np.log(0.855); SE_GEN=3.867*ci_se(0.818,0.893)
def ratio(model,T=4.7,age=60.0):
    if model=="Lifelong (no scaling)": return np.ones(N)
    if model=="LDL rule, Burgess 2018 x CTT (primary)": return rng.normal(LN_CTT,SE_CTT,N)/rng.normal(LN_GEN,SE_GEN,N)
    if model=="LDL rule, Ference 2012 x CTT":   # Ference 2012: 54.5% (48.8%-59.5%) lower CHD risk per mmol/L; separate generator keeps the main random stream unchanged
        rf=np.random.default_rng(20261218); return rf.normal(LN_CTT,SE_CTT,N)/rf.normal(np.log(1-0.545),(np.log(1-0.488)-np.log(1-0.595))/3.92,N)
    if model=="Cumulative exposure": return np.full(N,(T/2)/age)
MODELS=["Lifelong (no scaling)","LDL rule, Burgess 2018 x CTT (primary)","LDL rule, Ference 2012 x CTT","Cumulative exposure"]
def draws(b,se): return rng.normal(b,se,N)
def mace_ln(bc,bs,delta,r,w=W,share=CVD_CORONARY_SHARE,bmi=None):
    bmi=bc if bmi is None else bmi
    eff=w["MI"]*bmi+w["Urgent coronary revascularization"]*bc+w["Stroke"]*bs+w["CV death"]*share*bc
    return -(eff*delta*r)
def summ(ln,obs=None,se_trial=SE_T):
    d=dict(pred_HR=np.exp(np.median(ln)),lo=np.exp(np.percentile(ln,2.5)),hi=np.exp(np.percentile(ln,97.5)),
           power=stats.norm.cdf(abs(np.median(ln))/se_trial-1.96)+stats.norm.cdf(-abs(np.median(ln))/se_trial-1.96))
    if obs:
        so=ci_se(obs[1],obs[2]); z=(np.log(obs[0])-np.median(ln))/np.sqrt(so**2+np.var(ln)); d["p_consistency"]=2*(1-stats.norm.cdf(abs(z)))
    return d
bC,sC=pick("FinnGen_I9_CHD"); bS,sS=pick("FinnGen_I9_STR"); bM,sM=pick("FinnGen_I9_MI_STRICT"); bA,sA=pick("Aragam2022_CAD")
dC,dS=draws(bC,sC),draws(bS,sS)
R0=ratio("LDL rule, Burgess 2018 x CTT (primary)")
rows=[]
def add(group,label,ln,obs_key="MACE",se_trial=SE_T):
    rows.append(dict(group=group,scenario=label,compare_to=obs_key,**summ(ln,OBS[obs_key],se_trial)))
# PRIMARY
lnP=mace_ln(dC,dS,DTAd,R0); add("Primary","4-point MACE; FinnGen CHD+stroke IVW; LDL rule; 144.1 nmol/L",lnP)
lnCor=-(dC*DTAd*R0); add("Secondary endpoint","Coronary composite; FinnGen CHD IVW; LDL rule; 144.1 nmol/L",lnCor,"Coronary composite")
add("Secondary endpoint","Stroke; FinnGen stroke IVW; LDL rule; 144.1 nmol/L",-(dS*DTAd*R0),"Stroke")
add("Secondary endpoint","Myocardial infarction; FinnGen MI IVW; LDL rule; 144.1 nmol/L",-(draws(bM,sM)*DTAd*R0),"MI")
add("Secondary endpoint","On-treatment MACE; 169.0 nmol/L, no discontinuation",mace_ln(dC,dS,D12,R0),"On-treatment MACE")
# scaling sensitivity
for m in MODELS:
    if "primary" in m: continue
    add("Sensitivity: scaling model",m,mace_ln(dC,dS,DTAd,ratio(m)))
# protocol section 4.1 rule of thumb: ~20% relative risk reduction per 70-80 mg/dL (midpoint 75), applied linearly to the delivered reduction (1 mg/dL = 2.17 nmol/L, NEJM Table 1 medians)
add("Sensitivity: scaling model","Protocol 4.1 rule of thumb (20% per 75 mg/dL, linear)",np.log(0.80)*DTAd/(75*235.6/108.4))
# exposure / discontinuation sensitivity
for k,v in EXPO.items():
    if k.startswith("Primary"): continue
    add("Sensitivity: discontinuation and exposure",k,mace_ln(dC,dS,v,R0))
# genetic input sensitivity (replace coronary estimate; stroke kept unless noted)
alt={"Weighted median":("cisLPA_r2<0.01","Weighted median"),"MR-Egger":("cisLPA_r2<0.01","MR-Egger"),"LD-corrected IVW (top 40, r2<0.2)":("cisLPA_top40_r2<0.2_LDcorrected","Correlated IVW (GLS)"),
     "IVW, r2<0.1 (280 variants)":("cisLPA_r2<0.1","IVW (MRE)"),"IVW, Q-outliers removed":("cisLPA_r2<0.01_Q-outliers-removed","IVW (MRE)"),"IVW, Cook's-distance outliers removed":("cisLPA_r2<0.01_Cook-outliers-removed","IVW (MRE)")}
for lab,(s,m) in alt.items():
    b1,s1=pick("FinnGen_I9_CHD",s,m); b2,s2=pick("FinnGen_I9_STR",s,m)
    add("Sensitivity: MR method",lab,mace_ln(draws(b1,s1),draws(b2,s2),DTAd,R0))
add("Sensitivity: genetic source","MI component from FinnGen MI (strict)",mace_ln(dC,dS,DTAd,R0,bmi=draws(bM,sM)))
add("Sensitivity: genetic source","Aragam 2022 CAD for coronary components (UK Biobank overlap)",mace_ln(draws(bA,sA),dS,DTAd,R0))
NMOL_PER_MGDL=235.6/108.4   # 2.17 nmol/L per mg/dL, from HORIZON Table 1 baseline medians
bB=-np.log(0.942)/(10*NMOL_PER_MGDL); sB=ci_se(0.933,0.951)/(10*NMOL_PER_MGDL)
add("Sensitivity: genetic source","Burgess 2018 published coronary estimate",mace_ln(draws(bB,sB),dS,DTAd,R0))
if MV is not None:
    for _,r in MV[(MV.exposure=="Lp(a)")&(MV.model.isin(["apoB","LDL-C"]))].iterrows():
        if r.outcome=="FinnGen_I9_CHD":
            rs=MV[(MV.exposure=="Lp(a)")&(MV.outcome=="FinnGen_I9_STR")&(MV.model==r.model)].iloc[0]
            add("Sensitivity: MR method",f"Multivariable MR, Lp(a) adjusted for {r.model}",mace_ln(draws(r.b,r.se),draws(rs.b,rs.se),DTAd,R0))
for sh in [0.0,1.0]:
    add("Sensitivity: endpoint weighting",f"CV-death coronary share {sh:.0%}",mace_ln(dC,dS,DTAd,R0,share=sh))
add("Sensitivity: endpoint weighting","Equal component weights",mace_ln(dC,dS,DTAd,R0,w={k:0.25 for k in W}))
add("Sensitivity: endpoint weighting","Coronary-only MR applied to all MACE (v1.0 approach)",-(dC*DTAd*R0))
TR=pd.DataFrame(rows); TR.to_csv(L+"translation_locked.tsv",sep="\t",index=False)
# ---------- reversibility (carry-over) analysis ----------
lnLife=mace_ln(dC,dS,DTAd,np.ones(N)); Lmed=np.median(lnLife)
bound_mace=np.log(OBS["MACE"][1])/Lmed; bound_cor=np.log(OBS["Coronary composite"][1])/np.median(-(dC*DTAd))
lnObs=rng.normal(np.log(1.02),SE_T,N); rho=lnObs/lnLife
rho_ci=np.percentile(rho,[2.5,50,97.5])
ldl_ratio=float(np.median(R0))
# delta needed for HR 0.80 with primary model, full adherence
need80=np.log(0.805)/mace_ln(bC,bS,1.0,ldl_ratio)
curve=pd.DataFrame({"fraction":np.linspace(0,1,101)})
pc=[np.exp(np.percentile(lnLife*f,[2.5,50,97.5])) for f in curve.fraction]
curve["lo"],curve["med"],curve["hi"]=np.array(pc).T
curve.to_csv(L+"reversibility_curve.tsv",sep="\t",index=False)
REV=dict(lifelong_pred_HR=float(np.exp(Lmed)),lifelong_lo=float(np.exp(np.percentile(lnLife,2.5))),lifelong_hi=float(np.exp(np.percentile(lnLife,97.5))),
    ldl_rule_fraction=ldl_ratio,max_fraction_MACE=float(bound_mace),max_fraction_coronary=float(bound_cor),
    rho_hat=float(rho_ci[1]),rho_lo=float(rho_ci[0]),rho_hi=float(rho_ci[2]),P_rho_ge_ldl=float(np.mean(rho>=ldl_ratio)),
    delta_needed_HR080_full_adherence=float(need80),weights=W,component_events=comp,f_exposure=float(f_exp),k_timelost=float(kexp),
    expo={k:float(v) for k,v in EXPO.items()},trial_SE=float(SE_T),mde80=float(np.exp(-(1.96+0.84)*SE_T)))
# ---------- forecasts ----------
def forecast(name,base,red,f_adh,T,events,endpoint,age=60.0,obs_se=None):
    delta=base*red*f_adh; se=2/np.sqrt(events); out=[]
    for mlabel,r in [("LDL rule (rho=0.41)",R0),("Half of LDL rule (rho=0.20)",R0/2),("No short-term effect (rho=0)",np.zeros(N)),("Cumulative exposure",ratio("Cumulative exposure",T,age)),("Lifelong (no scaling)",np.ones(N))]:
        if endpoint=="coronary": ln=-(dC*delta*r)
        else: ln=mace_ln(dC,dS,delta,r)
        med=np.median(ln); pw=stats.norm.cdf(-med/se-1.96)+(1-stats.norm.cdf(-med/se+1.96))
        out.append(dict(trial=name,model=mlabel,delta_nmol=delta,events=events,pred_HR=np.exp(med),lo=np.exp(np.percentile(ln,2.5)),hi=np.exp(np.percentile(ln,97.5)),
                        power=pw,P_true_HR_lt_090=float(np.mean(np.exp(ln)<0.90))))
    return out
FC=[]
ev_o=7297*(1-np.exp(-0.025*4.0)); ev_a=15600*(1-np.exp(-0.020*3.5))
FC+=forecast("OCEAN(a)-Outcomes (olpasiran)",290,0.95,0.90,4.0,ev_o,"coronary")
FC+=forecast("ACCLAIM-Lp(a) (lepodisiran)",250,0.94,0.90,3.5,ev_a,"mace")
FCd=pd.DataFrame(FC); FCd.to_csv(L+"forecasts.tsv",sep="\t",index=False)
# sensitivity of forecasts to baseline Lp(a), event count and adherence (LDL rule and cumulative-exposure model)
fs=[]
for nm,base0,red,T0,ev0,ep in [("OCEAN(a)-Outcomes",290,0.95,4.0,ev_o,"coronary"),("ACCLAIM-Lp(a)",250,0.94,3.5,ev_a,"mace")]:
    for mname in ["LDL rule (rho=0.41)","Cumulative exposure"]:
        rr=R0 if mname.startswith("LDL") else ratio("Cumulative exposure",T0,60.0)
        for base in [base0-40,base0,base0+40]:
            for ev in [ev0*0.75,ev0,ev0*1.25]:
                for fa in [0.75,0.90,1.00]:
                    d_=base*red*fa; ln=-(dC*d_*rr) if ep=="coronary" else mace_ln(dC,dS,d_,rr)
                    fs.append(dict(trial=nm,model=mname,baseline=base,events=round(ev),adherence=fa,pred_HR=np.exp(np.median(ln)),power=stats.norm.cdf(-np.median(ln)/(2/np.sqrt(ev))-1.96)+(1-stats.norm.cdf(-np.median(ln)/(2/np.sqrt(ev))+1.96))))
pd.DataFrame(fs).to_csv(L+"forecast_sensitivity.tsv",sep="\t",index=False)
REV["forecast_events"]={"OCEAN":ev_o,"ACCLAIM":ev_a}
json.dump(REV,open(L+"reversibility.json","w"),indent=1,default=float)
pd.set_option("display.width",250); pd.set_option("display.max_colwidth",75)
print(TR.to_string(index=False,float_format=lambda x:f"{x:.3f}"))
print(json.dumps(REV,indent=1,default=float))
print(FCd.to_string(index=False,float_format=lambda x:f"{x:.3f}"))
print(pd.DataFrame(fs).groupby(["trial","model"])[["pred_HR","power"]].agg(["min","max"]))

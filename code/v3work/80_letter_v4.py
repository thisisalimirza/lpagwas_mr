exec(open("/workspace/lpa-horizon/v4build/v3work/v3_common.py").read())
V4J=json.load(open(X+"v4_mr_endpoint.json")); EW4=pd.read_csv(X+"v4_endpoint_weight_bounds.tsv",sep="\t")
ISP=NEW["ischemic_primary"]; REPO="https://github.com/thisisalimirza/lpagwas_mr"
GL=V4J["ld_aware_ivw_68"]["FinnGen_I9_CHD"]["OR50"][0]; PRc=V4J["mr_presso"]["FinnGen_I9_CHD"]["OR50_corrected"][0]
alt_or=[WM.OR_per50,EG.OR_per50,GL,PRc]; ALT_LO,ALT_HI=min(alt_or),max(alt_or)
EWB=EW4.iloc[1:]; EB_LO,EB_HI=EWB.fraction_est_hi.min(),EWB.fraction_est_hi.max()
body=[
("",f"Lipoprotein(a) [Lp(a)] levels are largely genetically determined, and genetic studies support a causal role in coronary heart disease.^[2] In Lp(a)HORIZON (8,322 patients), pelacarsen lowered Lp(a) by 77.7 percentage points more than placebo at 12 months, but major adverse cardiovascular events (MACE) were not significantly reduced (hazard ratio [HR] 1.02, 95% CI 0.90–1.15; P=0.76).^[1] We used Mendelian randomization (MR) to estimate the benefit genetics predicts for this Lp(a) lowering and how much of the lifelong genetic effect the trial result allows."),
("Methods",f"We combined UK Biobank Lp(a) associations (n=273,896) with FinnGen release 12 associations for coronary heart disease (56,650 cases) and stroke (34,110 cases),^[4] using 68 independent LPA-region variants (r²<0.01; minimum F-statistic {DGc.minF:.0f}) and inverse-variance weighted estimation with multiplicative random effects. Estimates were applied to the trial's time-averaged placebo-adjusted Lp(a) difference, 144.1 nmol/L,^[1] with coronary and stroke estimates weighted by each MACE component's share of reported events; half of cardiovascular deaths took the coronary estimate. Lifelong effects were scaled to the 4.7-year trial by 0.41, the ratio of the LDL cholesterol effect in randomized trials of about 5 years^[5] to the lifelong genetic LDL cholesterol effect.^[2] HRs were compared by two-sided z tests combining both uncertainties. The trial's power calculation assumed an overall HR of 0.805;^[1] all analyses were specified after the trial result was known. An AI assistant (see Acknowledgments) wrote and ran the analysis code under the author's review."),
("Results",f"Each 50 nmol/L higher genetically predicted Lp(a) was associated with higher odds of coronary heart disease (odds ratio {CHD.OR_per50:.2f}, 95% CI {CHD.OR_per50_lo:.2f}–{CHD.OR_per50_hi:.2f}) and stroke ({STR.OR_per50:.2f}, {STR.OR_per50_lo:.2f}–{STR.OR_per50_hi:.2f}); weighted-median, MR-Egger, MR-PRESSO outlier-corrected and LD-aware estimates for coronary heart disease ranged from {ALT_LO:.2f} to {ALT_HI:.2f}."),
("",f"The observed HR differed from the power-calculation assumption ({pp(P_DES)}); its lower confidence limit, 0.90, lies above 0.805. The full lifelong genetic effect predicted HR {LIFE.pred_HR:.2f} ({LIFE.lo:.2f}–{LIFE.hi:.2f}; {pp(LIFE.p_consistency)} vs observed). The observed HR corresponds to a share of {sg(REV['rho_hat'])} (95% CI {sg(REV['rho_lo'])} to {REV['rho_hi']:.2f}) of the lifelong effect. The upper limit, about {REV['rho_hi']*100:.0f}%, compares with {DFRAC*100:.0f}% implied by the design assumption (Figure, B). Across {EX['n_fraction_specs']} alternative specifications, the upper limit ranged from {FE_LO:.2f} to {FE_HI:.2f}, below the design share ({DFR_LO:.2f}–{DFR_HI:.2f})."),
("",f"With the 0.41 share, genetics predicted HR {hrci(P)} (Figure, A); the observed HR was not significantly different ({pp(P.p_consistency)}), but estimated power for this effect was {P.power*100:.0f}%. With a share estimated from LDL cholesterol genetics in the same FinnGen data ({OWNR.rho:.2f}, {OWNR.rho_lo:.2f}–{OWNR.rho_hi:.2f}), the predicted HR, {OWNP.pred_HR:.2f} ({OWNP.lo:.2f}–{OWNP.hi:.2f}), differed from the observed HR ({pp(OWNP.p_vs_observed)}). Extended trial analyses gave an on-treatment HR of 0.98 (0.85–1.12) and a total-events rate ratio of 1.00 (0.87–1.14).^[3]"),
("Discussion",f"Conditional on the genetic estimates, endpoint mapping and time-scaling assumption, the trial result is incompatible with the benefit assumed in its design and with the full lifelong genetic effect. The largest share it allows (about {REV['rho_hi']*100:.0f}%) is close to the LDL-based share of 0.41 and at the lower end of the share estimated from the same outcome data ({OWNR.rho_lo:.2f}–{OWNR.rho_hi:.2f}), so the trial cannot distinguish the modest benefit predicted at 0.41 from no benefit."),
("",f"Limitations are the post hoc specification; scaling borrowed from LDL cholesterol; component weights from reported counts, which overlap (first-event bounds gave upper limits of {EB_LO*100:.0f}%–{EB_HI*100:.0f}%); a stroke outcome that included hemorrhagic stroke; European-ancestry data; a UK Biobank assay that did not report values above 189 nmol/L; and odds ratios treated as hazard ratios.")]
refs=[
"Cho L, Nicholls SJ, Frndak S, et al. Pelacarsen and cardiovascular outcomes in patients with high lipoprotein(a). N Engl J Med. Published online November 7, 2026. doi:10.1056/NEJMoa2610159",
"Burgess S, Ference BA, Staley JR, et al. Association of LPA variants with risk of coronary disease and the implications for lipoprotein(a)-lowering therapies: a Mendelian randomization analysis. JAMA Cardiol. 2018;3:619-627. doi:10.1001/jamacardio.2018.1470",
"Nissen SE, Cho L, Frndak S, et al. Extended analyses of pelacarsen and cardiovascular outcomes in patients with high lipoprotein(a). NEJM Evid. 2026;5(12). doi:10.1056/EVIDoa2600373",
"Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. Nature. 2023;613:508-518. doi:10.1038/s41586-022-05473-8",
"Cholesterol Treatment Trialists' (CTT) Collaboration. Efficacy and safety of more intensive lowering of LDL cholesterol: a meta-analysis of data from 170,000 participants in 26 randomised trials. Lancet. 2010;376:1670-1681. doi:10.1016/S0140-6736(10)61350-5"]
legend=("Figure. Observed and genetically predicted effects of pelacarsen in Lp(a)HORIZON.",
 f"A, MACE hazard ratios (log scale): the observed trial result, the genetic prediction at 41% of the lifelong effect, the hazard ratio assumed in the trial's power calculation (0.805), and the prediction with the full lifelong effect. Bars are 95% confidence intervals (observed) or 95% intervals from 200,000 Monte Carlo draws (predictions). B, Predicted hazard ratio (blue line, 95% interval) by share of the lifelong genetic effect expressed during the trial. Black line and grey band, observed hazard ratio and 95% confidence interval; dashed lines, the LDL-based share (41%) and the share implied by the design assumption ({DFRAC*100:.0f}%). Shares above {REV['rho_hi']*100:.0f}%, the upper 95% confidence limit of the estimated share, are shaded.")
txt=" ".join(t for _,t in body)
wc=words(txt); wch=wc+sum(words(h) for h,_ in body if h); lw=words(legend[0])+words(legend[1])
art=[("Data and code availability: ",f"Public summary statistics: UK Biobank Lp(a) (Neale Lab, http://www.nealelab.is/uk-biobank) and FinnGen release 12 (https://www.finngen.fi/en/access_results). Code, derived tables and a technical report with the sensitivity analyses: {REPO}."),
 ("Ethics: ","Only public, de-identified summary statistics were used; institutional review board review was not required."),
 ("Acknowledgments: ","We want to acknowledge the participants and investigators of the FinnGen study. This research used UK Biobank summary statistics generated by the Neale Lab (application 31063) and the 1000 Genomes Project. An AI assistant, Claude Opus 5.5, wrote and ran the analysis code, produced the figure, checked the statistics and drafted the text. The author reviewed all code, outputs and text and takes full responsibility for the content; the assistant is not an author."),
 ("Sources of Funding: ","None."),("Disclosures: ","None.")]
aw=sum(words(a)+words(b) for a,b in art)
total=wch+lw+aw
assert total<=800, ("over 800",total)
d=new_doc(11)
para(d,"Research Letter",size=10,italic=True)
p=para(d,TITLE,size=14); p.runs[0].bold=True
para(d,"Ali Mirza, B.S.",space_after=0)
para(d,"University of Connecticut School of Medicine, Farmington, CT, USA",italic=True)
para(d,"Correspondence: Ali Mirza, B.S., University of Connecticut School of Medicine, 263 Farmington Avenue, Farmington, CT 06030, USA.",size=9)
para(d,f"Word count: {total} (text with section headings {wch}, figure legend {lw}, Article Information {aw}); {wc} words of text without headings. Figure: 1 (two panels). References: {len(refs)}. No abstract. No supplemental material.",size=9,italic=True)
para(d,"Key words: lipoprotein(a); Mendelian randomization; pelacarsen; clinical trials; FinnGen",size=9)
for h,t in body:
    if h: d.add_heading(h,level=2)
    para(d,t)
d.add_heading("Article Information",level=2)
for a,b in art: para(d,b,bold_lead=a)
d.add_heading("References",level=2)
for i,r in enumerate(refs,1): para(d,f"{i}. {r}",size=9.5,space_after=2)
from docx.enum.section import WD_ORIENT, WD_SECTION
_fs=d.add_section(WD_SECTION.NEW_PAGE)
_fs.orientation=WD_ORIENT.LANDSCAPE
_fs.page_width,_fs.page_height=Inches(11),Inches(8.5)
for _m in ["top_margin","bottom_margin","left_margin","right_margin"]: setattr(_fs,_m,Inches(0.5))
figure(d,"Figure1_main_readable",10.0)
para(d,legend[1],bold_lead=legend[0]+" ",size=9)
out=V3+"Research_letter_CircGenomPrecisMed_LpaHORIZON_MR_v4.docx"
d.save(out); set_props(out); to_pdf(out)
json.dump(dict(words=wc,words_with_headings=wch,legend_words=lw,text_plus_legend=wch+lw,article_information_words=aw,total_words=total,refs=len(refs)),open(V3+"counts_letter.json","w"),indent=1)
print("v4 words",wc,"with headings",wch,"legend",lw,"article info",aw,"TOTAL",total)

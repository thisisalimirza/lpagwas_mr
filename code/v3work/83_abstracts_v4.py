exec(open("/workspace/lpa-horizon/v4build/v3work/v3_common.py").read())
import textwrap
REPO="https://github.com/thisisalimirza/lpagwas_mr"
nla_title="Genetically Predicted Versus Observed Effect of Pelacarsen in Lp(a)HORIZON: A Mendelian Randomization Analysis"
nla=[("Background/Synopsis",
 "Lipoprotein(a) [Lp(a)] levels are largely genetically determined, and genetic studies support a causal role for Lp(a) in coronary disease. In Lp(a)HORIZON, pelacarsen lowered Lp(a) by 77.7 percentage points more than placebo at 12 months, but major adverse cardiovascular events (MACE) were not significantly reduced (hazard ratio [HR] 1.02, 95% CI 0.90–1.15)."),
("Objective/Purpose",
 "To estimate the benefit that genetics predicts for the Lp(a) lowering achieved, compare it with the observed result, and estimate how much of the lifelong genetic effect the trial result allows."),
("Methods",
 f"Two-sample Mendelian randomization used UK Biobank Lp(a) associations (n=273,896) and FinnGen release 12 coronary heart disease and stroke associations at 68 independent LPA-region variants. Estimates were weighted by MACE composition, applied to the trial's time-averaged placebo-adjusted Lp(a) difference (144.1 nmol/L) and scaled by 0.41, the fraction of the lifelong genetic LDL cholesterol effect seen in trials of about 5 years. All analyses, including the comparison with the overall HR of 0.805 assumed in the trial's power calculation, were specified post hoc, after the trial result was known. Code: {REPO}."),
("Results",
 f"Per 50 nmol/L higher genetically predicted Lp(a), odds ratios were {CHD.OR_per50:.2f} (95% CI {CHD.OR_per50_lo:.2f}–{CHD.OR_per50_hi:.2f}) for coronary heart disease and {STR.OR_per50:.2f} ({STR.OR_per50_lo:.2f}–{STR.OR_per50_hi:.2f}) for stroke. The observed HR differed from the power-calculation assumption ({pp(P_DES)}), and its lower confidence limit of 0.90 lies above 0.805. The observed HR corresponds to a share of {sg(REV['rho_hat'])} (95% CI {sg(REV['rho_lo'])} to {REV['rho_hi']:.2f}) of the lifelong genetic effect; under the primary genetic and endpoint-weighting assumptions, the upper 95% confidence limit corresponds to approximately {REV['rho_hi']*100:.0f}% of that effect, against {DFRAC*100:.0f}% for the design assumption. With a 0.41 share, genetics predicted an HR of {P.pred_HR:.2f} (95% interval {P.lo:.2f}–{P.hi:.2f}), not significantly different from the observed HR ({pp(P.p_consistency)}; estimated power {P.power*100:.0f}%). With a share of {OWNR.rho:.2f} estimated from LDL cholesterol genetics in the same outcome data, the predicted HR ({OWNP.pred_HR:.2f}) differed from the observed HR ({pp(OWNP.p_vs_observed)}). In extended trial analyses, the on-treatment HR was 0.98 (0.85–1.12)."),
("Conclusion",
 "Conditional on the genetic estimates, endpoint mapping and time-scaling assumptions, the 4.7-year trial result is incompatible with the benefit assumed in its design, and the largest share of the lifelong genetic effect it allows is close to the LDL-based share of 0.41. The trial cannot distinguish the modest benefit predicted at that share from no benefit.")]
nla_body=" ".join(h+": "+t for h,t in nla)
nla_count=dict(title=words(nla_title),body_with_headings=words(nla_body),body_only=sum(words(t) for _,t in nla))
nla_count["total_with_title"]=nla_count["title"]+nla_count["body_with_headings"]
d=new_doc(11)
para(d,nla_title,size=13).runs[0].bold=True
para(d,"Ali Mirza, B.S.",space_after=0); para(d,"University of Connecticut School of Medicine, Farmington, CT, USA",italic=True)
para(d,"Submission: National Lipid Association Scientific Sessions 2027 (Nashville, June 17–20, 2027); original research; category: lipoprotein(a) / genetics.",size=9,italic=True)
for h,t in nla: para(d,t,bold_lead=h+": ")
para(d,f"Word count: {nla_count['body_with_headings']} words including section headings ({nla_count['body_only']} without headings); title {nla_count['title']} words; total with title {nla_count['total_with_title']} (limit 400).",size=9,italic=True)
para(d,"Submission notes (not part of the abstract): generic drug names only; AI use must be disclosed on the form (analysis code and drafting were AI-assisted); financial disclosures: none; no co-authors listed; co-authors, if any, to be confirmed before submission; not an encore; the presenting author must register in person by March 12, 2027.",size=9,italic=True)
out=V3+"NLA2027_abstract_LpaHORIZON_MR.docx"; d.save(out); set_props(out); to_pdf(out)

esc_title="Genetically predicted versus observed effect of lipoprotein(a) lowering with pelacarsen on cardiovascular events: a mendelian randomization analysis of an outcome trial"
esc=[("Background",
 "Lipoprotein(a) [Lp(a)] levels are largely genetically determined, and genetic studies support a causal role for Lp(a) in coronary disease. In Lp(a)HORIZON, pelacarsen lowered Lp(a) by 77.7 percentage points more than placebo at 12 months, but major adverse cardiovascular events (MACE) were not significantly reduced (hazard ratio [HR] 1.02, 95% CI 0.90–1.15; P=0.76)."),
("Purpose","To estimate the benefit genetics predicts for the Lp(a) lowering achieved, compare it with the observed result, and estimate how much of the lifelong genetic effect the result allows."),
("Methods","Two-sample Mendelian randomization used UK Biobank Lp(a) associations (n=273,896) and FinnGen release 12 coronary heart disease and stroke associations at 68 independent LPA-region variants. Estimates were weighted by MACE composition, applied to the time-averaged placebo-adjusted Lp(a) difference (144.1 nmol/L) and scaled by 0.41, the fraction of the lifelong genetic LDL cholesterol effect seen in 5-year trials. All analyses were specified post hoc, after the trial result was known."),
("Results",f"Per 50 nmol/L higher genetically predicted Lp(a), odds ratios were {CHD.OR_per50:.2f} (95% CI {CHD.OR_per50_lo:.2f}–{CHD.OR_per50_hi:.2f}) for coronary heart disease and {STR.OR_per50:.2f} ({STR.OR_per50_lo:.2f}–{STR.OR_per50_hi:.2f}) for stroke. The observed HR differed from the overall HR of 0.805 assumed in the trial's power calculation ({pp(P_DES)}, post hoc). The unscaled lifelong prediction, HR {LIFE.pred_HR:.2f} ({LIFE.lo:.2f}–{LIFE.hi:.2f}), also differed from the observed HR ({pp(LIFE.p_consistency)}). The observed HR corresponds to a share of {sg(REV['rho_hat'])} (95% CI {sg(REV['rho_lo'])} to {REV['rho_hi']:.2f}) of the lifelong effect: under the primary genetic and endpoint-weighting assumptions, the upper 95% confidence limit corresponds to approximately {REV['rho_hi']*100:.0f}% of the lifelong genetic effect, against {DFRAC*100:.0f}% for the design assumption; across {EX['n_fraction_specs']} specifications it stayed below the design share. With a 0.41 share, genetics predicted HR {P.pred_HR:.2f} ({P.lo:.2f}–{P.hi:.2f}), not significantly different from the observed HR ({pp(P.p_consistency)}; power {P.power*100:.0f}%). With a share of {OWNR.rho:.2f} ({OWNR.rho_lo:.2f}–{OWNR.rho_hi:.2f}) from LDL cholesterol genetics in the same outcome data, the predicted HR, {OWNP.pred_HR:.2f}, differed from the observed HR ({pp(OWNP.p_vs_observed)})."),
("Conclusions","Conditional on the genetic estimates, endpoint mapping and time-scaling assumptions, the 4.7-year result is incompatible with the design assumption, and the largest share of the lifelong effect it allows is close to the LDL-based share of 0.41. The trial cannot distinguish the modest benefit predicted at that share from no benefit.")]
esc_body="\n".join(h+": "+t for h,t in esc)
def lines(width): return sum(len(textwrap.wrap(h+": "+t,width)) for h,t in esc)
esc_count=dict(title_chars=len(esc_title),body_chars_with_headings=len(esc_body),body_chars_text_only=sum(len(t) for _,t in esc),
  lines_at_86=lines(86),lines_at_80=lines(80),lines_at_75=lines(75))
d=new_doc(11)
p=para(d,esc_title,size=13); p.runs[0].bold=True
para(d,"Ali Mirza, B.S.",space_after=0); para(d,"University of Connecticut School of Medicine, Farmington, CT, USA",italic=True)
para(d,"Submission: ESC Congress 2027 (Milan, August 27–30, 2027). Use only if the NLA abstract is not accepted; the two must not be under consideration at the same time.",size=9,italic=True)
for h,t in esc: para(d,t,bold_lead=h+": ")
para(d,f"Character count (with spaces): body {esc_count['body_chars_with_headings']:,} including section headings ({esc_count['body_chars_text_only']:,} text only); limit 3,000 characters or 35 lines. Line estimate (each section starting on a new line): {esc_count['lines_at_86']} lines at 86 characters per line (3,000/35), {esc_count['lines_at_80']} at 80 and {esc_count['lines_at_75']} at 75. Title {esc_count['title_chars']} characters (limit 200). Confirm the size percentage in the ESC system preview before submitting.",size=9,italic=True)
out=V3+"ESC2027_abstract_LpaHORIZON_MR.docx"; d.save(out); set_props(out); to_pdf(out)
L=json.load(open(V3+"counts_letter.json"))
json.dump(dict(nla=nla_count,esc=esc_count,letter_v4=L),open(V3+"counts.json","w"),indent=1)
print(nla_count, esc_count, L)


exec(open("/workspace/lpa-horizon/v4build/v3work/v3_common.py").read())
import json, re
VV="/workspace/lpa-horizon/v4build/valid/out/"
CRF=json.load(open(VV+"crossref_check.json")); UC=json.load(open(VV+"url_check.json"))
rows=[]; nok=0
for c in CRF:
    ref=c["ref"]; ok=[]
    fa=ref.split(",")[0].split(" ")[0].replace("’","'")
    au=[a.replace("’","'") for a in c["authors"]]
    a_ok = any(fa.lower().startswith(a.split(" ")[0].lower()[:5]) for a in au) or ("Cholesterol" in fa and "Cholesterol" in au[0])
    y=str(c["year"][0]); y_ok = (y in ref) or (bool(c.get("print")) and str(c["print"][0]) in ref)
    v_ok = (c.get("volume") is None) or (f";{c['volume']}" in ref)
    pg=str(c.get("page") or ""); p_ok = (not pg) or pg.split("-")[0] in ref
    allok=a_ok and y_ok and v_ok and p_ok; nok+=allok
    note=""
    if c["doi"]=="10.1038/ng.3406": note="Crossref lists consortia first; the article byline begins Bulik-Sullivan B."
    if c["doi"]=="10.1056/NEJMoa2610159": note="Online-first (Nov 7, 2026); no volume/pages assigned yet."
    if c["doi"]=="10.1056/EVIDoa2600373": note="Vol 5, issue 12; no page numbers assigned."
    if c["doi"]=="10.1002/sim.6835": note="Online Dec 2015; print issue 2016, as cited."
    rows.append([", ".join(sorted(set(c["docs"]))),c["doi"],f"{au[0]} {'et al.' if len(au)>1 else ''}; {'-'.join(str(x) for x in c['year'])}; {c.get('journal')} {c.get('volume') or ''}{('('+str(c.get('issue'))+')') if c.get('issue') else ''}:{pg}","Yes" if allok else "CHECK",note])
d=new_doc(10.5)
p=para(d,"Administrative Verification Report",size=15); p.runs[0].bold=True
para(d,"Lp(a)HORIZON Mendelian randomization letter, NLA and ESC abstracts, and technical report",size=12)
para(d,"Ali Mirza, B.S. — checked December 13, 2026 (ET). Sources were opened on that date; URLs are listed with each finding.",italic=True)
d.add_heading("Summary",level=1)
para(d,f"References: {len(CRF)} distinct DOIs cited in the letter and technical report all resolve, and authors, year, journal, volume and pages agree with the Crossref record for {nok} of {len(CRF)} ({'all' if nok==len(CRF) else 'see table'}). Source data: every data URL, GWAS Catalog accession and trial registration resolves and matches its description. Repository: public without login; tags v1.0 and v1.1 are visible and v1.1 points to commit 5f60957. Submission rules: no conflict with the plan (NLA first; ESC only if NLA does not accept; then the letter), with three heads-ups listed under Findings to act on. The AHA research-letter, prior-publication and AI-guidance pages were opened in a browser on this date; the letter complies with each.",size=10)
d.add_heading("Findings to act on",level=1)
for t in [
"AHA prior-abstract rule. The AHA Prior Publication Policy (updated January 2023) says that for work published or submitted as an abstract, (1) the published or submitted abstract must accompany the submitted manuscript, (2) the abstract cannot itself have been referenced in MEDLINE or PubMed, and (3) the potentially overlapping work, with a separate explanation of the nature of any possible overlap, must accompany the submitted manuscript. NLA abstracts from registered presenters are published (Journal of Clinical Lipidology). Submit the letter with the NLA abstract attached, ideally before the NLA abstracts appear in print, together with the Overlap_statement prepared in 01_Submission_letter. Source: https://www.ahajournals.org/prior-publication-policy (opened in a browser December 13, 2026).",
"ESC requires UK English. The ESC rules say abstracts must use UK English spelling; the two US spellings in the ESC abstract (randomization) were changed to randomisation. The ESC rules page still shows the 2026 rules (the 2027 Call for Science opens mid-December), so recheck it when the 2027 version is posted. Source: https://www.escardio.org/Congresses-Events/ESC-Congress/Call-for-Science/Abstract-submission-rules.",
"OSF forecast registration. The Prior Publication Policy does not mention registrations, but it asks authors to enclose any and all other work potentially overlapping in the conceptual approach. The forecast registration uses the same Mendelian randomization framework, so it is enclosed with the letter as Attachment 2 and described in the Overlap_statement, whether or not it is public by then. Preprints are acceptable if declared, with their DOI.",
]:
    para(d,t,size=10)
d.add_heading("(a) References",level=1)
table(d,["Cited in","DOI","Crossref record (first author; date; journal vol(issue):pages)","Matches citation","Note"],rows,widths=[0.9,1.4,2.6,0.6,1.4],size=6.8)
para(d,"Source: https://api.crossref.org/works/<DOI> for each DOI. The letter's 5 references are a subset of the technical report's 21. The NLA and ESC abstracts cite no references (the repository URL only).",size=8.5)
d.add_heading("(b) Source data and registrations",level=1)
lab={"GWAS Catalog GCST90132314 (Aragam CAD)":"GWAS Catalog GCST90132314: coronary artery disease, 181,522 cases and 984,168 controls of European ancestry (Aragam 2022; PMID 36474045)","GWAS Catalog GCST90104540 (GIGASTROKE IS EUR)":"GWAS Catalog GCST90104540: ischemic stroke, 62,100 cases and 1,234,808 controls of European ancestry (GIGASTROKE; PMID 36180795)","GWAS Catalog GCST006908 (MEGASTROKE IS EUR)":"GWAS Catalog GCST006908: ischemic stroke, 34,217 cases and 406,111 controls of European ancestry (MEGASTROKE; PMID 29531354)"}
dr=[]
for u in UC:
    if "Repo" in u["n"]: continue
    st=u["status"]; nm=u["n"]
    if nm.startswith("GWAS Catalog"):
        acc=nm.split()[2]; dr.append([lab[nm],f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}","200"])
    else: dr.append([nm+(": "+u.get("info","")[:120] if u.get("info") else ""),u["u"],str(st)])
table(d,["Item","URL","HTTP status"],dr,widths=[3.3,2.9,0.6],size=7)
para(d,"The GWAS Catalog legacy REST endpoint now returns a retirement notice; the v2 endpoint above returned the study records. Case and control counts match those stated in the technical report.",size=8.5)
d.add_heading("(c) Public repository",level=1)
para(d,"https://github.com/thisisalimirza/lpagwas_mr opened without login (HTTP 200), as did the v1.1 tree (https://github.com/thisisalimirza/lpagwas_mr/tree/v1.1), docs/technical_report.pdf on main, and README.md at the v1.1 tag on raw.githubusercontent.com. An unauthenticated git ls-remote listed tags v1.0 (commit a29b862) and v1.1 (commit 5f60957), and HEAD of main at 5f60957 at the time of the check. The unauthenticated GitHub REST API returned a rate-limit 403, which is not an access restriction.",size=10)
d.add_heading("(d) Submission requirements (official pages)",level=1)
sr=[
["NLA Scientific Sessions 2027 (Nashville, June 17–20, 2027)","Submission Nov 16, 2026 – Jan 8, 2027; acceptance notification Feb 8–12, 2027; presenting-author registration by Mar 12, 2027 (in person only); 400 words or fewer; encore presentations allowed if the original date and place of presentation or publication are given; AI use must be disclosed at submission (or 'none used' stated); abstracts from registered presenters are published.","Plan fits: submit by Jan 8; disclose AI use with the prepared statement naming Claude Opus 5.5. Abstract is 397 words counting title and headings (379 body only).","https://www.lipid.org/conferences/abstracts/ ; dates: https://www.lipid.org/conferences/scientific-sessions/"],
["ESC Congress 2027 (Milan, Aug 27–30, 2027)","Abstract deadline Mar 1, 2027 (2027 page). Rules page (2026 version): original material neither published nor presented elsewhere; the same research cannot be submitted twice; 35 lines (3,000 characters) excluding title and authors; title ≤200 characters in lower case without abbreviations; UK English; embargo until one week before the congress; in-person presentation. No AI-specific rule found on the rules page.","Plan fits: NLA notification (Feb 8–12) comes before the ESC deadline (Mar 1), so ESC can be used only if NLA does not accept, and the two are never under consideration together. Abstract: 2,366 characters with headings; 35 lines at 75 characters per line; title 168 characters.","https://www.escardio.org/events/congresses/esc-congress/ ; https://www.escardio.org/Congresses-Events/ESC-Congress/Call-for-Science/Abstract-submission-rules"],
["Circulation: Genomic and Precision Medicine / AHA","Preprints are not prior publication if declared at submission, not altered after peer review and not indexed; published or submitted abstracts must accompany the manuscript and must not be referenced in MEDLINE/PubMed; meeting presentations generally do not count as prior publication. Research letter (https://www.ahajournals.org/circgen/article-types, no date shown): focused research letters must not exceed 800 words and 5 references and can include only 1 figure or table (multiple panels permitted, on a single published page); word limits include all sections of the manuscript unless otherwise noted; no supplemental materials or abstract. AI guidance (updated June 2026): AI use is disclosed during submission with a brief description of how the tools were used and of the AI-generated content; tools are named in the Acknowledgments and, if involved in the research design, in the Methods. The letter does both (Acknowledgments name Claude Opus 5.5; one Methods sentence).","Heads-up on the NLA abstract (see Findings); Overlap_statement prepared. Letter: %d words counting all sections, 5 references, 1 figure, which complies with the article-type page." % json.load(open(V3+"counts_letter.json"))["total_words"],"https://www.ahajournals.org/pb-assets/policies/EthicalConductPolicy-1661439273563.pdf ; https://www.ahajournals.org/prior-publication-policy ; https://www.ahajournals.org/circgen/article-types ; https://www.ahajournals.org/ai-guidance"]]
table(d,["Venue","Rules found","Fit with plan","Source"],sr,widths=[1.1,2.7,1.8,1.3],size=7)
out=V3+"Administrative_verification_report_LpaHORIZON_MR.docx"; d.save(out); set_props(out); to_pdf(out); print("admin ok", nok, len(CRF))

#!/usr/bin/env python3
"""Stage de-identified review drafts and aggregate checks, without a deposit.

The originating repository is public. Do not share its URL as anonymous access.
No raw images, occurrences, workbook or species-level labels are distributed.
"""
from pathlib import Path
import hashlib,json,csv,re,shutil,subprocess,sys,zipfile,xml.etree.ElementTree as ET
ROOT=Path.cwd()
STAGE=ROOT/"review_staging"
R=STAGE/"review_files"
E=STAGE/"editor_only"
V=ROOT/"results/mois_rainfall_partition_verified_20261211"
S=ROOT/"results/source_receipts"
F12=ROOT/"figures/mois_v020_turnover_20261211"
F3=ROOT/"figures/mois_moisture_partition_20261211"
MAIN=ROOT/"manuscript/MOIS_GEB_ALL_COLOUR_RESEARCH_ARTICLE_v020_20261211.md"
SI=ROOT/"manuscript/MOIS_GEB_ALL_COLOUR_SUPPORTING_INFORMATION_v020_20261211.md"
def check(v,m):
    if not v:raise ValueError(m)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return p.read_text(encoding="utf-8")
def write(p,s):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(s,encoding="utf-8")
def js(p,v):write(p,json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
def copy(src,dst):dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dst)
def table(rows,path):
    check(bool(rows),"Empty table")
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=cols,lineterminator="\n")
        w.writeheader();w.writerows(rows)

IDENT=re.compile(r"zuizui0223|github\.io|(?:\bmois[_\s-])|\bMOIS\b|\bCHUN\b|\bRuiqi\b|\bRachel\b|Tohoku University|/mnt/data|/home/oai",re.I)
LINK=re.compile(r"(!?)\[([^\]\n]+)\]\(([^)\n]+)\)")
HASH=re.compile(r"\b[0-9a-f]{40}(?:[0-9a-f]{24})?\b",re.I)
PROJECT_FILE=re.compile(r"(?:[A-Za-z0-9_.-]+/)*(?:MOIS|mois)[_A-Za-z0-9.-]+\b(?:/[_A-Za-z0-9.-]+)*",re.I)
RUN=re.compile(r"\b((?:workflow\s+)?(?:run|job|artifact|comment|PR)\s*#?\s*)\d{7,}\b",re.I)
# Author-side download DOI may expose requester metadata; resolution has not
# been verified. Retain third-party references and record this DOI editor-side.
DOI="10.15468/dl.jeesns"
figmap={n:"figures/"+n for n in ("Fig1_turnover.svg","Fig2_taxonomic_null_context.svg","Fig3_moisture_genus_partition.svg","FigS13_independent_bhl.svg")}
figmap.update({n:"data/"+n for n in ("Fig1_source_data.csv","Fig2_source_data.csv","Fig3_source_data.csv")})
COUNTS={"masked_links":0,"masked_hashes":0,"masked_filenames":0,"masked_ids":0}
def neutralize(s):
    def link(m):
        bang,label,target=m.groups()
        stem=target.rstrip("/").rsplit("/",1)[-1]
        if stem in figmap:return f"{bang}[{label}]({figmap[stem]})"
        if target.startswith(("http://","https://")) and not IDENT.search(target) and DOI not in target:return m.group()
        COUNTS["masked_links"]+=1
        if re.fullmatch(r"\d{7,}",label) or IDENT.search(label):label="internal source record"
        return label+" (author-side location withheld)"
    s=LINK.sub(link,s)
    s=re.sub(r"https?://[^\s)>|\]]*zuizui0223[^\s)>|\]]*","internal source location withheld",s,flags=re.I)
    s=re.sub(r"(?:https?://doi\.org/)?"+re.escape(DOI),"download DOI withheld for review",s,flags=re.I)
    s,n=HASH.subn("digest withheld for review",s);COUNTS["masked_hashes"]+=n
    s,n=PROJECT_FILE.subn("internal source file",s);COUNTS["masked_filenames"]+=n
    s,n=RUN.subn(r"\1(identifier withheld)",s);COUNTS["masked_ids"]+=n
    s=re.sub(r"\bPR\s*#\d+\b","internal development record",s,flags=re.I)
    s=re.sub(r"\bCHUN(?:/turnover)?\b","separate trait-study programme",s)
    s=re.sub(r"\bMOIS\b","this study",s,flags=re.I)
    return s
def replace_section(t,heading,nextheading,new):
    a=t.index(heading);b=t.index(nextheading,a+len(heading))
    return t[:a]+new+"\n\n"+t[b:]
def prepare_texts():
    original=read(MAIN);s=read(SI)
    check(original.count("## Abstract")==1 and s.count("## S1 |")==1,"Source headers")
    m=original.splitlines()[0]+"\n\nRunning title: Taxonomic structure of floral-colour gradients\n\n"+original[original.index("## Abstract"):]
    m=m[:m.index("## Data and Code Availability Statement")]+"""## Data and Code Availability Statement

The analysis uses an archived GBIF occurrence snapshot (1 November 2026), WCVP/TDWG3 native-status assignments, an image-derived colour catalogue, archived climate and elevation inputs, botanical descriptions from NHM ADEPT (doi:10.5519/p3dm31kc), and the October 2023 Baseflor workbook. The review-stage aggregate package includes the 600 rainfall slope estimates, 60 conditional null-test summaries, 30 Baseflor sector-omission estimates, supporting tables, figure inputs, regeneration code and a standalone rainfall analysis kernel. It reproduces the displayed aggregate values and main figures, but does not include all original fit inputs or establish expert phenotype validity. A complete, stable, anonymously accessible analysis-input and code archive has not yet been deposited. [Reviewer link to be inserted after rights, input-completeness and anonymity checks.] The occurrence-download DOI is retained in the author-side provenance pending a requester-identity check. Third-party scientific citations remain. No raw images, original workbook or individual occurrence records are distributed.
"""
    s="# Supporting Information\n\nCompanion to the anonymized manuscript. Author-side provenance identifiers are withheld for double-anonymous review. Earlier verification statements are historical snapshots; S32 records the updated rainfall-output audit. See the package README for actual contents and limitations.\n\n"+s[s.index("The primary response is full9."):]
    s=replace_section(s,"## S12 |","## S13 |","""## S12 | Source-to-claim evidence and archive inventory

The author-side inventory retains original source hashes, filenames, commits, workflow and artifact identifiers. This package supplies the aggregate rainfall coefficients, test and omission summaries, source counts, main-figure inputs and code, and selected numerical summaries of the prior matched environmental and lineage-transfer analyses. Other historical source archives are not represented as recovered or included. Full analysis-input archive and stable anonymous reviewer access remain pending. Scientific sources include GBIF (snapshot 1 November 2026), WCVP/TDWG3, NHM ADEPT and Baseflor; source-product references and rights require completion before deposit. Definitions and counts remain in S1–S11 and S15–S30.
""")
    s=replace_section(s,"## S23 |","## S24 |","""## S23 | Cross-programme scope and independent-replication boundary

Separate studies of molecular/visible traits and continuous plant traits use different sources and estimands. No molecular data join or pooling was conducted in this study. The Baseflor comparison uses a separately compiled botanical colour source and mapped-identity-disjoint sample, not an independent occurrence dataset. Geographic qualification remains restricted to the northern target.
""")
    s=replace_section(s,"## S31 |","## S32 |","""## S31 | Evidence crosswalk

S1–S4 cover species and colour turnover; S15–S16 cover matched label-source comparison; S29 covers rainfall partition and S32 output verification. S2, S5–S11 and S17–S28 retain the complementary transfer and sensitivity results; S30 retains fixed-model diagnostics. Historical figure numbers refer to the earlier analysis archive; the three main figures in this package are the current summary figures. Unrecovered historical figure assets are not claimed to be included.
""")
    m=neutralize(m);s=neutralize(s)
    check(all(re.search(r"^## S"+str(i)+r" \|",s,re.M) for i in range(1,33)),"Missing SI section")
    for t in (m,s):check(not IDENT.search(t),"Direct identifying text survives")
    def result_tables(t):
        part=t[t.index("## 3 | Results"):t.index("## 4 | Discussion")]
        return [x for x in part.splitlines() if x.startswith("|")]
    check(result_tables(m)==result_tables(original),"Main numerical table changed")
    write(R/"manuscript.md",m);write(R/"supporting_information.md",s)

def prepare_data():
    (R/"data").mkdir(parents=True,exist_ok=True)
    b=json.loads(read(S/"mois_bhl_local_moisture_partition_20261211_log_receipt.json"))
    a=json.loads(read(S/"mois_baseflor_local_moisture_partition_20261211_log_receipt.json"))
    receipt=json.loads(read(V/"verification_receipt.json"))
    for x in receipt["originals"]:
        name=x["cohort"];src=V/(name+"_slopes.csv")
        check(sha(src)==x["members"]["slopes.csv"],"Original slope digest")
        copy(src,R/"data"/(name+"_slopes.csv"))
    table(b["null_tests"]+a["null_tests"],R/"data/null_tests.csv")
    table(a["omission_white"],R/"data/baseflor_omission.csv")
    js(R/"data/cohort_support.json",{
       "bhl":b["receipt"]["cohorts"],"baseflor":a["receipt"]["meta"],
       "baseflor_omission_support":a["receipt"]["omission"],
       "baseflor_eligible_cells_by_zone":a["receipt"]["eligible_cells_by_zone"],
       "baseflor_complete_cells_by_zone":a["receipt"]["complete_cells_by_zone"],
       "permutations_per_family":999,"primary_holm_family":4})
    out={}
    for c in ("explicit_perianth","generic_flower","baseflor_north"):
        cp=json.loads(read(S/("mois_common_predictor_error_decomposition_20261210_"+c+"_summary.json")))
        tr=json.loads(read(S/("mois_tree_position_error_partition_20261210_"+c+".json")))
        out[c]={"prediction_metrics":cp["metrics"],"prediction_contrasts":cp["contrasts"],
                "four_loss_tree_summary":tr["summary"],"tree_mobility":tr["mobility"]}
    js(R/"data/lineage_summary.json",out)
    env=json.loads(read(S/"mois_bhl_environment_transfer_20261208_log_receipt.json"))["result"]
    js(R/"data/environment_summary.json",{k:env[k] for k in ("cohorts","contrasts","shapley","pooled","predictors","block_mask_bits")})
    write(R/"data/input_requirements.tsv","""input\trequired_for\tstatus
GBIF occurrence/membership frame\tfull pipeline and recorded assemblages\tnot included
Photo-derived representative colour catalogue\tfull pipeline and paired labels\tnot included; original label provenance and rights unresolved
WCVP exact-name crosswalk and TDWG3 native-status assignment\tfull pipeline\tfrozen frames not included
NHM ADEPT BHL evidence\tbotanical labels\tpublic dataset citation retained; frozen extracted table not included
Baseflor workbook (October 2023)\tindependent northern labels\toriginal workbook not included
Baseflor qualified identity archive\t686-key cohort selection\tnot included
Archived 100-km environment and elevation frames\tannual rainfall fit\toriginal frames not included
Derived sparse M, paired labels and genera, coordinates/sector, parent richness, environment, elevation and completeness\tstandalone rainfall kernel\tanalysis-ready inputs not included
Historical turnover/null/prediction draws\tfull prior-analysis rerun\tnot included; selected aggregates supplied
""")
def prepare_figures():
    for p in (F12/"Fig1_turnover.svg",F12/"Fig2_taxonomic_null_context.svg",F3/"Fig3_moisture_genus_partition.svg"):
        ET.parse(p);copy(p,R/"figures"/p.name)
    for p in (F12/"Fig1_source_data.csv",F12/"Fig2_source_data.csv",F3/"Fig3_source_data.csv"):
        copy(p,R/"data"/p.name)
    j=json.loads(read(F12/"source_data.json"))
    js(R/"data/turnover_figure_source.json",{k:j[k] for k in ("turnover","groups")})
    p=ROOT/"figures/mois_independent_bhl_20261206/FigS13_independent_bhl.svg"
    if p.exists() and not IDENT.search(read(p)):ET.parse(p);copy(p,R/"figures"/p.name)
    s=read(ROOT/"scripts/analysis/mois_v020_turnover_figures_20261211.mjs")
    s=s.replace("../../figures/mois_v020_turnover_20261211/","../figures/")
    s=s.replace('new URL("source_data.json",dir)','new URL("../data/turnover_figure_source.json",dir)')
    write(R/"code/turnover_figures.mjs",s)
    s=read(ROOT/"scripts/analysis/mois_v019_moisture_figure_20261211.mjs")
    s=s.replace("../../figures/mois_moisture_partition_20261211/","../figures/")
    s=s.replace('new URL("Fig3_source_data.csv",dir)','new URL("../data/Fig3_source_data.csv",dir)')
    write(R/"code/rainfall_figure.mjs",s)
    figs=[R/"figures"/x for x in ("Fig1_turnover.svg","Fig2_taxonomic_null_context.svg","Fig3_moisture_genus_partition.svg")]
    before=[sha(x) for x in figs]
    for p in ("turnover_figures.mjs","rainfall_figure.mjs"):
        subprocess.run(["node",str(R/"code"/p)],check=True,cwd=R)
    check(before==[sha(x) for x in figs],"SVG regeneration differs")
    for p in (R/"manuscript.md",R/"supporting_information.md"):
        def fix(m):
            bang,label,target=m.groups()
            if target.startswith(("https://","http://")) or (R/target).is_file():return m.group()
            return label+" (historical asset not supplied)"
        write(p,LINK.sub(fix,read(p)))
    for p in figs:ET.parse(p)
    return len(figs)

def prepare_kernel():
    src=read(ROOT/"scripts/analysis/mois_bhl_local_moisture_partition_20261211.py")
    kernel=src[src.index("SEED="):src.index("def main(")]
    pre="""#!/usr/bin/env python3
# Original numerical kernel, source-loading wrapper omitted.
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import t
PALETTE=("white","yellow_orange","red_pink","blue_purple")
def assert_ok(ok,message):
    if not bool(ok):
        raise ValueError(message)

"""
    write(R/"code/rainfall_kernel.py",pre+kernel+'\nif __name__=="__main__":self_test()\n')
    subprocess.run([sys.executable,str(R/"code/rainfall_kernel.py")],cwd=R,check=True)
    write(R/"code/requirements.txt","numpy==2.1.3\npandas==2.2.3\nscipy==1.15.3\n")
    write(R/"code/KERNEL_INPUTS.md","""# Rainfall analysis kernel

Original numerical functions from SEED through self_test, with source-specific import and CLI wrapper removed. The synthetic test requires Python 3.12 and requirements.txt. For a real refit call analyze(s, M, coords, parent_n, env, elev, complete, tag, ref). The required frozen inputs are listed in data/input_requirements.tsv. s contains genus and both paired four-class source labels in the original key order; M is sparse cell-by-key presence membership with full native footprints; coords contains integer grid_x, grid_y and zone; parent_n is aligned parent richness; env is the original seven-column aligned environment frame (columns 0 temperature, 1 log1p rainfall); elev is aligned sampled median elevation; complete is the frozen environment-completeness mask. tag and ref must reproduce the original cohort and threshold counts. Aggregate tables cannot substitute for these inputs. No actual real-data refit is claimed here.
""")
def prepare_readme():
    write(R/"README.md","""# Review-stage manuscript and aggregate verification package

Status: staged, not deposited; not yet submission-ready. This package contains de-identified text drafts and aggregate tables, not a complete raw-input reproducibility archive. Do not share the originating development-repository or build-artifact URL with reviewers. A private anonymized archive link is needed after rights and completeness checks.

## Contents
- manuscript.md and supporting_information.md: editable text drafts, 32 supporting sections, identifying provenance inventory withheld and main scientific tables retained.
- figures/: three current main SVG figures and the historical botanical-source SVG if its content passes the direct-identifier scan. Earlier figure binaries remain missing.
- data/: original full-precision 480 BHL and 120 Baseflor slopes, 60 null-test summaries, 30 omission coefficients, cohort supports, all main-figure inputs and selected aggregate lineage/environment summaries.
- code/: standalone aggregate checker, two figure generators and original numerical kernel without its input-loading wrapper.
- manifest.sha256: integrity of these staged files.

## Run
From this directory: python code/verify_aggregates.py (Python 3.12); node code/turnover_figures.mjs and node code/rainfall_figure.mjs (Node.js 22). Verify the manifest with sha256sum -c manifest.sha256. The generators reproduce the three original main SVG bytes. Optional kernel smoke test: install code/requirements.txt and run python code/rainfall_kernel.py. The checker verifies aggregate slope rows, colour and additive closure, Holm adjustments and figure data; it does not rerun label permutations or real-data regression.

## Limits
The study has a public development history: direct-identifier removal cannot guarantee anonymity against searching distinctive text, data or code. Source hashes and provenance mapping remain author-side; third-party citations remain. Raw inputs, original image-to-label provenance, legacy figure assets, full dependency chain, licence decisions, author approval, stable reviewer link, final typesetting and file-metadata checks remain outstanding. No licence for third-party inputs is granted by this draft. This is not the final deposit.
""")
    write(E/"title_page_template.md","""# EDITOR ONLY — do not send to reviewers

# Taxonomic structure of rainfall-associated white-flower gradients across recorded plant assemblages

Running title: Taxonomic structure of floral-colour gradients

Article type: Research Article
Proposed journal: Global Ecology and Biogeography

Authors (confirmed order): [complete with all coauthors]
Affiliations and institutional addresses: [confirm for each author]
Corresponding author and email: [confirm]
ORCID IDs: [confirm]
Author contributions (CRediT): [confirm]
Funding and grant identifiers: [confirm]
Acknowledgements: [confirm]
Conflict of interest: [confirm]
Data and code availability: [insert stable deposit and reviewer link after archive completion]
Permissions and third-party source licences: [confirm]
Ethics/permits and applicable institutional declarations: [confirm applicability]
All author approvals: [obtain before submission]

No names, affiliations, funding or declarations have been invented.
""")
    write(E/"submission_checklist.md","""# Author-side submission checklist — not for reviewers

- Separate editor-only title page; authors must complete template.
- De-identified text and aggregate package staged; never give reviewers the identifying repository URL.
- Public development history prevents assurance of perfect anonymity. Ask editorial office if concerned about the prior public record.
- Permanent archive with reviewer access pending. Official GEB guidance identifies Dryad Private for Peer Review as an option; verify current terms, charges, rights and reviewer link.
- Complete missing analysis-ready input matrices, full pipeline, source-product attribution and raw-label provenance. Confirm rights before deposit.
- Confirm source-level GBIF citation (archived DOI 10.15468/dl.jeesns) and whether requester metadata identifies authors; retain appropriate final citation.
- Recover missing legacy figure/source packages where possible. Finalize captions, SI numbering, Word/PDF format, metadata and visual layout.
- Obtain coauthor approval and complete declarations. No submission or external deposit performed.
""")
    js(E/"source_provenance.json",{
       "main_file":str(MAIN.relative_to(ROOT)),"main_sha256":sha(MAIN),
       "support_file":str(SI.relative_to(ROOT)),"support_sha256":sha(SI),
       "source_commit":"4a46918f16effa1a65b64983c025198b540e9684",
       "rainfall_audit":json.loads(read(V/"verification_receipt.json"))})
def finish():
    check(not STAGE.exists(),"Refuse overwrite")
    R.mkdir(parents=True);E.mkdir()
    prepare_texts();prepare_data();nf=prepare_figures();prepare_kernel();prepare_readme()
    copy(ROOT/"scripts/analysis/review_aggregate_verifier.py",R/"code/verify_aggregates.py")
    z=subprocess.run([sys.executable,str(R/"code/verify_aggregates.py")],check=True,cwd=R,capture_output=True,text=True)
    summary=json.loads(z.stdout.strip().splitlines()[-1])
    js(R/"verification.json",{"aggregate":summary,"main_figure_byte_replay":nf,
        "kernel_synthetic_test":"PASS","direct_identifier_scan":"PASS","text_deidentification_counts":COUNTS,
        "scope":"aggregate only; not full input refit"})
    paths=sorted(p for p in R.rglob("*") if p.is_file())
    for p in paths:
        check(not IDENT.search(read(p)),"Direct identifier in "+str(p.relative_to(R)))
        check(DOI not in read(p),"Deferred download DOI in reviewer payload")
        check(not IDENT.search(str(p.relative_to(R))),"Identifying path")
    write(R/"manifest.sha256","".join(sha(p)+"  "+p.relative_to(R).as_posix()+"\n" for p in paths))
    for sub,name in ((R,"review_stage.zip"),(E,"editor_only.zip")):
        dest=STAGE/name
        with zipfile.ZipFile(dest,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
            for p in sorted(sub.rglob("*")):
                if p.is_file():
                    info=zipfile.ZipInfo(p.relative_to(sub).as_posix(),date_time=(2026,1,1,0,0,0))
                    info.compress_type=zipfile.ZIP_DEFLATED
                    zz.writestr(info,p.read_bytes())
        with zipfile.ZipFile(dest) as zz:check(zz.testzip() is None,"ZIP CRC failure")
    print("REVIEW_STAGE_COMPLETE",json.dumps({"review_files":len(paths)+1,"main_figure_byte_replay":nf,
        "summary":summary,"editor_files":len(list(E.iterdir())),"redaction_counts":COUNTS,
        "zip_sha256":{n:sha(STAGE/n) for n in ("review_stage.zip","editor_only.zip")},
        "deposit_created":False,"anonymous_hosting":False},allow_nan=False),flush=True)
if __name__=="__main__":finish()

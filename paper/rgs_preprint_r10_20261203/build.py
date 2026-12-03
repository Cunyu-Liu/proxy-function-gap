"""Build the editorial R10 preprint against the archived local or repository R9 package."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
# Map source manuscript references to the corrected publication records.
REFS={
 5:("chu2023","Chu Y, et al.","A 5′ UTR language model for decoding untranslated regions of mRNA and function predictions.","Nature Machine Intelligence","6, 449–460 (2024)","10.1038/s42256-024-00823-9"),
 10:("sarkisyan2016","Sarkisyan KS, et al.","Local fitness landscape of the green fluorescent protein.","Nature","533, 397–401 (2016)","10.1038/nature17995"),
 11:("bryant2021","Bryant DH, et al.","Deep diversification of an AAV capsid protein by machine learning.","Nature Biotechnology","39, 691–696 (2021)","10.1038/s41587-020-00793-4"),
 22:("bates2023rcps","Bates S, Angelopoulos A, Lei L, Malik J, Jordan MI.","Distribution-free, risk-controlling prediction sets.","Journal of the ACM","68, article 43 (2021)","10.1145/3478535"),
 23:("angelopoulos2021ltt","Angelopoulos AN, Bates S, Candès EJ, Jordan MI, Lei L.","Learn then test: calibrating predictive algorithms to achieve risk control.","Annals of Applied Statistics","19, 1641–1662 (2025)","10.1214/24-AOAS1998"),
 24:("angelopoulos2022crc","Angelopoulos AN, Bates S, Fisch A, Lei L, Schuster T.","Conformal risk control.","ICLR","(2024)","https://arxiv.org/abs/2208.02814"),
 28:("trabucco2022designbench","Trabucco B, Geng X, Kumar A, Levine S.","Design-Bench: benchmarks for data-driven offline model-based optimization.","ICML, PMLR","162, 21658–21676 (2022)","https://proceedings.mlr.press/v162/trabucco22a.html"),
 95:("t3po","Patel S, et al.","Full-length mRNA design with reward-guided masked diffusion model fine-tuning.","FM4Science workshop, ICLR","(2026)","https://openreview.net/pdf?id=KTCInSlPpL")}
OLD="Dev is unseen by both selectors; the gate decision is recorded before any test computation."
NEW="The fallback is fitted on training labels. Development labels also informed model selection for some archived primaries, including GFP, where they selected architecture and stopping time. The subsequent GFP calibration experiment uses distinct intermediate-order labels. Gate decisions precede the corresponding test calculations."
BRIEF="Matched fourth-order calibration in avGFP saved 3,791 of 16,000 measurements with 98.56% elite recovery. The same joint criterion was met on 0/3 independent-study GFP scaffolds. Target-pilot replay met a separate operational criterion on two scaffolds, also met by fixed ridge at the same error allowance."
def main(base, mdroot):
    refs=(base/"references.tex").read_text()
    bib=(base/"references.bib").read_text()
    paper=(mdroot/"PAPER1_RGS_METHODS_V2_2_20261201.md").read_text()
    for number,(key,authors,title,venue,pages,link) in REFS.items():
        url=link if link.startswith("http") else "https://doi.org/"+link
        year=re.search(r"\((\d{4})\)",pages)[1]
        article=f"[{number}] {authors} {title} *{venue}* {pages}. {url}"
        if number<=93:
            paper,count=re.subn(rf"^\[{number}\] .*$",lambda _:article,paper,flags=re.M)
            assert count==1
        record=rf"\bibitem[{authors.split()[0]} et al.({year})]{{{key}}}"+"\n"+authors+" "+title+"\n"+rf"\newblock \emph{{{venue}}} {pages.replace('–','--')}. \url{{{url}}}."
        refs,count=re.subn(r"\\bibitem\[[^\n]+\]\{"+key+r"\}.*?(?=\n\s*\\bibitem|\n\s*\\end\{thebibliography\})",lambda _:record+"\n",refs,flags=re.S)
        assert count==1
        surnames=authors.rstrip(".").split(", ")
        bib_author=" and ".join("others" if x=="et al" else (x.rsplit(" ",1)[0]+", "+x.rsplit(" ",1)[1]) for x in surnames)
        entry="@misc{"+key+",\n  author = {"+bib_author+"},\n  title = {"+title.rstrip(".")+"},\n  year = {"+year+"},\n  howpublished = {"+venue+" "+pages.replace("–","--")+"},\n  url = {"+url+"}\n}"
        bib,count=re.subn(r"@\w+\{"+key+r",.*?\n\}",lambda _:entry,bib,flags=re.S)
        assert count==1
    for name,value in [("references.tex",refs),("references.bib",bib)]:
        marker=r"\begin{thebibliography}" if name.endswith(".tex") else "@article{"
        (HERE/name).write_text("% R10 corrected working bibliography. Archived R9 entries otherwise retained.\n"+value[value.index(marker):])
    patch=(HERE/"gfp_update.tex").read_text()
    plain=patch.split("\n",1)[1].replace(r"\%","%").replace(r"\emph{eLife}","*eLife*")
    paper=paper.replace(OLD,NEW).replace("## 4. Discussion","### 3.7 Calibration distance and screening cost in four GFP landscapes\n\n"+plain+"\n## 4. Discussion")
    assert "### 3.7" in paper and NEW in paper
    paper=paper.replace('date: "2026-12-02"','date: "2026-12-03"').replace('author: "Anonymous authors"','author: ""')
    paper=paper.replace("> **Draft status.","> **Current working preprint, R10 (2026-12-03).** Section 3.7 reports the GFP extension. The V2.8 release described below is archived.\n\n> **Draft status.",1)
    (HERE/"RGS_R10.md").write_text(paper)
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)
        for name in ("figures","neurips_2025.sty"):
            (w/name).symlink_to((base/name).resolve())
        for name in ("references.tex","gfp_update.tex"):
            shutil.copy(HERE/name,w/name)
        for name in ("main","supplementary"):
            text=(base/(name+".tex")).read_text().replace(r"\usepackage{neurips_2025}",r"\usepackage[preprint]{neurips_2025}")
            text=re.sub(r"\\author\{[^\n]*\}",lambda _:r"\author{}",text)
            (w/(name+".tex")).write_text(text)
        for name in ("body_main","appendix_main","body_supp","data_availability"):
            text=(base/(name+".tex")).read_text().replace("**","").replace(OLD,NEW)
            if name=="body_main":
                text=text.replace(r"\section*{5. Limitations}",r"\subsection*{3.7 GFP screening cost}"+ "\n"+BRIEF.replace("%",r"\%")+" See Appendix A for the full comparison.\n\n"+r"\section*{5. Limitations}")
            if name=="appendix_main":
                text+="\n"+r"\input{gfp_update}"+"\n"
            if name=="body_supp":
                text=text.replace(r"2021/\allowbreak 2023","2021").replace("Journal of the ACM, 2023","Journal of the ACM, 2021")
                text=text.replace("Angelopoulos, A. N., Bates, S., Cand\\\x60es, E. J., Jordan, M. I., \\& Lei, L. (2022). Conformal risk control.","Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L., \\& Schuster, T. (2024). Conformal risk control.")
            (w/(name+".tex")).write_text(text)
        for name in ("main","supplementary"):
            subprocess.run(["tectonic",name+".tex"],cwd=w,check=True)
            shutil.copy(w/(name+".pdf"),HERE/("RGS_R10"+("_supplement" if name=="supplementary" else "")+".pdf"))
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("typeset_base",type=Path)
    ap.add_argument("manuscript_base",type=Path)
    a=ap.parse_args()
    main(a.typeset_base,a.manuscript_base)

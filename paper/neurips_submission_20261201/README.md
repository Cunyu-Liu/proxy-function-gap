# NeurIPS Submission Package — 2026-12-03 (V2.8)

Typesetting package for the methods-track paper **V2.8 final** (`../PAPER1_RGS_METHODS_V2_2_20261201.md`,
md SHA-256 `3e98b484c1679cd72bbdc318033431f432b4f6b83395e5ce332d5ba81482509c`; V2.8 batch:
prior-art novelty audit implementation — §1.1 uncited sentence rewritten with honest attribution,
six related-work blocks + Related-Work Deltas Appendix (Appendix A, Section R), 64 references
[30]–[93] added with under-review/concurrent annotations, RGS/CTC-Gate naming disambiguation,
functional-regret terminology distinction, one agent systems-outlook sentence; zero scientific-number
changes; headline dual-number counts 12/12 vs RandomN + 7/12 material unchanged; V2.7 figure
unification and V2.6/V2.5 content retained).
All numeric values are verbatim from the source manuscript; no number was altered.

## Files

| File | Role |
|---|---|
| `main.tex` / `main.pdf` | Main paper: **9 pages main text** (pp. 1–9) + References (pp. 10–15) + Appendix A (pp. 16–48, incl. full §1.1 and Section R related-work deltas). Official `neurips_2025.sty`, submission mode (anonymous authors + line numbers). |
| `supplementary.tex` / `supplementary.pdf` | Supplementary (23 pp.): CTC-Gate Theorem Appendix §§1–13 incl. **§11b** (RCPS variant, p. 10) and **§12b** (exchangeability C0–C3, p. 12), plus **Data Availability** (p. 19). |
| `neurips_2025.sty` | Official style, byte-identical to `https://media.neurips.cc/Conferences/NeurIPS2025/Styles.zip` (extracted copy kept in `_work/neurips_styles/`). NeurIPS 2026 style not published at freeze time. |
| `references.tex` | `thebibliography` in the source order [1]–[93] (V2.8: [30]–[93] = 64 prior-art audit citations, under-review entries carry OpenReview URLs + status) **plus** [94] GABO, [95] T3PO-mRNA, [96] mRNAutilus. Numeric citation labels match the source manuscript. [15] license aligned to CC BY-NC-ND 4.0 per V2.5. |
| `references.bib` | BibTeX mirror of the same 96 entries (for future toolchains). |
| `body_main.tex`, `appendix_main.tex`, `body_supp.tex`, `data_availability.tex` | Generated bodies (do not edit by hand; regenerate with `_work/convert.py`). |
| `figures/` | Figures 1–5 = **v14 house style** (Figure1 five panels a–e, Figure3 panel f analysis-prospective, Figure4a 20 surfaces, Figure5 gate-increment forest); byte-identical copies from `../../figures/v14/`. All five figures in Appendix A with verbatim manuscript captions (v14 set). |
| `verification/verification_round{1,2,3}.json` | Three-round verification, 16 checks each, 0 failures; reruns byte-identical. |
| `_work/convert.py`, `_work/build.sh`, `_work/verify.py` | Converter, build script, verification script (PAPER_SHA pinned to V2.8; FIGSRC v14). |
| `_work/build_main.log`, `_work/build_supp.log` | Compile logs (zero overfull hboxes, zero missing characters). |
| `NEURIPS_PAPER_CHECKLIST.md`, `ETHICS_STATEMENT.md`, `BROADER_IMPACT_STATEMENT.md`, `REPRODUCIBILITY_STATEMENT.md`, `SUBMISSION_METADATA.md` | Submission statements/checklist (maintained by the checklist task; SHA pins refreshed to V2.8 on 2026-12-03). |

## Build

```bash
bash _work/build.sh        # requires tectonic (tested with 0.17.0, /opt/homebrew/bin/tectonic)
python3 _work/verify.py 1  # rounds 1/2/3
```

## Content placement (main text ≤ 9 pages)

Verbatim in main text: Abstract (keywords moved to Appendix A), §1 Introduction (except the
four-question audit paragraph), §1.1 rewritten proxy-evaluation paragraph + appendix pointer, §2.1–2.4, §3.1 Table 1 + counts (incl. V2.5
descriptive-count downgrade) + five honesty qualifications + deployment/abstention partition table,
§3.3 intro + condensed counts/v2.1 paragraphs (numbers verbatim), §3.5 condensed benefit summary,
merged short pointers to Appendix A for §§3.1b/3.1c/3.2/3.2f/3.3d/3.3e/3.4/3.5b–3.5e/3.6 (the §3.1c
pointer carries the dual-number strong-baseline headline and the GB1 cost; the §3.5e pointer carries
the 18th-surface 16.88% / refusal numbers; the §3.2f pointer carries the 0/20 falsification — all
verbatim), §5 Limitations pointer, §6 Reproducibility pointer. §2.5 carries an informal theorem
statement (numbers verbatim); the full formal statement is in Appendix A and the supplementary.

Verbatim in Appendix A (original section numbers retained): draft-status version note, keywords,
§1 four-question paragraph, **§1.1 Related work (full text incl. the six V2.8 blocks)**,
**Section R: Related-Work Deltas Appendix (V2.8, per-work deltas + citation-status discipline)**, **§1.1 Related work (full text incl. the six V2.8 blocks)**,
**Section R: Related-Work Deltas Appendix (V2.8, per-work deltas + citation-status discipline)**, §§2.6–2.7, §2.5 full theorem statement + quantifier disciplines,
§3.1b, **§3.1c strong-baseline increment table + full text**, §3.2, **§3.2f GB1 repeated-split
calibration negative result (full)**, §3.3 full counts/structural-advantage/fractional-rank paragraphs
+ **Table 2**, §3.3d, §3.3e, §3.4, §3.5 benefit + boundary full texts, §§3.5b–3.5d, **§3.5e
analysis-prospective 18th surface (full + policy table)**, §3.6, §4 Discussion (full), §5 Limitations
(full incl. V2.5 multiplicity/materiality/certificate-strength and V2.6 18th-surface/GB1 paragraphs),
§6 Reproducibility (full), Figures 1–5 with verbatim v14 captions.

## Manual pre-submission items (not fabricated here)

- Author list / affiliations / COI / acknowledgments (submission mode renders the official anonymous block).
- T3PO-mRNA [95] authors/year: OpenReview forum KTCInSlPpL behind a browser challenge at freeze; title/venue verified, authors pending manual verification.
- Venue-year style swap if a newer official style is released; abstract length if the venue caps it.
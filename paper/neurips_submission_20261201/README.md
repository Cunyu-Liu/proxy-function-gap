# NeurIPS Submission Package — 2026-12-01

Typesetting package for the methods-track paper **V2.4 final** (`../PAPER1_RGS_METHODS_V2_2_20261201.md`,
md SHA-256 `071f05d73fe0f2b2c2012fef0b3e1528311b6ed319e7382285b27f41d1fedb3e`; 2026-12-01 RAD51D
article-license alignment CC-BY → CC BY-NC-ND 4.0 per `DATA_AVAILABILITY.md`, the only content
change vs the frozen V2.4 text, sha `c3abff73…`).
All numeric values are verbatim from the source manuscript; no number was altered.

## Files

| File | Role |
|---|---|
| `main.tex` / `main.pdf` | Main paper: **9 pages main text** (pp. 1–9) + References (pp. 10–11) + Appendix A (pp. 12–26). Official `neurips_2025.sty`, submission mode (anonymous authors + line numbers). |
| `supplementary.tex` / `supplementary.pdf` | Supplementary (23 pp.): CTC-Gate Theorem Appendix §§1–13 incl. **§11b** (RCPS variant, p. 10) and **§12b** (exchangeability C0–C3, p. 12), plus **Data Availability** (p. 19). |
| `neurips_2025.sty` | Official style, byte-identical to `https://media.neurips.cc/Conferences/NeurIPS2025/Styles.zip` (extracted copy kept in `_work/neurips_styles/`). NeurIPS 2026 style not published at freeze time. |
| `references.tex` | `thebibliography` in the source order [1]–[29] **plus** [30] GABO, [31] T3PO-mRNA, [32] mRNAutilus. Numeric citation labels match the source manuscript. |
| `references.bib` | BibTeX mirror of the same 32 entries (for future toolchains). |
| `body_main.tex`, `appendix_main.tex`, `body_supp.tex`, `data_availability.tex` | Generated bodies (do not edit by hand; regenerate with `_work/convert.py`). |
| `figures/` | The four v13.2 figure PDFs, byte-identical copies from `../../figures/v13/`. Fig. 3 in main text; Figs. 1/2/4 in Appendix A. |
| `verification/verification_round{1,2,3}.json` | Three-round verification, 16 checks each, 0 failures; reruns byte-identical. |
| `_work/convert.py`, `_work/build.sh`, `_work/verify.py` | Converter, build script, verification script. |
| `_work/build_main.log`, `_work/build_supp.log` | Compile logs (zero overfull hboxes, zero missing characters). |

## Build

```bash
bash _work/build.sh        # requires tectonic (tested with 0.17.0, /opt/homebrew/bin/tectonic)
python3 _work/verify.py 1  # rounds 1/2/3
```

## Content placement (main text ≤ 9 pages)

Verbatim in main text: Abstract, §1 Introduction (except the four-question audit paragraph),
§1.1 Related work, §2.1–2.5 (theorem statement; quantifier-discipline paragraph in Appendix A),
§3.1 Table 1 + counts + five honesty qualifications + deployment/abstention partition table,
§3.3 intro + condensed counts/v2.1 paragraphs (numbers verbatim), §3.5 condensed benefit summary,
short pointers to Appendix A for §§3.1b/3.2/3.3d/3.3e/3.4/3.5b–3.5d/3.6, §5 Limitations pointer,
§6 Reproducibility pointer, Figure 3.

Verbatim in Appendix A (original section numbers retained): draft-status version note,
§1 four-question paragraph, §§2.6–2.7, §2.5 quantifier disciplines, §3.1b, §3.2, §3.3 full
counts/structural-advantage/fractional-rank paragraphs + **Table 2**, §3.3d, §3.3e, §3.4,
§3.5 benefit + boundary full texts, §§3.5b–3.5d, §3.6, §4 Discussion (full), §5 Limitations (full),
§6 Reproducibility (full), Figures 1/2/4 with verbatim captions.

## Manual pre-submission items (not fabricated here)

- Author list / affiliations / COI / acknowledgments (submission mode renders the official anonymous block).
- T3PO-mRNA [31] authors/year: OpenReview forum KTCInSlPpL behind a browser challenge at freeze; title/venue verified, authors pending manual verification.
- NeurIPS paper checklist (required at submission; not part of this package).
- Venue-year style swap if a newer official style is released; abstract length if the venue caps it.
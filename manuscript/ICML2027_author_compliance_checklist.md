# ICML 2027 Author Compliance Checklist

**Status:** Paper-level artifacts partially verified on 2026-12-06; author-specific fields remain unknown until completed by the authors.
**Official sources:** <https://icml.cc/Conferences/2027/AuthorInstructions>; <https://icml.cc/Conferences/2027/UseOfGenerativeAIByAuthors>; <https://openreview.net/group?id=ICML.cc/2027/Conference>.

## Verified paper-level evidence (2026-12-06)

- `manuscript/icml2027_prototype.pdf` is 4 pages, within the 8-page ICML body limit.
- The prototype contains an Impact Statement and an AI Disclosure Statement; author review/acknowledgment remains pending.
- The anonymous PDF text scan found no author name, institution, local path, tenant ID or cluster host; the only email is the documented `anonymous@example.com` placeholder.
- `manuscript/icml2027_anonymous_code.zip` passes the identity scan in `manuscript/release_gate_audit_2026-12-06.json` after sanitizing 65 cluster-host run-id suffixes.
- The deterministic bundle builder is `code_rareseq/icml2027_anonymous_bundle.py`; the final submission refresher is `code_rareseq/e1_submission_finalizer.py`.

## Per-author record

| Field | Author 1 | Author 2 | Author 3 | Author 4 |
|---|---|---|---|---|
| Full name | 未知 | 未知 | 未知 | 未知 |
| Institution | 未知 | 未知 | 未知 | 未知 |
| Email | 未知 | 未知 | 未知 | 未知 |
| OpenReview profile ID | 未知 | 未知 | 未知 | 未知 |
| Profile complete and current | 未核实 | 未核实 | 未核实 | 未核实 |
| Eligible reciprocal reviewer | 未核实 | 未核实 | 未核实 | 未核实 |
| Relevant qualifying publication record | 未核实 | 未核实 | 未核实 | 未核实 |
| Conflicts declared | 未核实 | 未核实 | 未核实 | 未核实 |
| AI use acknowledged | 未核实 | 未核实 | 未核实 | 未核实 |
| Impact Statement reviewed | 未核实 | 未核实 | 未核实 | 未核实 |
| Final approval of submission | 未核实 | 未核实 | 未核实 | 未核实 |

## Paper-level gates

- [ ] At least one qualified reciprocal reviewer is designated for the submission.
- [ ] All author OpenReview profiles are complete and match the author list.
- [ ] The author list is final before the abstract deadline.
- [x] The AI Disclosure Statement is present and describes code implementation, data analysis, literature synthesis and manuscript drafting by generative AI; author acknowledgment remains pending.
- [ ] The Impact Statement is present; review by all authors remains pending.
- [x] The anonymous PDF contains no author names, institutions, emails or identifying paths (placeholder email excepted).
- [x] The anonymous code/data bundle passes the identity scan recorded in `ICML_2027_READINESS_REPORT.md`.
- [x] The current prototype PDF is within the ICML 2027 page and formatting limits.
- [ ] Supplementary material URLs are accessible without login.
- [ ] The submission receipt and final uploaded files are archived.

## Notes

Do not mark reciprocal-reviewer eligibility as passed based only on authorship of this manuscript. Verify each author's profile and qualifying publication record directly on OpenReview. If no author is eligible, determine the submission cap under the official ICML 2027 instructions before submitting.

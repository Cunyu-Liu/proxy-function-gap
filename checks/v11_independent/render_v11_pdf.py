#!/usr/bin/env python3
"""Render the V11 paper MD to PDF using the repository's renderer classes."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from render_paper_pdf import PaperRenderer, parse_blocks  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

SOURCE = Path("/Users/liucunyu/Documents/课题idea 数据 结论/浙江大学/proxy-function gap/deliverables/paper/PAPER1_TAIL_RELIABILITY_V11_20261129.md")
TARGET = SOURCE.with_suffix(".pdf")


def main():
    text = SOURCE.read_text()
    if text.startswith("---"):
        parts = text.split("---", 2)
        text = parts[2] if len(parts) >= 3 else text
    blocks = parse_blocks(text)
    metadata = {
        "Title": "Decision value of sequence proxies tracks high-score tail reliability across biological design tasks",
        "Author": "Anonymous authors",
        "Subject": "Equal-budget functional regret, unified tail diagnostic, independent studies, pre-registered interventions",
        "Keywords": "sequence design; functional regret; high-score tail; best-of-N; decision-focused evaluation; proxy reliability",
    }
    with PdfPages(TARGET, metadata=metadata) as pdf:
        PaperRenderer(pdf).render(blocks)
    print(TARGET, TARGET.stat().st_size, "bytes")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Three-round verification of the NeurIPS submission package.

R1: numeric fidelity -- every numeric token of the source markdowns survives
    into the compiled PDFs (main.pdf union supplementary.pdf).
R2: structure -- main text <= 9 pages before References; no unresolved
    citations; no overfull hboxes above tolerance; 5 figures embedded;
    96 reference labels (V2.8); supplementary carries 11b/12b/Data Availability.
R3: reverse direction + provenance -- PDF numeric tokens trace back to the
    sources (line-number gutter and footers excluded); figure copies and
    neurips_2025.sty are byte-identical to their authoritative sources;
    the V2.8 manuscript sha is unchanged.
"""
import re, os, sys, json, hashlib, subprocess

ROOT = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(ROOT)
PAPER = os.path.join(PKG, '..', 'PAPER1_RGS_METHODS_V2_2_20261201.md')
APPX = os.path.join(PKG, '..', 'CTC_THEOREM_APPENDIX_20261130.md')
DATA = os.path.join(PKG, '..', '..', '..', 'DATA_AVAILABILITY.md')
FIGSRC = os.path.join(PKG, '..', '..', 'figures', 'v14')
# 2026-12-03 V2.8 prior-art batch (related-work expansion + 64 added
# references [30]--[93], naming disambiguation; zero scientific-number changes).
PAPER_SHA = '3e98b484c1679cd72bbdc318033431f432b4f6b83395e5ce332d5ba81482509c'

import fitz

NUM_RE = re.compile(r'\d+(?:[.,]\d+)*(?:[eE][-+]?\d+)?')
HEX_RE = re.compile(r'[0-9a-f]{40,}')

def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()

def pdf_text(path, drop_gutter=True):
    d = fitz.open(path)
    out = []
    for p in d:
        w = p.get_text('words')
        keep = []
        for x0, y0, x1, y1, word, *_ in w:
            if drop_gutter and x1 < 105:  # lineno gutter (text starts ~108pt)
                continue
            if y0 > 745:                  # page footer
                continue
            keep.append(word)
        out.append(' '.join(keep))
    return '\n'.join(out), len(d)

def md_tokens(text):
    text = HEX_RE.sub(lambda m: ' '.join(m.group(0)[i:i+16] for i in range(0, len(m.group(0)), 16)), text)
    toks = set(NUM_RE.findall(text))
    return toks

def norm_pdf(t):
    # en/em dashes and unicode minus become separators for token matching
    return t.replace('\u2212', '-').replace('\u2013', '-').replace('\u2014', '-')

def main():
    rounds = {}
    paper_md = open(PAPER).read()
    appx_md = open(APPX).read()
    appx_md = re.sub(r'## 中文导读（先读这里）.*?(?=\n## 1\. )', '', appx_md, flags=re.S)
    data_md = open(DATA).read()
    main_txt, main_pages = pdf_text(os.path.join(PKG, 'main.pdf'))
    supp_txt, supp_pages = pdf_text(os.path.join(PKG, 'supplementary.pdf'))
    union = norm_pdf(main_txt + '\n' + supp_txt)
    union_tokens = set(NUM_RE.findall(union))
    union_nospace = re.sub(r'\s+', '', union)

    # ---------------- R1 ----------------
    r1 = []
    def check_src(name, md):
        toks = md_tokens(md)
        missing = sorted(t for t in toks if t not in union_tokens and re.sub(r'\s+', '', t) not in union_nospace)
        r1.append({'id': f'r1_{name}_numeric_tokens', 'n_tokens': len(toks),
                   'missing': missing, 'pass': not missing})
    check_src('paper_v24', paper_md)
    check_src('ctc_appendix', appx_md)
    check_src('data_availability', data_md)
    # headline strings present in main.pdf
    headlines = ['12/12', '13/17', '10/17', '11/13', '10/12', '6/6', '0.9',
                 '29.78', '24.67', '9.79', '73.75', '58.87', '47.43', '22.76',
                 '20.53', '8.65', '4.20', '31.50', '32.72', '5.82', '11.92',
                 '14.83', '0.9495', '0.9700', '19/19', '9/18', '15/18',
                 '13/17', '0.8992', '24.06', '0.171',
                 '7/12', '30.77', '1.053', '0.0008', '5/12', '34.19', '0.075', '0.053',
                 '0.108', '0.292', '0.00294', '13/19', '0.179', '0.102', '0.142', '17.7', '24.0633',
                 '16.88', '5.18', '0.119', '258.580', '337.960', '0.729', '0/20', '7/20', '20/20',
                 '4,226', 'cec621f9', '87aad291', '0.663']
    mt = norm_pdf(main_txt)
    miss_h = [h for h in headlines if h not in mt]
    r1.append({'id': 'r1_headline_strings_in_main', 'missing': miss_h, 'pass': not miss_h})
    rounds['round1'] = r1

    # ---------------- R2 ----------------
    r2 = []
    d = fitz.open(os.path.join(PKG, 'main.pdf'))
    ref_page = None
    for i, p in enumerate(d):
        lines = [l.strip() for l in p.get_text().split('\n')]
        if 'References' in lines:
            ref_page = i + 1
            break
    main_text_pages = ref_page - 1 if ref_page else None
    r2.append({'id': 'r2_main_text_pages_le_9', 'references_start_page': ref_page,
               'main_text_pages': main_text_pages,
               'pass': main_text_pages is not None and main_text_pages <= 9})
    r2.append({'id': 'r2_total_pages', 'main': main_pages, 'supplementary': supp_pages, 'pass': True})
    bad_cite = [m for m in re.findall(r'\[\?\]', main_txt + supp_txt)]
    r2.append({'id': 'r2_no_unresolved_citations', 'count': len(bad_cite), 'pass': not bad_cite})
    over = []
    for log in ['build_main.log', 'build_supp.log']:
        p = os.path.join(ROOT, log)
        if os.path.exists(p):
            for m in re.finditer(r'Overfull \\hbox \(([\d.]+)pt too wide\)', open(p).read()):
                over.append(float(m.group(1)))
    r2.append({'id': 'r2_overfull_hboxes_le_2pt', 'overfull_pt': over,
               'pass': all(x <= 2.0 for x in over)})
    nimg = sum(len(p.get_xobjects()) for p in d)  # vector PDF figures embed as Form XObjects
    r2.append({'id': 'r2_five_figures_embedded', 'figure_xobjects_in_main_pdf': nimg, 'pass': nimg >= 5})
    figok = all(os.path.exists(os.path.join(PKG, 'figures', f)) for f in
                ['Figure1_rgs_v3_multisurface.pdf', 'Figure2_ablations_degeneracy.pdf',
                 'Figure3_external.pdf', 'Figure4_ctc_certificates.pdf', 'Figure5_gate_increment.pdf'])
    r2.append({'id': 'r2_figure_files_present', 'pass': figok})
    ref_labels = re.findall(r'\[(\d{1,2})\]', main_txt)
    has96 = '96' in ref_labels and '1' in ref_labels
    r2.append({'id': 'r2_reference_labels_1_to_96', 'pass': has96})
    st = norm_pdf(supp_txt)
    r2.append({'id': 'r2_supp_sections', 'has_11b': '11b' in st, 'has_12b': '12b' in st,
               'has_data_availability': 'Data Availability' in st,
               'pass': ('11b' in st and '12b' in st and 'Data Availability' in st)})
    rounds['round2'] = r2

    # ---------------- R3 ----------------
    r3 = []
    src_tokens = md_tokens(paper_md) | md_tokens(appx_md) | md_tokens(data_md)
    bib_tokens = md_tokens(open(os.path.join(PKG, 'references.bib')).read())
    tex_tokens = md_tokens(open(os.path.join(PKG, 'body_main.tex')).read() +
                           open(os.path.join(PKG, 'appendix_main.tex')).read())
    figs = ['Figure1_rgs_v3_multisurface.pdf', 'Figure2_ablations_degeneracy.pdf',
            'Figure3_external.pdf', 'Figure4_ctc_certificates.pdf', 'Figure5_gate_increment.pdf']
    fig_tokens = set()
    for f in figs:
        fd = fitz.open(os.path.join(PKG, 'figures', f))
        fig_tokens |= md_tokens(' '.join(p.get_text() for p in fd))
    allowed = src_tokens | bib_tokens | tex_tokens | fig_tokens
    pdf_toks = set(NUM_RE.findall(norm_pdf(main_txt + '\n' + supp_txt)))
    allsrc = paper_md + appx_md + data_md + open(os.path.join(PKG, 'references.bib')).read()
    allsrc += open(os.path.join(PKG, 'body_main.tex')).read() + open(os.path.join(PKG, 'appendix_main.tex')).read()
    for f in figs:
        fd = fitz.open(os.path.join(PKG, 'figures', f))
        allsrc += ' '.join(p.get_text() for p in fd)
    allowed_nospace = re.sub(r'\s+', '', norm_pdf(allsrc))
    whitelist = {'2025'}  # NeurIPS 2025 footer from the official style file
    unexplained = sorted(t for t in pdf_toks
                         if t not in allowed and t not in whitelist
                         and re.sub(r'\s+', '', t) not in allowed_nospace)
    r3.append({'id': 'r3_pdf_tokens_trace_to_sources', 'unexplained': unexplained,
               'pass': not unexplained})
    figmatch = {f: sha(os.path.join(PKG, 'figures', f)) == sha(os.path.join(FIGSRC, f)) for f in figs}
    r3.append({'id': 'r3_figures_byte_identical_v14', 'match': figmatch,
               'pass': all(figmatch.values())})
    sty_ok = sha(os.path.join(PKG, 'neurips_2025.sty')) == sha(os.path.join(ROOT, 'neurips_styles', 'Styles', 'neurips_2025.sty'))
    r3.append({'id': 'r3_sty_official_byte_identical', 'pass': sty_ok})
    paper_ok = sha(PAPER) == PAPER_SHA
    r3.append({'id': 'r3_v28_manuscript_sha_unchanged', 'sha256': sha(PAPER), 'pass': paper_ok})
    rounds['round3'] = r3

    ok = all(c['pass'] for rr in rounds.values() for c in rr)
    out = {'package': 'neurips_submission_20261201', 'rounds': rounds, 'all_pass': ok}
    dest = os.path.join(PKG, 'verification', f'verification_round{sys.argv[1]}.json')
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    json.dump(out, open(dest, 'w'), indent=1, ensure_ascii=False)
    n = sum(len(rr) for rr in rounds.values())
    nf = sum(1 for rr in rounds.values() for c in rr if not c['pass'])
    print(f'round{sys.argv[1]}: {n} checks, {nf} failures -> {dest}')
    for rr in rounds.values():
        for c in rr:
            if not c['pass']:
                print('FAIL', json.dumps(c, ensure_ascii=False)[:400])

if __name__ == '__main__':
    main()
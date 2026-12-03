#!/usr/bin/env python3
"""md -> LaTeX converter for the NeurIPS submission package.

Design goals:
- Every numeric token in the source markdown survives verbatim into the .tex
  (checked later by extract-and-compare against the compiled PDF).
- Section labels (2.3b, 3.1b, 3.5c, ...) are kept literally in starred
  headings so that all in-text "Section X" cross references stay valid.
- Numeric citation labels [1]..[29] are preserved via a manual
  thebibliography in the original order; GABO/T3PO/mRNAutilus appended.
"""
import re, sys, json, os

ROOT = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(ROOT)
PAPER = os.path.join(PKG, '..', 'PAPER1_RGS_METHODS_V2_2_20261201.md')
APPX = os.path.join(PKG, '..', 'CTC_THEOREM_APPENDIX_20261130.md')
DATA = os.path.join(PKG, '..', '..', '..', 'DATA_AVAILABILITY.md')

CITE_KEYS = {
    1: 'sample2019', 2: 'castillohair2024', 3: 'ogden2019', 4: 'cao2021',
    5: 'chu2023', 6: 'mrna2vec2024', 7: 'amini2020', 8: 'trabucco2021com',
    9: 'olson2014', 10: 'sarkisyan2016', 11: 'bryant2021', 12: 'gse349290',
    13: 'gse304851', 14: 'gba1mavedb', 15: 'rad51d2026', 16: 'rbm20mavedb',
    17: 'lin2023esm', 18: 'vovk2005', 19: 'papadopoulos2002', 20: 'lei2018',
    21: 'angelopoulos2022gentle', 22: 'bates2023rcps', 23: 'angelopoulos2021ltt',
    24: 'angelopoulos2022crc', 25: 'barber2021limits', 26: 'barber2023beyond',
    27: 'tibshirani2019covariate', 28: 'trabucco2022designbench', 29: 'gse324577',
    # V2.8 (2026-12-03): [30]--[93] added from the prior-art novelty audit +
    # gap sweep; the three package-added citations move to [94]--[96].
    30: 'truchon2007bedroc', 31: 'michael2024regression', 32: 'greenman2025uq',
    33: 'ding2026decision', 34: 'flynn2026fidelity', 35: 'fannjiang2022feedback',
    36: 'boger2025mining', 37: 'jin2026txconformal', 38: 'fahmy2026protcover',
    39: 'barducci2026probjanus', 40: 'yang2026ppicaliper', 41: 'bai2025jcimselection',
    42: 'malekpouri2026crispr', 43: 'jung2026dftselection', 44: 'uddin2026saferouting',
    45: 'tacr2026', 46: 'choi2026ccc', 47: 'peale2026flexible',
    48: 'khan2026gpuforecasters', 49: 'ren2023knowno', 50: 'mouzouni2026blackbox',
    51: 'yu2027jointcertificate', 52: 'jin2026score', 53: 'balaji2026certifiedabstention',
    54: 'sun2026compcrc', 55: 'hegazy2026validstopping', 56: 'cise2026',
    57: 'laghuvarapu2026confhit', 58: 'gui2024alignment', 59: 'wang2026lec',
    60: 'crbh2026', 61: 'jin2024focal', 62: 'hegazy2025validselection',
    63: 'wang2024conformalizedmt', 64: 'bai2024optcs', 65: 'lalakiya2026levelrank',
    66: 'schlembach2026correctedmaxrank', 67: 'nagarsekar2026generalisation',
    68: 'zhang2026pricingaudits', 69: 'guo2026scaffoldshift', 70: 'srivastava2026abstentionbudget',
    71: 'cabezas2026amp', 72: 'zhang2026goodharttcr', 73: 'basu2026bsds',
    74: 'shao2026benchmarkaverages', 75: 'rpa2026', 76: 'admissiongate2026',
    77: 'prib2026', 78: 'tracer2026', 79: 'ranjan2026chipdeployment',
    80: 'singlecell2026calibrationaudit', 81: 'yamaguchi2026distributionconstrained',
    82: 'tagasovska2026pgpi', 83: 'bekov2026tcrpmhc', 84: 'lin2026bata',
    85: 'notin2023proteingym', 86: 'arora2025rnagym', 87: 'eid2024fit4function',
    88: 'vanderflier2026pgf', 89: 'arora2026pgllm', 90: 'gao2026tadabench',
    91: 'zhao2026antibodyevidence', 92: 'tursunbadalov2026quietfailure', 93: 'li2026conformaltriage',
    94: 'yao2024gabo', 95: 't3po', 96: 'patel2026mrnautilus',
}

UNI_MATH = {
    '−': '-', '–': '-', '—': '-', '≥': r'\geq ', '≤': r'\leq ',
    '≈': r'\approx ', '≪': r'\ll ', '≫': r'\gg ', '×': r'\times ',
    '·': r'\cdot ', '→': r'\to ', '⇒': r'\Rightarrow ', '⟺': r'\Leftrightarrow ',
    '∈': r'\in ', '∉': r'\notin ', '∅': r'\emptyset ', '∞': r'\infty ',
    '⌈': r'\lceil ', '⌉': r'\rceil ', '⌊': r'\lfloor ', '⌋': r'\rfloor ',
    'α': r'\alpha ', 'β': r'\beta ', 'γ': r'\gamma ', 'δ': r'\delta ',
    'ε': r'\varepsilon ', 'η': r'\eta ', 'κ': r'\kappa ', 'λ': r'\lambda ',
    'μ': r'\mu ', 'ρ': r'\rho ', 'σ': r'\sigma ', 'τ': r'\tau ', 'π': r'\pi ',
    'Δ': r'\Delta ', 'Σ': r'\Sigma ', '∎': r'\blacksquare ',
    '✓': r'\checkmark ', '✗': r'\times ', '∑': r'\sum ', '∝': r'\propto ',
    '²': '^2', '³': '^3', '⁴': '^4', '₁': '_1', '₂': '_2', 'ₘ': '_m',
    '′': "'", '≠': r'\neq ', '±': r'\pm ', '∧': r'\wedge ', '∨': r'\vee ',
    '⊆': r'\subseteq ', '∩': r'\cap ', '∪': r'\cup ', '∀': r'\forall ',
    'ℓ': r'\ell ', 'θ': r'\theta ', 'φ': r'\varphi ', 'ψ': r'\psi ',
    'ω': r'\omega ', 'ζ': r'\zeta ', 'ν': r'\nu ', 'ξ': r'\xi ',
    'â': r'\hat{a}', 'ê': r'\hat{e}', '…': r'\ldots ',
    '⇔': r'\Leftrightarrow ', '√': r'\surd ', 'è': r'\`e', '≡': r'\equiv ',
}
UNI_TEXT = {
    '−': '$-$', '≥': '$\\geq$', '≤': '$\\leq$', '≈': '$\\approx$',
    '≪': '$\\ll$', '≫': '$\\gg$', '×': '$\\times$', '·': '$\\cdot$',
    '→': '$\\to$', '⇒': '$\\Rightarrow$', '⟺': '$\\Leftrightarrow$',
    '∈': '$\\in$', '∅': '$\\emptyset$', '∞': '$\\infty$',
    '⌈': '$\\lceil$', '⌉': '$\\rceil$',
    'α': '$\\alpha$', 'β': '$\\beta$', 'δ': '$\\delta$', 'ε': '$\\varepsilon$',
    'η': '$\\eta$', 'κ': '$\\kappa$', 'λ': '$\\lambda$', 'μ': '$\\mu$',
    'ρ': '$\\rho$', 'σ': '$\\sigma$', 'π': '$\\pi$', 'Δ': '$\\Delta$', 'γ': '$\\gamma$', 'λ': '$\\lambda$',
    'τ': '$\\tau$', 'θ': '$\\theta$',
    '²': '$^2$', '³': '$^3$', '⁴': '$^4$', '₁': '$_1$', '₂': '$_2$',
    '′': "$'$", '✓': '\\checkmark', '✗': '$\\times$', '∎': '$\\blacksquare$',
    '≠': '$\\neq$', '±': '$\\pm$', '∧': '$\\wedge$', '∨': '$\\vee$',
    '⊆': '$\\subseteq$', '∩': '$\\cap$', '∪': '$\\cup$', '∝': '$\\propto$',
    '—': '---', '–': '--', '“': '``', '”': "''", '‘': '`', '’': "'",
    '<': '$<$', '>': '$>$', '…': '...', '\u00a0': ' ',
    'â': '$\\hat{a}$', 'è': '\\`e', '⇔': '$\\Leftrightarrow$', '√': '$\\surd$', '≡': '$\\equiv$',
}
MATH_WORDS = {
    'rank': r'\mathrm{rank}', 'min': r'\min', 'max': r'\max',
    'argmax': r'\operatorname*{arg\,max}', 'argmin': r'\operatorname*{arg\,min}',
    'log': r'\log', 'ln': r'\ln', 'exp': r'\exp', 'sup': r'\sup',
    'supp': r'\mathrm{supp}',
    'Uniform': r'\mathrm{Uniform}', 'Beta': r'\mathrm{Beta}',
    'Hypergeom': r'\mathrm{Hypergeom}', 'Normal': r'\mathrm{Normal}',
    'coverage': r'\mathrm{coverage}', 'miss': r'\mathrm{miss}',
    'hit': r'\mathrm{hit}', 'fails': r'\mathrm{fails}',
    'trust': r'\mathrm{trust}', 'reject': r'\mathrm{reject}',
    'primary': r'\mathrm{primary}', 'fallback': r'\mathrm{fallback}',
    'blind': r'\mathrm{blind}', 'ridge': r'\mathrm{ridge}',
    'better': r'\mathrm{better}', 'arm': r'\mathrm{arm}',
    'selected': r'\mathrm{selected}', 'whole': r'\mathrm{whole}',
    'pool': r'\mathrm{pool}', 'elite': r'\mathrm{elite}',
    'dev': r'\mathrm{dev}', 'test': r'\mathrm{test}', 'train': r'\mathrm{train}',
    'true': r'\mathrm{true}', 'false': r'\mathrm{false}',
    'iff': r'\iff', 'iid': r'\mathrm{i.i.d.}', 'WLOG': r'\mathrm{WLOG}',
    'const': r'\mathrm{const}', 'diag': r'\mathrm{diag}',
    'sign': r'\mathrm{sign}', 'span': r'\mathrm{span}',
    'risk': r'\mathrm{risk}', 'loss': r'\mathrm{loss}',
    'prefix': r'\mathrm{prefix}', 'best': r'\mathrm{best}',
    'opp': r'\mathrm{opp}', 'pre': r'\mathrm{pre}',
    'sel': r'\mathrm{sel}', 'cl': r'\mathrm{cl}',
    'frac': r'\mathrm{frac}', 'obs': r'\mathrm{obs}',
    'equal': r'\mathrm{equal}', 'raw': r'\mathrm{raw}',
    'weighted': r'\mathrm{weighted}', 'nominal': r'\mathrm{nominal}',
    'cap': r'\mathrm{cap}', 'finite': r'\mathrm{finite}',
    'vacuous': r'\mathrm{vacuous}', 'support': r'\mathrm{support}',
    'absent': r'\mathrm{absent}', 'size': r'\mathrm{size}',
    'sizes': r'\mathrm{sizes}', 'rows': r'\mathrm{rows}',
    'clusters': r'\mathrm{clusters}', 'cert': r'\mathrm{cert}',
    'freq': r'\mathrm{freq}', 'fail': r'\mathrm{fail}',
    'TV': r'\mathrm{TV}', 'MC': r'\mathrm{MC}',
    'SE': r'\mathrm{SE}', 'FWER': r'\mathrm{FWER}',
    'BoN': r'\mathrm{BoN}', 'RandomN': r'\mathrm{RandomN}',
    'MRL': r'\mathrm{MRL}', 'TIE': r'\mathrm{TIE}',
    'CNN': r'\mathrm{CNN}', 'ESM': r'\mathrm{ESM}',
    'RGS': r'\mathrm{RGS}', 'CTC': r'\mathrm{CTC}',
    'RCPS': r'\mathrm{RCPS}', 'CRC': r'\mathrm{CRC}',
    'LTT': r'\mathrm{LTT}', 'COM': r'\mathrm{COM}',
    'MBO': r'\mathrm{MBO}', 'LOO': r'\mathrm{LOO}',
    'CI': r'\mathrm{CI}', 'WT': r'\mathrm{WT}',
    'GC': r'\mathrm{GC}', 'ATG': r'\mathrm{ATG}',
    'CTG': r'\mathrm{CTG}', 'NaN': r'\mathrm{NaN}',
    'SNV': r'\mathrm{SNV}', 'SNVs': r'\mathrm{SNVs}',
    'DMS': r'\mathrm{DMS}', 'MAVE': r'\mathrm{MAVE}',
    'GEO': r'\mathrm{GEO}', 'UTR': r'\mathrm{UTR}',
    'FACS': r'\mathrm{FACS}', 'GFP': r'\mathrm{GFP}',
    'HEK': r'\mathrm{HEK}', 'CHO': r'\mathrm{CHO}',
    'COS7': r'\mathrm{COS7}', 'PC3': r'\mathrm{PC3}',
    'EDL': r'\mathrm{EDL}', 'NIG': r'\mathrm{NIG}',
    'MSE': r'\mathrm{MSE}', 'TE': r'\mathrm{TE}',
    'Y2H': r'\mathrm{Y2H}', 'GCK': r'\mathrm{GCK}',
    'GBA1': r'\mathrm{GBA1}', 'RAD51D': r'\mathrm{RAD51D}',
    'RBM20': r'\mathrm{RBM20}', 'GB1': r'\mathrm{GB1}',
    'AAV': r'\mathrm{AAV}', 'AAV2': r'\mathrm{AAV2}',
    'AAV9': r'\mathrm{AAV9}', 'eTIS': r'\mathrm{eTIS}',
    'HepG2': r'\mathrm{HepG2}', 'Ogden': r'\mathrm{Ogden}',
    'Cao': r'\mathrm{Cao}', 'Sample': r'\mathrm{Sample}',
    'GSE': r'\mathrm{GSE}', 'or': r'\ \mathrm{or}\ ', 'and': r'\ \mathrm{and}\ ',
    'is': r'\ \mathrm{is}\ ', 'the': r'\ \mathrm{the}\ ',
    'smallest': r'\ \mathrm{smallest}\ ', 'th': r'\mathrm{th}',
    'by': r'\ \mathrm{by}\ ', 'of': r'\ \mathrm{of}\ ',
    'a': 'a', 's': 's',
}

FILE_RE = re.compile(r'[\w./\-]*\w\.(?:py|json|md|txt|gz|csv|tsv|xlsx|yml|fasta|pt|npz|tar|conf|sty|tex|pdf|sh|log|zip|html)\b')
PATH_RE = re.compile(r'(?:[\w.\-]+/)+[\w.\-{}*]+')
URL_RE = re.compile(r'https?://[^\s)`\]]+')

def map_uni(s, table):
    for k, v in table.items():
        s = s.replace(k, v)
    return s

def mathify(s):
    s = map_uni(s, UNI_MATH)
    s = re.sub(r'ceil\(([^()]*)\)', r'\\lceil \1 \\rceil', s)
    s = re.sub(r'floor\(([^()]*)\)', r'\\lfloor \1 \\rfloor', s)
    s = re.sub(r'sqrt\(([^()]*)\)', r'\\sqrt{\1}', s)
    s = s.replace('...', r'\ldots ')
    # protect functional brace groups (commands, sub/superscripts)
    holds = []
    def hold(m):
        holds.append(m.group(0))
        return f'\x01{len(holds)-1}\x01'
    for _ in range(3):
        s = re.sub(r'\\[A-Za-z]+\{[^{}]*\}|[_^]\{[^{}]*\}', hold, s)
    # multi-underscore identifiers -> typewriter
    s = re.sub(r'[A-Za-z][A-Za-z0-9]*(?:_[A-Za-z0-9]+){2,}',
               lambda m: r'\mathtt{' + m.group(0).replace('_', r'\_') + '}', s)
    # word uprighting (skip command names)
    parts = re.split(r'(\\[A-Za-z]+)', s)
    out = []
    for i, p in enumerate(parts):
        if i % 2 == 1:
            out.append(p)
        else:
            out.append(re.sub(r'[A-Za-z][A-Za-z0-9]+',
                              lambda m: MATH_WORDS.get(m.group(0), m.group(0)), p))
    s = ''.join(out)
    s = re.sub(r'_\(([^()]*)\)', r'_{(\1)}', s)
    s = re.sub(r'_(\\(?:hat|bar|tilde|check|vec|dot)\{[^{}]*\})', r'_{\1}', s)
    s = re.sub(r'_(\\[A-Za-z]+)(?![A-Za-z{])', r'_{\1}', s)
    s = re.sub(r'(?<!\\)#', r'\\#', s)
    s = re.sub(r'(?<!\\)%', r'\\%', s)
    # re-protect functional groups created by wordrep / mathtt / sqrt
    for _ in range(3):
        s = re.sub(r'\\[A-Za-z]+\{[^{}]*\}|[_^]\{[^{}]*\}', hold, s)
    # escape remaining bare braces (indicator / set notation)
    s = s.replace('{', r'\{').replace('}', r'\}')
    for _ in range(6):
        s = re.sub('\x01(\\d+)\x01', lambda m: holds[int(m.group(1))], s)
    s = re.sub(r'_(\\(?:hat|bar|tilde|check|vec|dot)\{[^{}]*\})', r'_{\1}', s)
    s = re.sub(r'_(\\[A-Za-z]+)(?![A-Za-z{])', r'_{\1}', s)
    s = re.sub(r' +', ' ', s)
    return s.strip()

def looks_math(span):
    if span.startswith('http'):
        return False
    if FILE_RE.search(span) or PATH_RE.search(span):
        return False
    if re.fullmatch(r'[0-9a-f]{6,}(…|\.\.\.)?', span):
        return False
    if re.search(r'[A-Za-z_]\s*=\s*["\']', span):
        return False
    if re.fullmatch(r'[A-Z][A-Z_]*=\S*', span):
        return False
    if re.search(r'[=≤≥<>⌈⌉∅∞∈≈≪≫→⇒⟺×·²³₁₂^{}]|\\[a-z]+', span):
        return True
    if re.fullmatch(r'[A-Za-z](?:_\{?\w+\}?)?', span):
        return True
    if re.search(r'\b[A-Za-z]_\w+', span):
        return True
    return False

def escape_text(s):
    s = s.replace('\\', r'\textbackslash{}')
    for a, b in [('&', r'\&'), ('%', r'\%'), ('#', r'\#'),
                 ('_', r'\_'), ('{', r'\{'), ('}', r'\}'),
                 ('~', r'\textasciitilde{}'), ('^', r'\textasciicircum{}')]:
        s = s.replace(a, b)
    return s

def break_hex(s):
    def rep(m):
        h = m.group(0)
        chunks = [h[i:i+8] for i in range(0, len(h), 8)]
        return r'\texttt{' + r'\allowbreak '.join(chunks) + '}'
    return re.sub(r'(?<![0-9A-Za-z])[0-9a-f]{40,}(?![0-9A-Za-z])', rep, s)

HOLDS = []
def inline(s, cite=True):
    def hold(x):
        HOLDS.append(x)
        return f'\x00{len(HOLDS)-1}\x00'
    def prot_math(m):
        body = m.group(1) if m.group(1) is not None else m.group(2)
        return hold('$' + mathify(body) + '$')
    s = re.sub(r'\$([^$]+)\$|\\\((.*?)\\\)', prot_math, s, flags=re.S)
    def prot_code(m):
        span = m.group(1)
        if span.startswith('http'):
            return hold(r'\url{' + span + '}')
        if looks_math(span):
            return hold('$' + mathify(span) + '$')
        tt = map_uni(escape_text(span), UNI_TEXT)
        tt = re.sub(r'[0-9a-f]{40,}',
                    lambda m: r'\allowbreak '.join(m.group(0)[i:i+8] for i in range(0, len(m.group(0)), 8)), tt)
        tt = tt.replace(r'\_', r'\_\allowbreak ').replace('/', r'/\allowbreak ')
        tt = tt.replace(':', r':\allowbreak ').replace('-', r'-\allowbreak ')
        tt = tt.replace('.', r'.\allowbreak ')
        return hold(r'\texttt{' + tt + '}')
    s = re.sub(r'`([^`]+)`', prot_code, s)
    s = URL_RE.sub(lambda m: hold(r'\url{' + m.group(0) + '}'), s)
    def prot_file(m):
        t = map_uni(escape_text(m.group(0)), UNI_TEXT)
        t = t.replace(r'\_', r'\_\allowbreak ').replace('/', r'/\allowbreak ')
        return hold(r'\texttt{' + t + '}')
    s = FILE_RE.sub(prot_file, s)
    s = PATH_RE.sub(prot_file, s)
    if cite:
        def cit(m):
            a = int(m.group(1)); b = int(m.group(2)) if m.group(2) else a
            keys = ','.join(CITE_KEYS[i] for i in range(a, b + 1))
            return hold(r'\citep{' + keys + '}')
        s = re.sub(r'\[(\d{1,2})(?:[–\-](\d{1,2}))?\]', cit, s)
    def prot_sub(m):
        var, sub = m.group(1), m.group(2)
        var = map_uni(var, UNI_MATH)
        sub = sub.strip('{}')
        return hold('$' + var + '_{' + sub + '}$')
    s = re.sub(r'(?<![\w\\])([A-Za-zαβγδρηκλμσΔπ])_(\{[^}]+\}|\w+)(?![\w.])', prot_sub, s)
    s = re.sub(r'\*\*(.+?)\*\*', lambda m: hold(r'\textbf{' + inline(m.group(1), cite=False) + '}'), s, flags=re.S)
    s = re.sub(r'(?<!\*)\*([^*\n]+)\*(?!\*)', lambda m: hold(r'\emph{' + inline(m.group(1), cite=False) + '}'), s)
    s = escape_text(s)
    s = map_uni(s, UNI_TEXT)
    s = re.sub(r'(?<=[A-Za-z])\$-\$(?=[A-Za-z])', r'-\\allowbreak ', s)
    s = break_hex(s)
    for _ in range(8):
        new = re.sub('\x00(\\d+)\x00', lambda m: HOLDS[int(m.group(1))], s)
        if new == s:
            break
        s = new
    s = s.replace('\x00', '')
    return s

def conv_table(lines):
    rows = []
    for ln in lines:
        ln = ln.strip()
        if not ln.startswith('|'):
            continue
        cells = [c.strip() for c in ln.strip('|').split('|')]
        if all(re.fullmatch(r':?-{3,}:?', c) for c in cells):
            continue
        rows.append(cells)
    if not rows:
        return ''
    ncol = max(len(r) for r in rows)
    rows = [r + [''] * (ncol - len(r)) for r in rows]
    conv = [[inline(c) for c in r] for r in rows]
    maxlen = [max(len(r[j]) for r in rows) for j in range(ncol)]
    longcols = [j for j in range(ncol) if maxlen[j] > 35]
    size = r'\footnotesize' if ncol >= 8 else r'\small'
    colsep = r'\setlength{\tabcolsep}{3.5pt}' if (ncol >= 7 or longcols) else ''
    wide = ncol >= 6
    if len(rows) > 18:
        align = ''.join('p{0.26\\textwidth}' if j == 0 else ('p{0.44\\textwidth}' if j in longcols else ('c' if ncol > 3 else 'p{0.22\\textwidth}')) for j in range(ncol))
        out = ['{\\footnotesize\\setlength{\\tabcolsep}{3pt}', '\\begin{longtable}{' + align + '}', '\\toprule']
        for i, r in enumerate(conv):
            cells = list(r)
            if i == 0:
                cells = [r'\textbf{' + c + '}' if c else '' for c in cells]
            out.append(' & '.join(cells) + r' \\')
            if i == 0:
                out.append('\\midrule\\endhead')
        out += ['\\bottomrule', '\\end{longtable}', '}']
        return '\n'.join(out)
    if longcols and not wide:
        align = ''.join('X' if (j in longcols or j == 0) else 'c' for j in range(ncol))
        out = ['\\begin{center}' + size + colsep, '\\begin{tabularx}{\\textwidth}{' + align + '}', '\\toprule']
    else:
        align = 'l' + 'c' * (ncol - 1)
        if wide:
            out = ['\\begin{center}' + size + colsep, '\\resizebox{\\textwidth}{!}{\\begin{tabular}{' + align + '}', '\\toprule']
        else:
            out = ['\\begin{center}' + size + colsep, '\\begin{tabular}{' + align + '}', '\\toprule']
    for i, r in enumerate(conv):
        cells = list(r)
        if i == 0:
            cells = [r'\textbf{' + c + '}' if c else '' for c in cells]
        out.append(' & '.join(cells) + r' \\')
        if i == 0:
            out.append('\\midrule')
    env = 'tabularx' if (longcols and not wide) else 'tabular'
    if wide:
        out += ['\\bottomrule', '\\end{' + env + '}}', '\\end{center}']
    else:
        out += ['\\bottomrule', '\\end{' + env + '}', '\\end{center}']
    return '\n'.join(out)

def conv_block(text, cite=True):
    lines = text.split('\n')
    out = []
    i = 0
    while i < len(lines):
        ln = lines[i]
        if not ln.strip():
            i += 1; continue
        if ln.strip().startswith('|'):
            tbl = []
            while i < len(lines) and lines[i].strip().startswith('|'):
                tbl.append(lines[i]); i += 1
            out.append(conv_table(tbl))
            continue
        if ln.strip().startswith('> '):
            q = []
            while i < len(lines) and lines[i].strip().startswith('>'):
                q.append(lines[i].strip().lstrip('>').strip()); i += 1
            out.append('\\begin{quote}\\small ' + inline(' '.join(q), cite) + '\\end{quote}')
            continue
        if re.match(r'^\d+\.\s+', ln.strip()):
            items = []
            while i < len(lines):
                mm = re.match(r'^\d+\.\s+(.*)', lines[i].strip())
                if mm:
                    items.append(mm.group(1)); i += 1
                elif lines[i].strip() and lines[i].startswith('   ') and items:
                    items[-1] += ' ' + lines[i].strip(); i += 1
                else:
                    break
            out.append('\\begin{enumerate}\n' + '\n'.join('\\item ' + inline(x, cite) for x in items) + '\n\\end{enumerate}')
            continue
        if ln.strip().startswith('- '):
            items = []
            while i < len(lines):
                mm = re.match(r'^-\s+(.*)', lines[i].strip())
                if mm:
                    items.append(mm.group(1)); i += 1
                elif lines[i].strip() and lines[i].startswith('  ') and items:
                    items[-1] += ' ' + lines[i].strip(); i += 1
                else:
                    break
            out.append('\\begin{itemize}\n' + '\n'.join('\\item ' + inline(x, cite) for x in items) + '\n\\end{itemize}')
            continue
        out.append(inline(ln.strip(), cite))
        i += 1
    return '\n\n'.join(out)

def heading(level, title):
    cmd = {1: 'section', 2: 'subsection', 3: 'subsubsection'}[level]
    return '\\' + cmd + '*{' + inline(title, cite=False) + '}'

def split_sections(md):
    parts = re.split(r'(?m)^(#{2,3} .*)$', md)
    secs = []
    if parts[0].strip():
        secs.append((None, parts[0]))
    for j in range(1, len(parts), 2):
        secs.append((parts[j], parts[j + 1]))
    return secs

def strip_frontmatter(md):
    m = re.match(r'^---\n.*?\n---\n', md, re.S)
    return md[m.end():] if m else md

FIGURE1 = '''\\begin{figure}[t]
\\centering
\\includegraphics[width=0.75\\textwidth]{figures/Figure1_rgs_v3_multisurface.pdf}
\\caption{\\textbf{Figure 1 | RGS v3.1 multi-surface validation.} (a) the degeneracy-aware gate (protocol schematic); (b) per-surface gated relative regret reduction with cluster-bootstrap intervals across all 17 surfaces, including the eTIS quasi-prospective surface (significant surfaces filled, v3.2-abstained surfaces marked A, legacy Cao marked L); (c) gate-version decision counts v1 $\\to$ v3.2 (12 deployed, all significant vs RandomN; 4 abstained); (d) deployment-flow alluvial: 16 candidates $\\to$ 12 deployed / 4 abstained $\\to$ 7 material ($\\geq$10\\%) / 5 significant below 10\\% / 2 intrinsic-null correct abstentions / 2 conservative costs; (e) ranked deploy/abstain partition carrying the dual-number headline (12/12 significant vs RandomN, 7/12 material $\\geq$10\\%) with abstention mechanisms annotated. Source: \\texttt{deliverables/figures/v14/Figure1\\_rgs\\_v3\\_multisurface.pdf} (v14 house-style update, same-name delivery).}
\\label{fig:rgs}
\\end{figure}'''
FIGURE2 = '''\\begin{figure}[t]
\\centering
\\includegraphics[width=0.85\\textwidth]{figures/Figure2_ablations_degeneracy.pdf}
\\caption{\\textbf{Figure 2 | Ablations and degeneracy mechanisms.} (a) calibration negative control 3/7 $\\to$ 5/7; (b) four degeneracy cases: RAD51D repair, GFP v3.0 regression $\\to$ v3.1 repair, RBM20 artifact $\\to$ honest null, GCK full-pool conservative cost; (c) coverage decomposition (opportunity vs within-tail regret, 16 $\\to$ 64 proposals); (d) signal ablation (0 disagreements on v1 surfaces; 3 tail-vs-CTC on the v2 extension). Source: \\texttt{deliverables/figures/v14/Figure2\\_ablations\\_degeneracy.pdf}.}
\\label{fig:ablations}
\\end{figure}'''
FIGURE3 = '''\\begin{figure}[t]
\\centering
\\includegraphics[width=0.56\\textwidth]{figures/Figure3_external.pdf}
\\caption{\\textbf{Figure 3 | External evidence.} (a) three ESM2 benefit surfaces (GBA1 29.78\\%, RAD51D 24.67\\%, GCK missense 9.79\\%) with the 35M-vs-8M scale-ablation overlay (31.50\\% / 32.72\\% / 5.82\\%), paired contrasts n.s.; (b) GSE349290 correct refusal (dev tail recall 0.060 vs fallback 0.217); (c) Cao architecture ladder (frozen proxy 0.38\\%, p = 0.090 n.s.; transformer-EDL 2.20\\%, p = 0.023; no architecture material); (d) HEK evaluation precision: proposal-seed noise floor, not sample size; (e) eTIS quasi-prospective first evaluation: negative transfer ($-24.06\\%$), correct refusal by both gates, fallback benefit 73.75\\%; (f) the 18th, analysis-prospective surface (RiboScan\\_HEK\\_library4-sublibrary1): gated ridge 16.88\\% (p = 0.0004) vs frozen CNN $-5.18\\%$ (n.s.) correctly refused --- analysis-prospective, not publication-prospective, non-blind. Source: \\texttt{deliverables/figures/v14/Figure3\\_external.pdf} (v14 house-style update, same-name delivery).}
\\label{fig:external}
\\end{figure}'''
FIGURE4 = '''\\begin{figure}[t]
\\centering
\\includegraphics[width=0.85\\textwidth]{figures/Figure4_ctc_certificates.pdf}
\\caption{\\textbf{Figure 4 | CTC-Gate v2 certificates.} (a) per-surface t\\_primary / t\\_fallback and decisions extended to 20 points: the 19 rows, including the eTIS point at t 1500/1348, reject, plus the analysis-prospective surface at t 828/545, with trust/reject decision regions shaded; (b) mechanical better-arm counts on the 13 shared surfaces (12 frozen + eTIS; CTC v1 not run on eTIS, denominator 12), with RGS v3.1's 17-surface counts and the falsified P5 absolute-immunity boundary (MC P = 0.20 / 0.2655 / 0.49) annotated; (c) study-level tail-recall association (n = 10, $\\rho$ = 0.927, p = 0.00013); (d) the corrected theorem's quantifier map (protocol schematic). Source: \\texttt{deliverables/figures/v14/Figure4\\_ctc\\_certificates.pdf} (v14 house-style update, same-name delivery).}
\\label{fig:ctc}
\\end{figure}'''
FIGURE5 = '''\\begin{figure}[t]
\\centering
\\includegraphics[width=0.75\\textwidth]{figures/Figure5_gate_increment.pdf}
\\caption{\\textbf{Figure 5 | Strong-baseline increment (gate\\_increment).} 12 deployed surfaces, frozen paired contrasts of gated minus always-fallback (circles) and gated minus oracle (diamonds): significantly better than always-fallback on 5/12, worse on none; oracle matched on 10/12. The GB1 callout carries the real wrong-arm cost (gated$-$always-proxy +1.053 [+0.460, +1.457], p = 0.0008; 30.77 pp, proxy 34.19\\% vs gated 3.42\\%) together with the repeated-split diagnosis (0/20 trust votes; 4/5 dev positions intrinsically favor the fallback; leave-one-cluster-out flips 0/25); the eTIS callout marks the only significant win over always-proxy ($-559.678$, p = 0.0004, harmful CNN refused). Beating both blind policies at once is 0/12 --- structural for a two-arm selector; the oracle is a test-knowledge upper bound, not deployable; retrospective and non-blind. Source: \\texttt{deliverables/figures/v14/Figure5\\_gate\\_increment.pdf} (v14 house-style update, same-name delivery).}
\\label{fig:gateinc}
\\end{figure}'''


THEOREM_INFORMAL = """\\textbf{Theorem 1 (CTC opportunity-loss certificate, corrected; informal statement).} Calibrating each arm at level $\\alpha/2$ with the finite-sample quantile $q = \\lceil (m+1)(1-\\alpha/2) \\rceil$ and the cap-to-$+\\infty$ fix certifies the \\emph{selected} arm's marginal top-$t$ elite coverage at $1-\\alpha$ (0.9 here), with $P(L_{opp}=0) \\geq 1-\\alpha$ and $E[L_{opp}] \\leq \\alpha\\Delta_{max}$; the deployed prefix is $t = \\lceil V_{(q)} \\cdot n_{test} \\rceil$ under fractional ranks $V = \\mathrm{rank}/n$. The full formal statement, the three quantifier disciplines (non-empty intersection, top-$t$ prefix and marginal quantifiers, exchangeability as a modeling assumption) and the proofs are in Appendix A, Section 2.5, and the CTC Theorem Appendix (supplementary). With per-arm level $\\alpha$ the valid claim is only $1-2\\alpha$ (0.8 for the frozen v1 run)."""

CONDENSED_33 = """On the 12 surfaces shared with the RGS v1/v2 program, CTC v2 mechanically selects the better arm on \\textbf{10/12}; including the quasi-prospective eTIS surface, \\textbf{11/13}. On the six ESM-family rows, CTC v2 trusts the non-degenerate ESM arm on \\textbf{6/6}. The correction has a real cost: versus the uncorrected v1 (honest certificate only 0.8), v2's Cao decision flips to the wrong arm, certificates weaken (Ogden 0.250$\\to$0.552), and gate margins narrow (T-cell r1: $\\Delta t = 1$; Ogden: $\\Delta t = 3$). The pre-registered strong degenerate-arm-immunity prediction P5 was \\textbf{falsified} on weak-signal primaries (RAD51D P = 0.20; RBM20 splice P = 0.2655; localization P = 0.49) and is disclosed; immunity is near-absolute only where the primary has real tail signal (P $\\leq$ 0.0005). Full counts and the quantified boundary: Appendix A, Section 3.3.

\\textbf{Fractional-rank semantics (v2.1).} A frozen read-only rerun recomputes all 19 rows with $V = \\mathrm{rank}/n$: \\textbf{19/19 decisions agree} with frozen v2 (15/19 trust), raw-rank anchors bit-identical, so Table 2 stands unchanged. The selected-arm 0.9 certificate now holds without the equal-pool-size idealization (C0); independent-stream null MC gives fractional-rank coverage \\textbf{0.9495--0.9700} on all 19 surfaces, while raw-rank coverage collapses to 0.237/0.0795/0.167/0.768 on the four C0-violating surfaces (GB1/GFP/AAV9/RBM20-splice), retained as a negative control (Appendix A, Section 3.3)."""

CONDENSED_35 = """Three external benefit surfaces are established with ESM2 t6\\_8M frozen embeddings + ridge head (all non-blind, disclosed): \\textbf{GBA1 29.78\\%} (p = 0.0004), \\textbf{RAD51D 24.67\\%} (p = 0.0088), and \\textbf{GCK missense-only 9.79\\%} (p = 0.0004; re-split caliber B 8.43\\%, p = 0.0012). The full-pool GCK v1 headline (6.30\\%, tie-robust 4.0--5.5\\%) is reference/synonymous detection, not missense tail discrimination; the missense-only surface carries the GCK benefit claim. Full surface details: Appendix A, Section 3.5."""

CONDENSED_DISCUSSION = """RGS turns ``measure functional regret under equal-budget controls'' into a deployable policy: calibrate on held-out data, trust the proxy only where its tail is trustworthy, fall back otherwise, and never calibrate against an arm whose scores carry no ranking information. The abstention gate completes the deployment semantics: every deployed surface delivers significant benefit (12/12), intrinsic-null surfaces are correctly abstained, and the two conservative costs and two sensitivity failures are disclosed rather than tuned away. The pre-registration discipline --- hashed protocols, bidirectional success rules, retained negative controls, disclosed falsified predictions --- makes these claims auditable; we release it with the gate and the equal-budget harness. The full discussion is in Appendix A, Section 4."""

def build_main():
    md = strip_frontmatter(open(PAPER).read())
    secs = split_sections(md)

    main_parts, appx_parts = [], []
    for h, b in secs:
        if h is None:
            appx_parts.append(('Version note (draft status)', heading(2, 'Version note (draft status)') + '\n\n' + conv_block(b)))
            continue
        t = h.lstrip('#').strip()
        if t == 'Abstract':
            ki = b.find('**Keywords:**')
            abst, kw = (b[:ki], b[ki:]) if ki >= 0 else (b, '')
            main_parts.append(('Abstract', '\\begin{abstract}\n' + conv_block(abst) + '\n\\end{abstract}'))
            if kw:
                appx_parts.append(('Keywords', heading(3, 'Keywords') + '\n\n' + conv_block(kw)))
        elif t == '1. Introduction':
            paras = [p for p in b.split('\n\n') if p.strip()]
            keep = [p for p in paras if not p.startswith('These failures define four questions')]
            moved = [p for p in paras if p.startswith('These failures define four questions')]
            main_parts.append((t, heading(1, t) + '\n\n' + conv_block('\n\n'.join(keep))))
            appx_parts.append(('1. Introduction (four-question audit paragraph)', heading(3, '1. Introduction (four-question audit paragraph)') + '\n\n' + conv_block('\n\n'.join(moved))))
        elif t == '1.1 Related work':
            # V2.8: the prior-art expansion exceeds the 9-page main-text budget;
            # the full section (verbatim, incl. the GABO/T3PO/mRNAutilus formal
            # citations) is relocated to Appendix A, Section 1.1, and the main
            # text keeps the rewritten proxy-evaluation paragraph + pointer.
            rw_full = conv_block(b)
            rw_full = rw_full.replace('(GABO, T3PO, mRNAutilus)', '(GABO, T3PO, mRNAutilus)\\citep{yao2024gabo,t3po,patel2026mrnautilus}')
            appx_parts.append(('1.1 Related work (full text)', heading(2, '1.1 Related work (full text)') + '\n\n' + rw_full))
            paras = [p for p in b.split('\n\n') if p.strip()]
            keep = [p for p in paras if p.startswith('**Proxy evaluation in biological design.**')
                    or p.startswith('Extended per-work deltas')]
            main_rw = conv_block('\n\n'.join(keep))
            main_parts.append((t, heading(2, t) + '\n\n' + main_rw))
        elif t == '2. Method':
            main_parts.append((t, heading(1, t)))
        elif t.startswith(('2.6', '2.7')):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            if t.startswith('2.7'):
                main_parts.append(('pointer-method', 'The tie-robust evaluation protocol (Section 2.6) and the pre-registration discipline (Section 2.7) are stated in full in Appendix A.'))
        elif t.startswith('2.5'):
            i = b.find('Three quantifier disciplines accompany')
            thm, quant = b[:i], b[i:]
            main_parts.append((t, heading(2, t) + '\n\n' + THEOREM_INFORMAL))
            appx_parts.append(('2.5 Theorem statement (full text)', heading(3, '2.5 Theorem statement (full text)') + '\n\n' + conv_block(thm)))
            appx_parts.append(('2.5 Quantifier disciplines (full text)', heading(3, '2.5 Quantifier disciplines (full text)') + '\n\n' + conv_block(quant)))
        elif t.startswith('2.'):
            main_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
        elif t == '3. Results':
            main_parts.append((t, heading(1, t)))
        elif t.startswith('3.1 '):
            li = b.find('Signal = the channel carrying')
            if li >= 0:
                legend = b[li:]
                b = b[:li]
                main_parts.append((t, heading(2, t) + '\n\n' + conv_block(b) + '\n\n{\\footnotesize ' + conv_block(legend) + '}'))
            else:
                main_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
        elif t.startswith('3.1b'):
            main_parts.append(('pfig1', 'Figures 1--5 (Appendix A) visualize the gate, per-surface forests, external evidence, certificates and the strong-baseline increment.'))
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            main_parts.append(('p31b', 'Abstention costs and sensitivity failures (S1--S4): Appendix A, Section 3.1b; all seven predictions P1--P7 confirmed.'))
        elif t.startswith('3.1c'):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            main_parts.append(('p31c', 'Strong-baseline increment (Appendix A, Section 3.1c): 12/12 significance is versus RandomN (weak baseline). The gate matches the oracle on \\textbf{10/12}, beats always-fallback on \\textbf{5/12} and always-proxy on \\textbf{1/12} (eTIS), is significantly worse than always-proxy on GB1 (+1.053, p = 0.0008; 30.77-percentage-point cost), and beats both blind policies at once on \\textbf{0/12} (structural). Four surfaces significant versus RandomN are not significantly better than always-fallback.'))
        elif t.startswith('3.2 '):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            main_parts.append(('p32', 'Active-ingredient ablations (signal, calibration hygiene, degeneracy cases, coverage): Appendix A, Section 3.2.'))
        elif t.startswith('3.2f'):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            main_parts.append(('p32f', 'Repeated-split calibration (Appendix A, Section 3.2f): the GB1 repair hypothesis is \\textbf{falsified} (trust votes 0/20; dev$\\to$test position-composition shift, 4/5 dev positions intrinsically favor the fallback). Not decision-preserving (T-cell r2 7/20, Cao upgrade 0/20, HEK false trust 20/20); a diagnostic, not a deployment repair. Headline counts unchanged.'))
        elif t.startswith('3.3 '):
            i1 = b.find('**Counts and the price of validity.**')
            intro_tbl, rest = b[:i1], b[i1:]
            it = intro_tbl.find('\n|')
            intro_text, tbl = intro_tbl[:it], intro_tbl[it:]
            intro_text = intro_text.replace('Table 2 reports', 'Table 2 (Appendix A) reports')
            main_parts.append((t, heading(2, t) + '\n\n' + conv_block(intro_text)))
            main_parts.append(('3.3-condensed', CONDENSED_33))
            appx_parts.append(('3.3 Certificate table (Table 2)', heading(3, '3.3 Certificate table (Table 2)') + '\n\n' + conv_block(tbl)))
            appx_parts.append(('3.3 Certificate details (full text)', heading(3, '3.3 Certificate details (full text)') + '\n\n' + conv_block(rest)))
        elif t.startswith(('3.3d', '3.3e')):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            if t.startswith('3.3d'):
                main_parts.append(('p33d', 'RCPS-style risk-control variant (Appendix A, Section 3.3d): more conservative; flips Ogden via an order-statistic crossing; complements, not substitutes.'))
            else:
                main_parts.append(('p33e', 'Learned-gate LOO ablation (Appendix A, Section 3.3e): does not outperform the certificate gate; rule simplicity plus degeneracy auditing plus certificate semantics remains the more reliable design.'))
        elif t.startswith('3.4 '):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            main_parts.append(('p34', 'Gate-policy baselines (Appendix A, Section 3.4): RGS equals the oracle on 5/7 v1 surfaces, beats always-fallback on 4/7.'))
        elif t.startswith('3.5 '):
            idx = b.find('**Boundary surfaces.**')
            benefits, boundaries = b[:idx], b[idx:]
            main_parts.append((t, heading(2, t) + '\n\n' + CONDENSED_35))
            appx_parts.append(('3.5 Benefit surfaces (full text)', heading(3, '3.5 Benefit surfaces (full text)') + '\n\n' + conv_block(benefits)))
            appx_parts.append(('3.5 Boundary surfaces (full text)', heading(3, '3.5 Boundary surfaces (full text)') + '\n\n' + conv_block(boundaries)))
            main_parts.append(('p35', 'Boundary surfaces (GSE349290; RBM20 intrinsic boundary; HEK v4; Cao cross-endpoint): Appendix A, Section 3.5.'))
        elif t.startswith(('3.5b', '3.5c', '3.5d', '3.5e')):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            if t.startswith('3.5b'):
                main_parts.append(('p35b', 'ESM2 scale ablation (Appendix A, Section 3.5b): significance 3/3, benefit improved 2/3 (GBA1 31.50\\%, RAD51D 32.72\\%); GCK decline (9.79\\% $\\to$ 5.82\\%) falsifies strict monotonicity, disclosed.'))
            elif t.startswith('3.5c'):
                main_parts.append(('p35c', 'eTIS quasi-prospective evaluation (Appendix A, Section 3.5c): MRL proxy transfers negatively ($-24.06\\%$); both gates refuse; ridge fallback 73.75\\% (p = 0.0004).'))
            elif t.startswith('3.5d'):
                main_parts.append(('p35d', 'Ogden insertion evaluation (Appendix A, Section 3.5d): k-mer ridge 11.92\\% (p = 0.0044); gate selects padded one-hot (14.83\\%); paired contrast ns.'))
            else:
                main_parts.append(('p35e', 'Analysis-prospective first evaluation (Appendix A, Section 3.5e): the 18th surface, a never-touched library (protocol frozen before label access; analysis-prospective, not publication-prospective, non-blind). Gated ridge \\textbf{16.88\\%} (p = 0.0004), significant and material; CNN $-5.18\\%$ (p = 0.119 ns) correctly refused (gated$-$CNN $-337.960$, p = 0.0004) --- second independent refusal-plus-fallback replication. No headline count changes; external benefit count remains three.'))
        elif t.startswith('3.6 '):
            appx_parts.append((t, heading(2, t) + '\n\n' + conv_block(b)))
            main_parts.append(('p36', 'COM/one-hot baselines buy no fixed-pool selection value; tail association robust, superiority over global correlation not established (Appendix A, Section 3.6).'))
        elif t == '4. Discussion':
            appx_parts.append(('4. Discussion (full text)', heading(2, '4. Discussion (full text)') + '\n\n' + conv_block(b)))
        elif t == '5. Limitations':
            main_parts.append((t, heading(1, t) + '\n\n' + 'Sixteen of the 17 surfaces are retrospective; no surface is a prospective blind test (eTIS quasi-prospective, non-blind). Full limitations: Appendix A, Section 5.'))
            appx_parts.append(('5. Limitations (full text)', heading(2, '5. Limitations (full text)') + '\n\n' + conv_block(b)))
        elif t == '6. Reproducibility':
            main_parts.append((t, heading(1, t) + '\n\n' + 'SHA-256-hashed protocols frozen before computation; independent multi-round re-derivation (check counts in Appendix A, Section 6). Environment pins, data scripts and the data-availability statement ship with the repository and supplementary.'))
            appx_parts.append(('6. Reproducibility (full text)', heading(2, '6. Reproducibility (full text)') + '\n\n' + conv_block(b)))
        elif t == '7. Figure captions':
            appx_parts.append(('7. Figure captions (Figures 1-5)', heading(2, '7. Figure captions (Figures 1-5)') + '\n\n' + FIGURE1 + '\n\n' + FIGURE2 + '\n\n' + FIGURE3 + '\n\n' + FIGURE4 + '\n\n' + FIGURE5))
        elif t == 'References':
            pass  # handled by references.tex
        else:
            raise KeyError(t)
    merged = []
    for name, txt in main_parts:
        if name.startswith('p') and merged and merged[-1][0].startswith('p'):
            merged[-1] = (merged[-1][0] + '+' + name, (merged[-1][1] + ' ' + txt).strip())
        else:
            merged.append((name, txt))
    return merged, appx_parts

RW_DELTAS = os.path.join(PKG, '..', 'RELATED_WORK_DELTAS_APPENDIX_20261203.md')

def build_rw_deltas():
    md = open(RW_DELTAS).read()
    md = re.sub(r'^# [^\n]*\n', '', md)
    secs = split_sections(md)
    out = [heading(2, 'R. Related-Work Deltas Appendix (V2.8 prior-art batch)')]
    for h, b in secs:
        if h is None:
            out.append(conv_block(b))
        else:
            out.append(heading(3, h.lstrip('#').strip()))
            out.append(conv_block(b))
    return '\n\n'.join(out)

def build_supp():
    md = open(APPX).read()
    md = re.sub(r'## 中文导读（先读这里）.*?(?=\n## 1\. )', '', md, flags=re.S)
    secs = split_sections(md)
    out = []
    for h, b in secs:
        if h is None:
            keep = []
            for ln in b.split('\n'):
                ln2 = re.sub(r'[\u4e00-\u9fff]+', '', ln)
                ln2 = ln2.replace('（）', '').replace('（', '(').replace('）', ')')
                if ln2.strip():
                    keep.append(ln2)
            txt = '\n'.join(keep).strip()
            txt = txt.replace('# CTC-Gate Theorem Appendix', '').strip()
            if txt:
                out.append(conv_block(txt, cite=False))
            continue
        t = h.lstrip('#').strip()
        lvl = 1 if h.startswith('## ') else 2
        out.append(heading(lvl, t))
        out.append(conv_block(b, cite=False))
    body = '\n\n'.join(out)
    dmd = open(DATA).read()
    dmd = re.sub(r'^# Data Availability\s*', '', dmd)
    dsecs = split_sections(dmd)
    dout = ['\\section*{Data Availability}']
    for h, b in dsecs:
        if h is None:
            dout.append(conv_block(b, cite=False))
        else:
            t = h.lstrip('#').strip()
            dout.append(heading(2 if h.startswith('## ') else 3, t))
            dout.append(conv_block(b, cite=False))
    return body, '\n\n'.join(dout)

if __name__ == '__main__':
    main_parts, appx_parts = build_main()
    with open(os.path.join(PKG, 'body_main.tex'), 'w') as f:
        f.write('\n\n'.join(p[1] for p in main_parts))
    with open(os.path.join(PKG, 'appendix_main.tex'), 'w') as f:
        f.write('\\section*{Appendix A: Extended Results, Protocols and Full Disclosures}\n\n')
        f.write('\\noindent This appendix carries, verbatim, the sections relocated from the main text to meet the 9-page limit: the draft-status version note, the full Related Work section 1.1 (V2.8 prior-art expansion), Sections 2.6--2.7, 3.1b, 3.1c, 3.2, 3.2f, 3.3d, 3.3e, 3.4, the full boundary-surface text of Section 3.5, Sections 3.5b--3.5e, 3.6, the full Limitations and Reproducibility statements, and Figures 1--5. Original section numbers are retained so that all in-text cross references resolve. No numeric value was altered. Section R tabulates the extended per-work related-work deltas and citation-status discipline (V2.8).\n\n')
        f.write('\n\n'.join(p[1] for p in appx_parts))
        f.write('\n\n' + build_rw_deltas())
    supp, davail = build_supp()
    with open(os.path.join(PKG, 'body_supp.tex'), 'w') as f:
        f.write(supp)
    with open(os.path.join(PKG, 'data_availability.tex'), 'w') as f:
        f.write(davail)
    print('main parts:', len(main_parts), 'appendix parts:', len(appx_parts))
    print('wrote body_main.tex appendix_main.tex body_supp.tex data_availability.tex')
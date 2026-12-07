"""Write the MyST report (../index.md, ../references.bib) from the LaTeX draft.

The draft (sbw_paper.tex) is the source of the prose. This script ports it to MyST so that the report
embeds each figure as its ASTRA output (``:::{astra} outputs.<id>``, which carries the provenance of the
file) and each choice of the analysis as its ASTRA decision. Run it from anywhere:

    python draft/tex2myst.py

It needs pandoc. It is not a recipe: index.md is a document about the outputs, not one of them.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TEX = HERE / "sbw_paper.tex"
BIB = HERE / "sbw_paper.bib"

MACROS = r"""
\newcommand{\Psbw}{P_{\rm SBW}}
\newcommand{\flb}{f_{\rm lb}}
\newcommand{\dDLR}{d_{\rm DLR}}
\newcommand{\code}[1]{\texttt{#1}}
\newcommand{\todo}[1]{\textbf{[TODO: #1]}}
\newcommand{\arcsec}{^{\prime\prime}}
"""

JOURNALS = {"apj": "ApJ", "apjl": "ApJL", "apjs": "ApJS", "aj": "AJ", "mnras": "MNRAS", "aap": "A&A",
            "aaps": "A&AS", "pasp": "PASP", "pasj": "PASJ"}

REF = re.compile(r'<a href="#([^"]+)"[^>]*data-reference="[^"]+"[^>]*>.*?</a>')


def pandoc(tex: str, to: str = "markdown-smart-simple_tables-multiline_tables-grid_tables"
                              "-fenced_divs-bracketed_spans-raw_attribute-link_attributes") -> str:
    out = subprocess.run(["pandoc", "-f", "latex", "-t", to, "--wrap=none"], input=MACROS + tex,
                         capture_output=True, text=True, check=True)
    return out.stdout.strip()


def fix_refs(md: str) -> str:
    """pandoc leaves \\ref as a link carrying the label; MyST fills in the number for ``%s``."""
    return REF.sub(lambda m: f"[%s](#{m.group(1)})", md)


def inline(tex: str) -> str:
    """One paragraph of LaTeX as one line of MyST."""
    return " ".join(fix_refs(pandoc(tex)).split())


MULTI = r"\\multicolumn\{(\d+)\}\{[^}]*\}\{((?:[^{}]|\{[^{}]*\})*)\}"


def merge_header(tex: str) -> str:
    """A two-row header with spanning groups becomes one row, ``group: column``; pipe tables have one row."""
    m = re.search(r"\\toprule(.*?)\\midrule", tex, re.S)
    if not m:
        return tex
    rows = [r.strip() for r in m.group(1).split("\\\\") if r.strip()]
    if len(rows) != 2 or "\\multicolumn" not in rows[0]:
        return tex
    groups: list[str] = []
    for cell in rows[0].split("&"):
        g = re.fullmatch(MULTI, cell.strip())
        groups += [g.group(2)] * int(g.group(1)) if g else [cell.strip()]
    subs = [c.strip() for c in rows[1].split("&")]
    merged = [f"{g}: {c}" if g and c else (g or c) for g, c in zip(groups, subs)]
    return tex[:m.start(1)] + "\n" + " & ".join(merged) + " \\\\\n" + tex[m.end(1):]


def tabular(tex: str) -> str:
    tex = re.sub(r"\\shortstack\{([^{}]*)\}", lambda m: m.group(1).replace("\\\\", " "), tex)
    tex = merge_header(tex)
    tex = re.sub(r"\\multicolumn\{(\d+)\}\{[^}]*\}\{((?:[^{}]|\{[^{}]*\})*)\}",
                 lambda m: m.group(2) + " &" * (int(m.group(1)) - 1), tex)
    tex = re.sub(r"\\cmidrule(\([^)]*\))?\{[^}]*\}", "", tex)
    md = fix_refs(pandoc(tex, "markdown-smart-simple_tables-multiline_tables-grid_tables+pipe_tables"
                              "-raw_attribute-bracketed_spans-link_attributes"))
    return md


SETS = {"dp02": "DC2", "ou24": "OpenUniverse2024", "des": "DES-SN5YR", "dp2": "Rubin DP2"}


def what(oid: str, group: list[str]) -> str:
    """Name one file of a multi-file figure by its data set and, where the group needs it, its quantity."""
    tier, _, rest = oid.partition("_")
    name = SETS.get(tier, tier)
    if len({g.partition("_")[2] for g in group}) > 1:
        name += ", " + rest.replace("recovery_vs_", "against ").replace("host_mag", "host magnitude").replace("_", " ")
    return name


class Numbers:
    """Section numbers as the draft prints them: 1, 1.1, ... then A, A.1, ... after \\appendix."""

    def __init__(self) -> None:
        self.c = [0, 0, 0]
        self.appendix = False

    def next(self, level: int) -> str:
        self.c[level - 1] += 1
        for k in range(level, 3):
            self.c[k] = 0
        top = chr(ord("A") + self.c[0] - 1) if self.appendix else str(self.c[0])
        return ".".join([top] + [str(x) for x in self.c[1:level]])


def main() -> None:
    src = TEX.read_text()
    spec = yaml.safe_load((ROOT / "astra.yaml").read_text())
    outs = spec["outputs"]
    out_ids = set(outs) if isinstance(outs, dict) else {o["id"] for o in outs}
    decs = spec["decisions"]
    dec_ids = list(decs) if isinstance(decs, dict) else [d["id"] for d in decs]

    title = " ".join(re.search(r"\\title\{(.*?)\}\n", src, re.S).group(1).replace("\\\\", " ").split())
    abstract = inline(re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", src, re.S).group(1))
    body = src.split("\\end{abstract}", 1)[1].split("\\end{document}")[0]
    body = body.replace("\\appendix", "\n\nAPPENDIXSTARTSHERE\n\n")

    blocks: list[str] = []

    def stash(md: str) -> str:
        blocks.append(md)
        return f"\n\nSTASHEDBLOCK{len(blocks) - 1}X\n\n"

    def figure(m: re.Match) -> str:
        env = m.group(2)
        label = re.search(r"\\label\{([^}]+)\}", env).group(1)
        cap = inline(re.search(r"\\caption\{(.*)\}\s*\\label", env, re.S).group(1))
        graphics = re.findall(r"\\includegraphics\[([^\]]*)\]\{([^}]+)\}", env)
        parts = []
        ids = [Path(name).stem for _, name in graphics]
        for k, (opt, name) in enumerate(graphics):
            oid = ids[k]
            if oid not in out_ids:
                raise SystemExit(f"figure {label}: {oid} is not an output of astra.yaml")
            if k == 0:
                note = ""
                page = re.search(r"page=(\d+)", opt)
                if page and page.group(1) != "1":
                    note += (f" *The web figure is the first page of the file; the panel described here is"
                             f" page {page.group(1)} of the PDF, which is linked under Provenance.*")
                if len(ids) > 1:
                    note += (f" *Each panel is a separate output with its own provenance. This one is"
                             f" {what(oid, ids)}; the others follow.*")
                parts.append(f"({label})=\n:::{{astra}} outputs.{oid}\n:caption: {cap}{note}\n:::")
            else:
                parts.append(f":::{{astra}} outputs.{oid}\n:caption: Continuation of [Figure %s](#{label}):"
                             f" {what(oid, ids)}.\n:::")
        return stash("\n\n".join(parts))

    def table(m: re.Match) -> str:
        env = m.group(2)
        label = re.search(r"\\label\{([^}]+)\}", env).group(1)
        cap = inline(re.search(r"\\caption\{(.*)\}\s*\\label", env, re.S).group(1))
        tabs = re.findall(r"\\begin\{tabular\}.*?\\end\{tabular\}", env, re.S)
        parts = []
        for k, t in enumerate(tabs):
            if k == 0:
                parts.append(f":::{{table}} {cap}\n:label: {label}\n\n{tabular(t)}\n:::")
            else:
                parts.append(f":::{{table}} Continuation of [](#{label}).\n:enumerated: false\n\n{tabular(t)}\n:::")
        return stash("\n\n".join(parts))

    body = re.sub(r"\\begin\{(figure\*?)\}(.*?)\\end\{\1\}", figure, body, flags=re.S)
    body = re.sub(r"\\begin\{(table\*?)\}(.*?)\\end\{\1\}", table, body, flags=re.S)

    md = fix_refs(pandoc(body))

    # equations: MyST takes the label after the closing $$
    def equation(m: re.Match) -> str:
        math = m.group(1)
        lab = re.search(r"\\label\{([^}]+)\}", math)
        math = re.sub(r"\\label\{[^}]+\}", "", math).strip()
        return f"\n\n$$\n{math}\n$$" + (f" ({lab.group(1)})" if lab else "") + "\n\n"
    md = re.sub(r"\$\$(.*?)\$\$ *", equation, md, flags=re.S)
    md = re.sub(r"\n\n\n+ *", "\n\n", md)

    # headings: a target line before the heading; the labels follow the \section in the draft
    lines = md.split("\n")
    out: list[str] = []
    num = Numbers()
    secnum: dict[str, str] = {}
    for ln in lines:
        if ln.strip() == "APPENDIXSTARTSHERE":
            num.appendix, num.c = True, [0, 0, 0]
            continue
        m = re.match(r"^(#+) (.*?)\s*(\{#([^ }]+)([^}]*)\})?$", ln)
        if m and ln.startswith("#"):
            level = len(m.group(1))
            if m.group(5) and "unnumbered" in m.group(5):
                out.append(f"{m.group(1)} {m.group(2)}")
                continue
            n = num.next(level)
            if m.group(4):
                secnum[m.group(4)] = n
                out.append(f"({m.group(4)})=")
            prefix = f"Appendix {n}." if num.appendix and level == 1 else n
            out.append(f"{m.group(1)} {prefix} {m.group(2)}")
        else:
            out.append(ln)
    md = "\n".join(out)
    sec = lambda t: re.sub(r"\[%s\]\(#((?:sec|app):[^)]+)\)", lambda m: f"[{secnum[m.group(1)]}](#{m.group(1)})", t)
    md = sec(md)
    blocks[:] = [sec(b) for b in blocks]
    md = re.sub(r"\n*STASHEDBLOCK(\d+)X\n*", lambda m: "\n\n" + blocks[int(m.group(1))] + "\n\n", md)
    md = re.sub(r"\n\n\n+", "\n\n", md)

    # the choices of the analysis, as declared: after the configuration table
    cards = "\n\n".join(f":::{{astra}} decisions.{d}\n:::" for d in dec_ids)
    decisions = ("The same choices as they are declared in the specification follow. Each card gives the options"
                 " that were declared, the one the results on this page were made with, and the reasoning.\n\n" + cards)
    anchor = "[%s](#tab:config) lists the choices"
    i = md.find(anchor)
    if i < 0:
        raise SystemExit("configuration paragraph not found; the decisions have nowhere to go")
    j = md.find("\n\n", i)
    md = md[:j] + "\n\n" + decisions + md[j:]

    front = f'---\ntitle: "{title}"\n---\n\n+++ {{"part": "abstract"}}\n\n{abstract}\n\n+++\n\n'
    status = inline(re.search(r"\\textit\{(Preliminary draft.*?)\}\}\}", src, re.S).group(1))
    front += (":::{important} Status\n" + status + " On this page every figure is the output of the analysis"
              " that it names, with the commands, inputs and choices that made it under *Provenance*, and the"
              " choices are listed with their alternatives in [Appendix G](#app:repro). The numbers in the text"
              " and in the tables are those of the draft and are not yet read from the result files.\n:::\n\n")
    (ROOT / "index.md").write_text(front + md.strip() + "\n")

    bib = BIB.read_text()
    for k, v in JOURNALS.items():
        bib = re.sub(r"\{\\%s\}" % k, "{%s}" % v.replace("&", r"\\&"), bib)
        bib = re.sub(r"=\s*\\%s\s*," % k, "= {%s}," % v.replace("&", r"\\&"), bib)
    (ROOT / "references.bib").write_text("% Written by draft/tex2myst.py from draft/sbw_paper.bib; edit that file.\n" + bib)
    print(f"index.md: {len(md.splitlines())} lines, {len(blocks)} figures and tables, {len(dec_ids)} decisions")


if __name__ == "__main__":
    main()

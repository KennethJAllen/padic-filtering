"""One-off converter: docs/NOTE.md + docs/OVERVIEW.md markdown -> LaTeX draft body.

The repo's markdown keeps all mathematics in backtick code spans and fenced
blocks, with Unicode math symbols.  This script does the mechanical 90%:

- inline code spans  `...`  -> $...$  with a Unicode->LaTeX table applied,
  unless the span matches a *code* whitelist (file names, test ids, commands),
  in which case it becomes \texttt{...};
- fenced blocks -> display math (single line) or gather* (multi-line), tagged
  % REVIEW for the manual pass (alignment, cases, tables);
- headers -> \section / \subsection, blockquotes flattened, **bold** and
  *italic* mapped.

The output is a *starting point* for paper/main.tex, not the final text; every
section got a manual pass afterwards.  Spans the classifier was unsure about
are listed on stderr for that pass.

Usage:  python paper/md2tex.py docs/NOTE.md > /tmp/note.tex
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

# Unicode -> LaTeX, applied inside math spans only.
MATH_MAP = {
    "−": "-",
    "≥": r"\ge ",
    "≤": r"\le ",
    "≠": r"\ne ",
    "∈": r"\in ",
    "∉": r"\notin ",
    "⊆": r"\subseteq ",
    "⊂": r"\subset ",
    "∩": r"\cap ",
    "⊕": r"\oplus ",
    "⋯": r"\cdots ",
    "…": r"\dots ",
    "×": r"\times ",
    "⟹": r"\implies ",
    "⟺": r"\iff ",
    "→": r"\to ",
    "↦": r"\mapsto ",
    "∞": r"\infty ",
    "∎": "",  # the proof environment supplies the QED sign
    "′": "'",
    "″": "''",
    "²": "^2",
    "ℓ": r"\ell ",
    "α": r"\alpha ",
    "β": r"\beta ",
    "γ": r"\gamma ",
    "δ": r"\delta ",
    "ε": r"\varepsilon ",
    "κ": r"\kappa ",
    "λ": r"\lambda ",
    "Φ": r"\Phi ",
    "φ": r"\varphi ",
    "π": r"\pi ",
    "Σ": r"\sum ",
    "±": r"\pm ",
    "ũ": r"\tilde u",
    "w̃": r"\tilde w",
    "·": r"\cdot ",
    "≡": r"\equiv ",
    "⁻¹": "^{-1}",
    "¹": "^1",
    "⁺": "^+",
    "₀": "_0",
    "₁": "_1",
    "₂": "_2",
    "₃": "_3",
}

# Field shorthands; word-boundary so `Q_p²` etc. work.
FIELD_RE = [
    (re.compile(r"\bZ_p\b"), r"\\Zp "),
    (re.compile(r"\bQ_p\b"), r"\\Qp "),
    (re.compile(r"\bF_p\b"), r"\\Fp "),
]

# A span is *code*, not math, if it looks like a path, command, or identifier.
CODE_RE = re.compile(
    r"""\.py|\.json|\.md|\.pdf|/|::|
        \buv\b|\bpytest\b|\bpython\b|\bsage\b|
        ^[a-z0-9]+(_[a-z0-9]+)+$          # snake_case identifier
    """,
    re.VERBOSE,
)

# Clearly math if it contains any of these.
MATHY_RE = re.compile(r"[=<>+^(){}\[\]−≥≤≠∈∉⊆⊂∩⊕⋯×⟹⟺→↦∞₀₁₂₃²ũ]|w̃|'|\\|\bmin\b|\bmax\b")


def span_to_math(s: str) -> str:
    for u, t in MATH_MAP.items():
        s = s.replace(u, t)
    for rx, t in FIELD_RE:
        s = rx.sub(t, s)
    # d₁-style already handled; fix stray spacing
    return s.strip()


def texttt(s: str) -> str:
    s = s.replace("_", r"\_")
    return rf"\texttt{{{s}}}"


AMBIGUOUS: list[str] = []


def convert_span(s: str) -> str:
    if CODE_RE.search(s):
        return texttt(s)
    if not MATHY_RE.search(s) and " " in s.strip() and len(s) > 20:
        AMBIGUOUS.append(s)
        return texttt(s)
    if not MATHY_RE.search(s) and len(s) > 8:
        AMBIGUOUS.append(s)
    return f"${span_to_math(s)}$"


def escape_text(s: str) -> str:
    """Escape LaTeX specials in prose (outside spans)."""
    s = s.replace("&", r"\&").replace("%", r"\%").replace("#", r"\#")
    s = s.replace("§", r"\S")
    s = s.replace("—", "---").replace("–", "--")
    s = s.replace("−", "-")
    s = s.replace("≥", r"$\ge$").replace("≤", r"$\le$")
    s = s.replace("×", r"$\times$").replace("⁴", r"$^4$").replace("⁸", r"$^8$")
    s = s.replace("′", "'").replace("²", r"$^2$").replace("→", r"$\to$")
    return s


def convert_line(line: str) -> str:
    # split on backtick spans first, then escape the prose in between
    parts = re.split(r"`([^`]*)`", line)
    out = []
    for i, part in enumerate(parts):
        out.append(convert_span(part) if i % 2 else escape_text(part))
    s = "".join(out)
    s = re.sub(r"\*\*([^*]+)\*\*", r"\\textbf{\1}", s)
    s = re.sub(r"(?<![\w\\])\*([^*]+)\*", r"\\emph{\1}", s)
    return s


def convert(md: str) -> str:
    out: list[str] = []
    lines = md.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("```"):
            block = []
            i += 1
            while i < len(lines) and not lines[i].startswith("```"):
                block.append(lines[i])
                i += 1
            i += 1
            body = [span_to_math(b) for b in block if b.strip()]
            out.append("% REVIEW: fenced block")
            if len(body) == 1:
                out.append(rf"\[ {body[0].strip()} \]")
            else:
                out.append(r"\begin{gather*}")
                out.append(" \\\\\n".join(b.strip() for b in body))
                out.append(r"\end{gather*}")
            continue
        m = re.match(r"^(#{1,4}) (.*)$", line)
        if m:
            depth = len(m.group(1))
            cmd = {1: "title", 2: "section", 3: "subsection", 4: "subsubsection"}[depth]
            out.append(rf"\{cmd}{{{convert_line(m.group(2))}}}")
            i += 1
            continue
        if line.startswith("> "):
            out.append("% REVIEW: blockquote (theorem statement?)")
            out.append(convert_line(line[2:]))
            i += 1
            continue
        if line.startswith("|"):
            out.append("% REVIEW: markdown table row")
            out.append("% " + line)
            i += 1
            continue
        out.append(convert_line(line))
        i += 1
    return "\n".join(out)


def main() -> None:
    src = Path(sys.argv[1])
    print(convert(src.read_text()))
    if AMBIGUOUS:
        print(f"% {len(AMBIGUOUS)} ambiguous spans:", file=sys.stderr)
        for s in AMBIGUOUS:
            print(f"%   {s!r}", file=sys.stderr)


if __name__ == "__main__":
    main()

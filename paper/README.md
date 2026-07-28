# Paper draft

LaTeX draft of the paper, built from `docs/NOTE.md` (all statements and
proofs, in its order: Theorem A, Theorem B′, Theorem C) and
`docs/OVERVIEW.md` (introduction and positioning). Each section file opens
with a comment mapping paper numbering to NOTE.md numbering so the two can be
cross-read.

## Layout

- `main.tex` — amsart preamble, theorem environments, `\input`s the sections
- `sections/*.tex` — one file per paper section
- `macros.tex` — the few shared shorthands (`\Zp`, `\HF`, cones, …)
- `refs.bib` — ADP, CRV line, Friedland–Milnor, Kalman, RTS
- `figures/*.pdf` — vector figures copied from `results/` (regenerate with
  the experiment scripts; `experiments/_common.save` emits both PNG and PDF)
- `md2tex.py` — the one-off markdown→LaTeX converter used for the first
  mechanical pass (kept for provenance; the sections were hand-polished
  afterwards and are the source of truth now)

## Build

```bash
cd paper
latexmk -pdf main.tex
```

pdflatex is the engine (Overleaf's default); no lualatex-only packages are
used.

## Overleaf

Zip the directory and upload; `main.tex` must sit at the zip root:

```bash
cd paper
zip -r ../padic-paper.zip . -x '*.aux' -x '*.log' -x '*.out' -x '*.toc' \
  -x '*.bbl' -x '*.blg' -x '*.fls' -x '*.fdb_latexmk' -x '*.synctex.gz' \
  -x '__pycache__/*' -x 'main.pdf'
```

## Deliberately out of scope

- No venue-specific class: amsart is venue-agnostic; restyling happens after
  the venue decision.
- No editorial decision on whether Theorem C leads: NOTE.md's order is
  preserved; restructuring is a `\section` move later.

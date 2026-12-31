# Paper

The journal class is set in `paper.toml` and described in `.claude/skills/journal/SKILL.md`.

One source, `main.tex`, typeset two ways by three-line wrappers that set `\papermode` before `\input{main}`:

| Wrapper | Output | Layout |
|---|---|---|
| `submit.tex` | `submit.pdf` | the layout the journal wants at submission |
| `preprint.tex` | `preprint.pdf` | close to the published article; this is what goes to arXiv |

Compiling `main.tex` directly gives the submission layout. For classes that have only one layout (MNRAS, A&A, amsart) the two PDFs are the same.

## Build

```bash
cd paper
latexmk -pdf
```

or `python util/build.py` from the repository root, which also reports what the logs say.

## arXiv

```bash
python util/arxiv_zip.py
```

writes `<slug>-arxiv.zip` in the repository root and test-compiles it in a clean directory.

## Figures

Every figure is drawn by a script in `figures/`; the PDFs are committed and the scripts are the record of how they were made.

| Script | Output |
|---|---|
| `make_overview.py` | `overview.pdf` |
| `make_regime.py` | `regime.pdf` |
| `make_delay_dr4.py` | `delay_dr4.pdf` |
| `make_triples_measured.py` | `triples_measured.pdf` |
| `make_ecosw_dr4.py` | `ecosw_dr4.pdf` |
| `make_tide_tracks.py` | `tide_tracks.pdf` |

The scripts need numpy and matplotlib and read `data/`. Run one with, for example, `python paper/figures/make_overview.py`.

## References

`references.bib` holds hand-written entries in the ADS style. Check them with `python util/check_citations.py` after every change.

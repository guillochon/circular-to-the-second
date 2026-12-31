# Third Stars Keep Some Close Binaries from Becoming Circular

James Guillochon

Manuscript, analysis code, data and results. The compiled paper is [paper/preprint.pdf](paper/preprint.pdf).

Tides should make the orbits of close binary stars circular. We time the eclipses of 344 close binaries that have a third star on an orbit measured by Gaia DR4, and find that the third star keeps some of the inner orbits slightly eccentric, by about the amount that theory predicts. A separate sample of 159 binaries shows how circular the other orbits are.

| Path | Content |
|---|---|
| `paper/` | LaTeX source, bibliography, figures and the scripts that draw them |
| `paper/data/` | the tables behind the figures and numbers |
| `research/heldout*/` | test plans with checksums, samples, queries and results |
| `research/heldout4b/` | the final analysis of the 136 triples |
| `research/heldout7/`, `research/heldout8/` | tests of the final method on new triples (63 and 275 stars), with protocols fixed before the data |
| `research/scripts/`, `signs/`, `fourth/`, `excess/`, `kozai/` | the other analysis scripts and tests |

The analysis scripts are a record of what was run. They expect the light curves in a working folder and will not run unchanged from a fresh clone; the light curves are public at MAST, and the Gaia archive queries are included. The figure scripts run as they are.

The checksums in `research/heldout7/` and `research/heldout8/` were taken on Windows. Some of the listed files match them only with Windows (CRLF) line endings, because Git stores the files with LF; the contents are the same.

Build the paper with `cd paper && latexmk -pdf`.

The code is under the MIT license. The analysis and the text were prepared with the assistance of Claude (Anthropic).

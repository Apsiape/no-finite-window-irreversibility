# No finite window determines how irreversible a hidden process must be

## Inference from stationary records without a bound on the number of hidden states

Seth Douglas and Nidhal Mghirbi. Preprint, version 1.0.0, December 2026. Archive DOI (all versions, reserved): [10.5281/zenodo.25502521](https://doi.org/10.5281/zenodo.25502521); version 1.0.0 (reserved): [10.5281/zenodo.25502522](https://doi.org/10.5281/zenodo.25502522).

**Archive status.** Both DOIs are reserved. The Zenodo deposit is delayed by a repeated upload failure and will be published with exactly these files. Until then the DOIs do not resolve, and this repository is the public copy.

## Abstract

How irreversible must a hidden process be to produce an observed record? Suppose we know the exact probabilities of all strings of readings up to some length. However long that window is, two stationary binary records can agree on every probability in that window and require arbitrarily different rates of hidden irreversibility. We minimize the hidden path divergence per step over finite stationary Markov chains with a deterministic observation and a reversal that preserves each reading. We bound how much asymmetry one stationary snapshot may carry. In a separate three-symbol construction, at any fixed finite allowance, identical relative entropies against reversal at every length can still conceal an unbounded gap. For a record with a finite realization and a finite allowance, the full law determines the least rate through a variational formula using scores of visible words and constants computable in advance. Without a common bound on the number of hidden states, and for any prescribed finite absolute error, no deterministic procedure using only exact window probabilities can always stop after finitely many queries within that error. For persistent motion on a triangle we find the snapshot allowance at which the required rate drops from divergent to vanishing as persistence grows. In continuous time with ordinary reversal, six states reproduce a binary sensor record more cheaply than any five.

## Results

- **Theorem A (no finite window).** No finite set of window lengths fixes the least rate. Binary records that agree throughout those windows can require arbitrarily different rates, simultaneously for every snapshot allowance.
- **Theorem B (the full law decides).** For a record with a finite realization and a finite allowance, the full law gives the exact answer by a variational formula: optimize over word scores and snapshot prices for each bound on the size of a component, then let the size bound increase.
- **Theorem C (visible divergence does not decide).** At every length the visible reversal divergence can be the same positive constant times the number of steps, while at any fixed finite allowance the least hidden rate ranges from that constant to arbitrarily large finite values.
- **Theorem D (persistent motion on a triangle).** With increasingly rare refreshes, at fixed bias and fixed allowance, the least rate diverges below a threshold allowance and tends to zero at and above it.
- **Theorem E (a binary sensor in continuous time).** Dobrynin and Stroujkova note, after their Eq. (11), that additional hidden states may further reduce entropy production, while the minimum over all finite-state Markov processes remains unknown. For the same sensor law in general networks, write μ for the mean switching rate and s² for the second derivative at zero of the probability of no switch. For μ > s, four and five states cost the four-rate minimum U, and six can beat U for some records. Along an explicit family the absolute saving with six states is unbounded. At the rates (32, 2, 10, 40) an explicit six-state realization saves exactly (75/149) log 2 nats per unit time.

## Archive contents

- `paper/` contains the manuscript PDF (`main.pdf`), the LaTeX sources (`main.tex` and the section files it includes), the plain-text abstract (`abstract.txt`) and the arXiv build file (`00README.json`).
- `paper/anc/` contains seven exact replay programs (Python 3.10 or later, standard library only). Appendix B of the paper lists what each checks and the expected outputs.
- The root contains citation metadata, licensing information and `SHA256SUMS`, the SHA-256 digest of every distributed file except the checksum list itself. Verify it from the root with `sha256sum -c SHA256SUMS`.

## Build and replay

Run pdfLaTeX four times on `paper/main.tex` (the figures use TikZ; the bibliography is in the source):

```sh
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex   # four times
```

Replays, from `paper/anc`:

```sh
python -I -B check_binary.py   # and likewise calibrate, certificate, check_shares, families, profile, triangle
```

## Note on AI assistance

The language models Claude Opus 5.5 and GPT-6.3 Astra assisted with this work; the authors take responsibility for every claim (see "How this work was done" in the paper).

## Citation and license

Douglas, Seth, and Nidhal Mghirbi (2026). *No finite window determines how irreversible a hidden process must be: Inference from stationary records without a bound on the number of hidden states*. Version 1.0.0. Zenodo (reserved). https://doi.org/10.5281/zenodo.25502522. [Citation metadata](CITATION.cff)

Paper and documentation are licensed under CC BY 4.0; the replay programs under MIT. [Licensing details](RIGHTS.md)

# Snapshot asymmetry and the least rate of hidden irreversibility

Seth Douglas and Nidhal Mghirbi. Preprint, version 1.1.0, 24 December 2026. [Archive DOI](https://doi.org/10.5281/zenodo.25502521) (all versions); version 1.1.0: [10.5281/zenodo.25605072](https://doi.org/10.5281/zenodo.25605072). The archive holds exactly the files in `paper/`.

Changes in version 1.1.0: we credit K. Fathi ([10.5281/zenodo.25390235](https://doi.org/10.5281/zenodo.25390235)), Anonymous ([10.5281/zenodo.23721621](https://doi.org/10.5281/zenodo.23721621)) and R. He ([10.5281/zenodo.22684761](https://doi.org/10.5281/zenodo.22684761)), clarify the role of reversal and revise the title. Version 1.0.0 was titled “No finite window determines how irreversible a hidden process must be”. The theorems and programs are unchanged.

## Abstract

Fathi (18 December 2026, doi:10.5281/zenodo.25390235) showed that a reversible record of transition marks can match a fair coin through any finite length yet require arbitrarily high dissipation when reversal fixes every hidden state. Anonymous (28 October 2026, doi:10.5281/zenodo.23721621) showed that a smallest exact model can overstate the least dissipation. We minimize the path divergence rate over finite Markov chains, allowing reversal to exchange states with the same reading. We bound the asymmetry of a stationary snapshot. Two binary laws can agree through any prescribed length and require rates arbitrarily far apart, simultaneously for every snapshot allowance. At any fixed finite allowance, three-symbol laws can have identical reversal divergences at every length and an unbounded gap in rates. A variational formula recovers the least rate from word probabilities and computable constants. Without a state bound, no deterministic procedure using exact window queries can always halt and estimate the rate to a prescribed finite accuracy. For persistent motion on a triangle we find the threshold between divergent and vanishing rates as persistence grows. In continuous time with ordinary reversal, six states can beat every five-state fit to the same binary record with correlated dwell times.

## Results

- **Theorem A (no finite window).** No finite set of window lengths fixes the least rate. Binary records that agree throughout those windows can require arbitrarily different rates, simultaneously for every snapshot allowance. Fathi had shown earlier that a fair window can hide arbitrarily high dissipation when reversal fixes every hidden state ([Theorems 10–11](https://doi.org/10.5281/zenodo.25390235)); here reversal may exchange hidden states with the same reading.
- **Theorem B (the full law decides).** For a record with a finite realization and a finite allowance, the full law gives the exact answer by a variational formula: optimize over word scores and snapshot prices for each bound on the size of a component, then let the size bound increase.
- **Theorem C (visible divergence does not decide).** At every length the visible reversal divergence can be the same positive constant times the number of steps, while at any fixed finite allowance the least hidden rate ranges from that constant to arbitrarily large finite values.
- **Theorem D (persistent motion on a triangle).** With increasingly rare refreshes, at fixed bias and fixed allowance, the least rate diverges below a threshold allowance and tends to zero at and above it.
- **Theorem E (a binary sensor in continuous time).** Anonymous ([Theorem 1](https://doi.org/10.5281/zenodo.23721621)) had shown that four states can beat every three-state fit for a binary alternating renewal law; the sensor law here has correlated dwell times. Dobrynin and Stroujkova note, after their Eq. (11), that additional hidden states may further reduce entropy production, while the minimum over all finite-state Markov processes remains unknown. For the same sensor law in general networks, write μ for the mean switching rate and s² for the second derivative at zero of the probability of no switch. For μ > s, four and five states cost the four-rate minimum U, and six can beat U for some records. Along an explicit family the absolute saving with six states is unbounded. At the rates (32, 2, 10, 40) an explicit six-state realization saves exactly (75/149) log 2 nats per unit time.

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

Douglas, Seth, and Nidhal Mghirbi (2026). *Snapshot asymmetry and the least rate of hidden irreversibility*. Version 1.1.0. Zenodo. https://doi.org/10.5281/zenodo.25605072. [Citation metadata](CITATION.cff)

Paper and documentation are licensed under CC BY 4.0; the replay programs under MIT. [Licensing details](RIGHTS.md)

# The lifetime of a barely overloaded fiber bundle

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

Read the [12-page paper](proof.pdf) or its [source](proof.md). We ask about the probability of a long cascade when a constant total load is set just above the strength of the particular sample. The two limiting theorems cover the typical time scale and the far tail of the continuum law. They leave open the limit when sample size and scaled duration grow together.

## Reproduction

Run `sh run.sh` in this directory with Python 3 and NumPy (tested with 2.5.5). Compare with [output.txt](output.txt). Use standard Python with assertions enabled.

- `python3 exact.py pmf.json` checks a candidate table in the format of [pmf.json](pmf.json). Keys are decimal fiber counts 1 through 10. The row for n gives probabilities at 1 through n rounds, in canonical reduced Fraction strings. To print a new reference omit the argument.
- `python3 normalized.py pmf.json` checks the same table by conditioning on the largest threshold. Both exact programs use only the standard library.
- `python3 audit.py` compares a quasistatic loading algorithm and direct rank updates, checks the probability of the longest cascade and runs a separate simulation.
- `python3 scales.py` compares mean lifetimes on the two sides of failure. The simulations use integer thresholds to keep ties exact. They do not test an asymptotic tail rate.

See [audit.md](audit.md) and [development.jsonl](development.jsonl) for checks and dated technical excerpts. Rebuild the PDF using Pandoc and TeX Live.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

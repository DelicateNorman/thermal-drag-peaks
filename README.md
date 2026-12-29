# Speed peaks in blackbody drag

[22-page note](proof.pdf) · [Markdown source](proof.md) · [Checks and limitations](audit.md) · [Technical excerpts](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

An isotropic particle in a blackbody field has $n$ distinct sharp resonances with fixed positive strengths. How many local maxima can its steady-state drag magnitude have as its speed varies? We ask whether $n$ is always an upper bound.

![Two and three lines, with the contributions shown as dashed curves and the certified samples marked in orange](peaks.png)

Sections 1–3 give the one-line and two-line results. Sections 4–5 certify a curvature comparison at all temperatures. Sections 6–8 find the onset of two peaks at low bath temperature. Section 9 constructs examples with at least as many peaks as lines and gives a coarse upper bound. The sharp general upper bound is open. Section 10 gives the source and conventions.

## Reproduction

We used Python 3.12.3 with python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.3.0. Run in this directory.

~~~sh
python -B boxes.py
python -B identity.py
python -B verify.py
python -B audit.py
~~~

- [boxes.py](boxes.py) checks the curvature inequalities by interval subdivision and rejects two altered margins. See [boxes.txt](boxes.txt). The count of accepted cells can depend on arithmetic precision and package version.
- [identity.py](identity.py) verifies all four implemented derivative formulas against a symbolic recurrence, checks cancellation of a shared logarithm and bounds the large-argument geometric moments. See [identity.txt](identity.txt).
- [verify.py](verify.py) checks the limiting threshold, its first correction and two finite examples by ball arithmetic. Five altered inputs fail their respective tests. See [verified.txt](verified.txt).
- [audit.py](audit.py) uses direct integration, exponential series and numerical differentiation for independent checks. See [audited.txt](audited.txt).

The programs identity.py and audit.py import definitions from boxes.py. The technical excerpts include exploratory computations and draft passages. Use the final scripts for the reported results.

The [plotting script](plot.py) recreates the [illustration](peaks.png) with NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. To typeset the note use Pandoc, TeX Live and the supplied [layout](layout.tex).

~~~sh
python -B plot.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

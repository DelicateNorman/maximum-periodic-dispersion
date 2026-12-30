# Maximizing diffusion with a bounded periodic drift

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal proposer contributions of 50% each.

[11-page note](proof.pdf) · [Markdown source](proof.md) · [Development summary](audit.md) · [Technical excerpts](development.jsonl)

When one can choose any drift between zero and an upper limit, does the best single slow interval become globally optimal at a single threshold? We prove strict suboptimality at cap four and optimality for all sufficiently large caps. The comparison at intermediate caps remains open.

## Reproduce

Use Python 3 with python-flint and SymPy. With assertions enabled, run `sh run.sh` from this directory and compare with [output.txt](output.txt).

- [verify.py](verify.py) checks 1,024 intervals for the cap-four problem in Section 4 using Arb. It tests the smooth competitor and rejects four invalid or unsupported bounds, including one calculation at insufficient resolution.
- [direct.py](direct.py) uses direct integration of the two segments. The sign test uses exact Bernstein coefficients and rational bounds on Taylor tails. It prints a decimal approximation of the least coefficient for convenience.
- [algebra.py](algebra.py) checks the quartic remainder, boundary derivatives, agreement of the two formulas and the expansion of the optimized value.

The programs check the finite comparison and selected identities. The proof of eventual global optimality is analytic. No program here infers a global optimum by comparing only a finite list of shapes.

To rebuild with Pandoc and TeX Live, use the supplied [layout](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

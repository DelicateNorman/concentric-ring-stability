# Axial stability through concentric rings

[16-page note](proof.pdf) · [Markdown source](proof.md) · [Checks and limitations](audit.md) · [Technical excerpts](development.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

How many intervals of release heights produce transversely stable motion along the common axis of $n$ massive rings? The question asks whether $2n-1$ is an upper bound.

![The angle at the upper turning point for a single ring and two concentric rings](bands.png)

The shaded strip marks strict transverse stability. The seven orange points have certified stability classifications. The curves illustrate numerical solutions.

Theorem 1 gives confinement, finiteness for each system and a sufficient radius condition for one band. Theorem 2 gives exactly $2n-1$ bands in a family of well-separated systems, with asymptotic formulas for all edges. The general upper bound is open.

## Reproduction

We used Python 3.12.3 with python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Run in this directory.

~~~sh
python -B verify.py
python -B identity.py
python -B audit.py
python -B limit.py
OPENBLAS_NUM_THREADS=1 python -B plot.py
~~~

- [verify.py](verify.py) certifies the two tables of Section 7 with ball arithmetic and tests five rejections. It needs only python-flint. In [verified.txt](verified.txt) bounds for the first coordinate precede those for the second at each amplitude. Divide the integers by one million.
- [identity.py](identity.py) checks identities and the concentration integral with SymPy. See [identity.txt](identity.txt).
- [audit.py](audit.py) integrates the equations in physical time using SciPy. It imports the tables and ball calculation from verify.py to compare the independent numerical endpoints with the enclosures. See [audited.txt](audited.txt).
- [limit.py](limit.py) tests the limiting intermediate band for four widely separated rings. See [limit.txt](limit.txt).
- [plot.py](plot.py) produces [bands.png](bands.png). The optional thread setting limits the size of the numerical worker pool.

The technical excerpts include exploratory code and draft passages. The final scripts give the reproducible results. To typeset the note, use Pandoc, TeX Live and the supplied [layout](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

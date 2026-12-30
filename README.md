# A 2-Adic Valuation Conjecture for Signed One-Factorizations of Complete Graphs

**[Qingyong Liu](https://orcid.org/0009-0005-9968-512X)** · Preprint v1.0.0 · 30 December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Release](https://github.com/thriller1982/square-valuation-conjecture/releases/tag/v1.0.0)

## Square Valuation Conjecture

Place the labelled vertices of $K_{2n}$ on a circle in order. Give each perfect matching the sign $(-1)^c$, where $c$ counts crossing pairs of edges. Multiply these signs within a one-factorization, then sum over all unordered one-factorizations on the labelled vertices to obtain $S_{2n}$.

For every integer $n\ge 1$, we conjecture

$$
\nu_2\big((2n-1)!\,S_{2n}\big)=(n-1)^2.
$$

Here $\nu_2$ counts factors of two, with $\nu_2(0)=+\infty$. The factorial orders the matchings. A proof would settle the List Edge-Coloring Conjecture for even complete graphs via the known nonvanishing criterion. **The general formula remains conjectural.**

## Evidence

For orders 2 through 14 in steps of two, the ordered valuations are **0, 1, 4, 9, 16, 25, 36**. [Uyar, Section 5](https://aliuyar.dev/math/graph-conjectures-lean-partial-results/) reports computations through order 12. At order 14 we obtain

$$
S_{14}=-95\,945\,720\,530\,099\,765\,248\,000.
$$

Its valuation is 26, and the factor $13!$ adds 10. The ordinary total agrees with [Kaski and Östergård](https://arxiv.org/abs/0801.0202). The signed difference satisfies [Jafari's congruences](https://arxiv.org/abs/2608.22895).

## Reproduce the results

From the repository root, run `python verify.py counts.txt` with Python 3.8+ and assertions enabled. This checks the [recorded rows](counts.txt) against reference values, directly enumerates through order 8 and produces the [verification table](verified.txt). It does not recompute the larger orders.

For a full count, use a fresh PowerShell process on x86-64 with AVX2 and AVX-512BW/VL. Tested on Windows with PowerShell 7.7. Allow several GB of free RAM. Order 14 took about 19 minutes on the test machine.

```powershell
pwsh -NoProfile -File ./run.ps1 > rerun.txt
python verify.py rerun.txt
```

[Audit.cs](Audit.cs) computes both totals without reading the expected values. The signed and unsigned counts should match exactly. Parallel cache insertion can change record counts and timing. The paper describes the recurrence, sign rule and tests. Compile it with two passes of `pdflatex paper.tex`.

## License

The paper, documentation and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The C#, PowerShell and Python code is licensed under [MIT](LICENSE-CODE). AI assistance was used for exploration, programming, checking and drafting.

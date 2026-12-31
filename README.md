# A 2-Adic Valuation Conjecture for Signed One-Factorizations of Complete Graphs

**[Qingyong Liu](https://orcid.org/0009-0005-9968-512X)** · Preprint v1.1.0 · 31 December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Release](https://github.com/thriller1982/square-valuation-conjecture/releases/tag/v1.1.0)

## Square Valuation Conjecture

Place the labelled vertices of $K_{2n}$ on a circle in order. Give each perfect matching the sign $(-1)^c$, where $c$ counts crossing pairs of edges. Multiply these signs within a one-factorization, then sum over all unordered one-factorizations on the labelled vertices to obtain $S_{2n}$.

For every integer $n\ge 1$, we conjecture

$$
\nu_2\big((2n-1)!\,S_{2n}\big)=(n-1)^2.
$$

Here $\nu_2$ counts factors of two, with $\nu_2(0)=+\infty$. The factorial orders the matchings. A proof would settle the List Edge-Coloring Conjecture for even complete graphs via the known nonvanishing criterion. **The general formula remains conjectural.**

## Evidence

For orders 2 through 16 in steps of two, the ordered valuations are **0, 1, 4, 9, 16, 25, 36, 49**. [Uyar, Section 5](https://aliuyar.dev/math/graph-conjectures-lean-partial-results/) reports computations through order 12. At order 14 we obtain

$$
S_{14}=-95\,945\,720\,530\,099\,765\,248\,000.
$$

Its valuation is 26, and the factor $13!$ adds 10. The ordinary total agrees with [Kaski and Östergård](https://arxiv.org/abs/0801.0202). The signed difference satisfies [Jafari's congruences](https://arxiv.org/abs/2608.22895).

At order 16, Pfaffian pair elimination gives

$$
S_{16}\equiv 2^{38}\pmod{2^{39}},\qquad \nu_2(15!\,S_{16})=38+11=49.
$$

This determines the valuation without computing the full decimal count.

## Verify order 16

Download [square-valuation-v1.1.0.zip](https://github.com/thriller1982/square-valuation-conjecture/releases/download/v1.1.0/square-valuation-v1.1.0.zip) and extract it to a short path. The release asset contains the numerical cache and transition maps omitted from Git. With Python 3.11+ and assertions enabled, run from the extracted directory

```sh
cd k16
python audit_final_core_references.py
python verify_k16_exact.py
```

Both controls should pass. The checker reconstructs all 15 branches, verifies orbit counts and signed weights, and checks the modular sum against the [certificate](k16/K16-FINAL-CERTIFICATE.json). Expect 131,617 combined terms, zero unknowns and normalized residue 32,768 modulo 65,536. This audit uses the stored values of 4,590,728 states. For a fresh numerical evaluation using the supplied maps, see `k16/REPLAY.md` in the ZIP.

## Reproduce full counts through order 14

From the repository root, run `python verify.py counts.txt` with Python 3.8+ and assertions enabled. This checks the [recorded rows](counts.txt) against reference values, directly enumerates through order 8 and produces the [verification table](verified.txt). It does not recompute the larger orders.

For a full count, use a fresh PowerShell process on x86-64 with AVX2 and AVX-512BW/VL. Tested on Windows with PowerShell 7.7. Allow several GB of free RAM. Order 14 took about 19 minutes on the test machine.

```powershell
pwsh -NoProfile -File ./run.ps1 > rerun.txt
python verify.py rerun.txt
```

[Audit.cs](Audit.cs) computes both totals without reading the expected values. The signed and unsigned counts should match exactly. Parallel cache insertion can change record counts and timing. The paper describes the recurrence, sign rule and tests. Compile it with two passes of `pdflatex paper.tex`.

## License

The paper, documentation and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The project code is licensed under [MIT](LICENSE-CODE). AI assistance was used for exploration, programming, checking and drafting.

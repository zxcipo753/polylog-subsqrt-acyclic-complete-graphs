# Polylogarithmic and sub-square-root acyclic edge colorings of complete bipartite, complete, and multipartite graphs

Qian Peng and Peiwei Wu · December 10, 2026 · Version 1.0.0

[Manuscript (PDF)](acyclic_edge_coloring_complete_graphs.pdf) · [LaTeX source](acyclic_edge_coloring_complete_graphs.tex) · [Citation metadata](CITATION.cff)

An acyclic edge coloring is a proper edge coloring in which any two color classes form a forest. How much larger than the maximum degree must the palette be if the orders of the parts can be chosen arbitrarily?

| Graph | Upper bound on the acyclic chromatic index |
| --- | --- |
| Complete bipartite, $1\le m\le n$ | $n+O((\log n)^3)$ |
| Complete, on $n$ vertices | $n+O(n^{117/250})$ |
| Complete $t$-partite, on $t$ parts of size $m$, for fixed $t\ge2$ | $(t-1)m+O_t(m^{117/250})$ |

In the bipartite construction, parallel transversals enlarge a prime-order Latin square. A winding count bounds the number of cycles made by two field colors, and four boundary vertices meet them all when the number of transversals is even. The remaining exterior paths induce matchings on a smaller square. Random permutations and a counting argument repair its coloring at a cost of $O((\log n)^2)$ colors per recursion level.

For a prime $p>k$, the weighted block construction colors $K_{n,n}$ at $n=k(p-1)$ with $kp=n+k$ colors. An even weight on the cyclic group gives the same palette for $K_n$ when $k$ is odd. Taking unions of perfect matchings on an even base gives the multipartite construction. Bertrand's postulate yields an elementary square-root excess for complete and complete bipartite graphs. A two-level Selberg sieve gives the exponent $117/250$ by finding $kp$ in a short interval with $k$ small and coprime to a prescribed fixed integer.

## Finite verification

The deterministic Python verifier uses only the Python 3.8+ standard library. It checks actual edge colorings, finite enumerations and exact inequalities. The manuscript proves the general winding, probability and number-theoretic estimates. [Verifier](verify_acyclic_complete_graphs.py) · [Recorded results](verification_summary.json)

| Check | Coverage |
| --- | --- |
| Boundary switches | All 33,240 slope-two cases with prime $5\le p\le73$, nonzero color difference and $2\le r\le p-1$, comparing the slot map to walks in the enlarged graph. Additional slopes through six are tested at primes through 23. |
| First returns | All 52 pairs with $17\le p\le127$, even $r$, and $1\le p-r<p/16$. The inverse walks certify the return time, and the sum of the times detects an orbit missing the interval. |
| Corner estimates | All 6,375 conditional path-closure inequalities at order four, all 5,913 permutations through order seven, 1,996 bin histograms, and two closing orders against direct enumeration on 140 histories. The forced 25-cell grid and the six-cycle with repeated hit source are realized together. |
| Recursive assembly | Every color pair on the uncontracted squares of side 100, 194, 206 and 205. Repaired inner squares of sides 48, 94 and 100 are reused at outer orders 100, 194 and 206. Other examples test palette padding and the affine corner near twice a prime. |
| Weighted blocks | Full bipartite, clique and multipartite colorings, including $K_{12}, K_{30}, K_{90}, K_{240}$, and $K_{3\times12}, K_{3\times20}, K_{2\times72}, K_{2\times220}$. The last example uses cofactor five. Both coefficient sums are checked on 87,408 refined block orbits over the field of order 1009. |
| Sieve | Exact rational checks of both levels, all six error exponents, the eight-bin upper sum, and the Selberg weight identities at four finite radii. |

## Reproduction

Run from the directory containing the manuscript. The two verifier commands compare their output byte for byte with the recorded JSON. Tectonic 0.17.0 builds the PDF, figure and bibliography from the single source file.

~~~sh
OMP_NUM_THREADS=1 python3 -B verify_acyclic_complete_graphs.py --output verification_summary.json
OMP_NUM_THREADS=1 python3 -B verify_acyclic_complete_graphs.py --output - | cmp verification_summary.json -
PYTHONHASHSEED=90217 OMP_NUM_THREADS=1 python3 -B verify_acyclic_complete_graphs.py --output - | cmp verification_summary.json -
SOURCE_DATE_EPOCH=1796860800 tectonic acyclic_edge_coloring_complete_graphs.tex
shasum -a 256 -c SHA256SUMS.txt
~~~

The SHA-256 manifest covers the eight payload files. [Checksums](SHA256SUMS.txt)

## Authors and license

Qian Peng is the corresponding author at qianpeng@student.unimelb.edu.au. [Qian Peng's ORCID](https://orcid.org/0009-0009-2486-2485) · [Peiwei Wu's ORCID](https://orcid.org/0009-0008-3096-1669)

The manuscript, figures, documentation and JSON files use CC BY 4.0. The verifier uses the MIT License. [License terms](LICENSE)

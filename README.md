# Exact checks for two-message zero-error computation

This supplement accompanies *The cost of merging identical rows in two-message zero-error computation*.
Keep the six files in one directory. With Python 3.9 or later, run

```sh
python -B verify.py
```

The verifier uses the standard library, reads only local files and writes its report to the terminal. Leave assertions enabled. It rejects `-O`, `-OO` and nonzero `PYTHONOPTIMIZE`. A successful run ends with `All checks passed.`

## Tables and certificates

The quantity D(b,m) is the worst excess expected length in bits for a class of m identical rows with b possible answers. The verifier compares every entry of `values.csv` and `table.tex` with its recomputed value. The CSV lists all 77 cases as exact fractions. Import the last column as text to preserve fractions. The LaTeX file contains the nine selected rows and uses the booktabs package.

- **Canonical list.** In `canonical.json`, each key is a pair `b,m`. The 45 cases with 2 <= m <= b <= 10 are joined by the 32 combinations of b in {11, 12, 16, 20, 24, 32, 48, 64} and m in {2, 3, 4, b}. The decreasing probability vector `p` gives a lower bound by Huffman merging. Zero-weight legal symbols remain in the heap. Each record `[i,j,h,t,w]` in `flow` sends mass w from state (i,j) to (h,t). The verifier checks every transition, unit flow conservation and the upper bound over all uniform initial segments. Both bounds must equal `value` before taking the positive part.
- **Two-layer enumeration.** For b <= 10, the verifier independently generates full tree depth profiles, reserves a deepest leaf at each stage and assigns outputs to nonempty groups. It drops profiles dominated in every prefix sum. The first depth in each group is reduced by one to absorb the additive bit. In `enumeration.json`, the 32 remaining games use mixtures over full tree profiles and uniform initial segments. The verifier checks both mixtures, reconstructs the winning profiles and compares all 45 optima with the canonical list.

## Further checks

- The five-output example gives limiting costs of 32/10 and 28/10 bits.
- The nine-column example in the discussion checks both reply conventions. Splitting changes the cost from 3.230 to 3.226 bits under the common prefix condition and from 3.200 to 3.220 with separate reply codes.
- For the two three-by-four laws the verifier compares all 15 nonempty projections of (X, Z, G, Y), where G is the row class. Integer weights sum to 140. The merged cost is 103/35 bits under both laws. Splitting gives 102/35 and 104/35 bits, so the optimal gains are 1/35 and zero.
- For every m from 2 through 128 the verifier constructs the integer queue and confirms a saving of one unit of unnormalized weighted length by Huffman merging. The reserve construction is also checked for 2 <= m <= 25 and heights 0, 1, 3 and 6.

These finite checks evaluate supplied rational witnesses and require no numerical optimizer. The general reductions, limiting results and tree theorem rely on the proofs in the article.

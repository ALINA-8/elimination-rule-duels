# Josephus duels: computational supplement

Supplementary code and numerical data for the manuscript
**Combinatorial Properties of Win Words in Duels of Elimination Rules**
(«Комбінаторні властивості слів перемог у дуелях правил вибування»).

The theorem, table and figure numbers refer to the revised 17-page Ukrainian manuscript.
The manuscript is not distributed in this repository.

## Contents

| File or directory | Purpose |
| --- | --- |
| `josephus.py` | Definitions of the circular and row elimination rules, seven comparison criteria, bitwise formulas, win words, Hamming distance, reset points and the periodic-direction automaton |
| `verify_all.py` | Independent finite checks of formulas, blocks, numerical examples and printed tables; exits with an error on a discrepancy |
| `reproduce.py` | Regeneration of all four tables and all seven figures; exports the numerical inputs |
| `requirements.txt` | Python dependencies |
| `results/data/` | CSV files for the tables and figures, and Section 7 numerical observations |
| `results/figures/` | Regenerated figures as PDF and PNG |
| `results/verification.txt` | Output of the full verification run |
| `results/reproduction.txt` | Output of the generation run |
| `results/environment.txt` | Versions of Python and dependencies used for the included output |

## Reproduce

Requires Python 3.10 or later. From this directory:

```sh
python -m pip install -r requirements.txt
python verify_all.py
python reproduce.py
```

To run a smaller smoke test:

```sh
python verify_all.py --quick
```

To write regenerated data elsewhere:

```sh
python reproduce.py --output regenerated
```

The full run takes tens of seconds on a typical desktop, depending on the
machine. The largest arrays in the plotting script have length 2^22 + 1;
allow roughly 500 MB of available memory. No random sampling, internet
connection, or external datasets are required after installing dependencies.

## Notation and example

All participant positions are **1-based**. Direction indices are zero-based.
A denotes a win of the first rule, B the second rule, T a tie.
The word starts at n=2, and W_m consists of the entries for
2^m <= n < 2^(m+1).

- J = J_2: classical Josephus rule.
- K: step 2 in the reverse counting direction, starting at n.
- H: row elimination, always from the left.
- M: row elimination with alternating directions L,R,L,R,...
- M_sigma: row elimination with prescribed directions sigma.
- V_(a,b): circular rule with step a when the number remaining is even,
  and b when it is odd.

```python
from josephus import J, M, M_sigma, word, block, directions

print(J(10), M(10))                         # 5 8
print(M_sigma(10, directions("LRR", 3)))     # 4
print(word(J, M, 2, 21))                    # BABAAABBBBAAAABBBBAA
print(block(J, M, 3, "paperfolding"))        # one dyadic block
```

## Verification ranges

| Result | Full-run range |
| --- | --- |
| Equation (2.1), rules J_q, K, H, M, V | Direct circular simulations for q=1,...,8 and n<=1500; K,H,M and six choices of V_(a,b) through n=2500 |
| Lemmas 2.2, 2.3 | n<=100; every m-bit pair of k and mask for m<=11 |
| Theorem 3.1 | All effective direction prefixes for 2<=n<2^10 (equivalent to all length-10 direction strings, since unused suffixes do not affect the result) |
| Theorems 3.3 and 3.8 | All direction prefixes for m<=11, under the hypotheses of each theorem |
| Theorem 3.6 | Direct finite comparison of the constructed DFA for five sample eventually periodic sequences and recovery of the direction from the word |
| Proposition 4.1, Theorems 4.2 and 4.4 | All effective direction prefixes through D_10; the Thue–Morse formulas require sigma_0=L |
| Corollaries 4.3, 4.5 | First 13 exact Hamming distances for alternating directions |
| Theorem 5.1 | 946 distinct rational alpha values, including all denominators <=40, tie-producing values for n<512 and the neighborhoods of the three critical values; m<=9 |
| Remark 5.2 | All five printed examples at m=12 |
| Section 6 | All n<=2^18-1 for the Jacobsthal block formulas, reset points, the two variable-step rules and the finite comparison in Corollary 6.4 |
| Tables 2 and 4 | All printed survivor values, all nine word prefixes and the first ten complete run lengths |
| Proposition 7.2 | Reset points for q<=12, n<=2^20 |
| Proposition 7.3 | All 780 integer pairs 1<=p<q<=40, n<=2^16; consecutive and initial ties |
| Theorem 7.4 | Every applicable N<=2^20 for 1<=p<q<=10 |
| Section 7 numerical observations | All n up to 2^22 for the A-frequency extrema; tie counts up to 2^18 and longest non-tie runs at powers 2^8,...,2^18 for (2,3) and (3,4) |

For the moving target criterion, exact integer or rational arithmetic is used,
not floating-point comparisons of distances. In Figure 7 the fraction of A
in the prefix w(2)...w(N) is the A count divided by N-1 (prefix length).
The proof's F(N)/N normalization has the same asymptotic behavior. The
Figure 7 CSV contains the actual plotted log-spaced points; extrema and tie
counts in the numerical observations are calculated over the **entire**
stated integer range.

The figures are regenerated from the mathematical definitions using
Matplotlib with English labels. They reproduce the mathematical content, not
the exact original PDF layout. In Figure 3, m=3 and m=4 illustrate the odd
and even cases; the other panels use the parameters specified by the manuscript.

**Scope.** These tests compare formulas and independently computed finite
values, and illustrate asymptotic behavior. They do not replace analytical
proofs, certify mathematical novelty, or establish any infinite limiting claim.
Theorem 7.6 is illustrated by Figure 7, not established numerically.

## Українською

Це супровідні матеріали до статті «Комбінаторні властивості слів перемог
у дуелях правил вибування». Скрипт `verify_all.py` перевіряє формули на
скінченних діапазонах, а `reproduce.py` генерує таблиці, рисунки 1–7
та відповідні CSV-дані. Нумерація результатів відповідає виправленому
17-сторінковому рукопису. Чисельна перевірка не замінює доведень.

The repository owner should choose any release license and citation metadata
before public distribution.

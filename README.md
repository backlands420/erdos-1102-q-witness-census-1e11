# Erdős #1102: Q-witness census for 2^j±1 and j!±1, extended from 10^7 to 10^11

Finite computational partial result. It does not solve #1102 and says nothing
about property P (open for these sets). It extends the exact witness counts
of David Balsa (erdos-1102-squarefree-q-witnesses, n <= 10^7) by four decades.

Definition (as in his repository): n is a witness for A if n+a is squarefree
for every a in A with a < n. A1={2^j+1, j>=1}, A2={2^j-1, j>=1}, A3={j!+1, j>=1},
A4={j!-1, j>=2}.

## Counts (exact; checkpoints 10^1..10^10 in data/results_1e11.txt)

| set | <=10^7 (his) | <=10^8 | <=10^9 | <=10^10 | <=10^11 | max gap <=10^11 |
|---|---|---|---|---|---|---|
| A1 | 102780 | 861504 | 7632523 | 67698882 | **599698633** | 3150 (98917532924->98917536074) |
| A2 | 102777 | 861501 | 7632520 | 67698879 | **599698630** | 3150 (98917532926->98917536076) |
| A3 | 476511 | 4424542 | 42676730 | 416397517 | **4057121786** | 368 (98278912540->98278912908) |
| A4 | 1321301 | 12288088 | 118574941 | 1157052958 | **11275129766** | 152 (23877184308->23877184460) |

Largest witnesses <=10^11: 99999999644, 99999999646, 99999999964, 99999999984.
Sum of witnesses mod 2^64 (<=10^11): 10703049941027759966, 10703049942226108613,
16813733703576116885, 6022043540878922534.
Counts <=10^7 reproduce his table exactly (also his largest witnesses and max gaps).
Not computed: the a<=n variant beyond 10^7 (differs only if n equals a shift with 2n not squarefree).

## Method
src/q1102.c: segments of 2^22 values of n; for each shift a < n, mark n with
p^2 | n+a for all primes p <= sqrt(N+a) (byte sieve), AND over shifts. OpenMP.
10^9 in 10 s, 10^11 in about 23 min on 4 cores.

## Verification
review/rev1102.py is an independent numpy implementation (separate sieve, separate
shift lists). It reproduces counts, last witness, max gap and sum of witnesses for
all four sets on the full range [0,10^7] and on the window (99.00e9, 99.01e9]
(compare review/window_C_* with review/window_numpy_*): identical. The full counts
to 10^11 were not recomputed independently.

Run: gcc -O2 -fopenmp -o q1102 src/q1102.c -lm && ./q1102 100000000000
Window: src/q1102w.c, ./q1102w HI LO.
OEIS: the counts were searched on 2026-12-26 (no matches).

## Second check before publishing
A second Claude session wrote a plain Python brute force (squarefree table, direct test of every shift) and reproduced the checkpoint counts at 10^1 … 10^6 for all four sets (e.g. 17141, 17139, 52995, 146998 at 10^6). David Balsa's submission on this site (fubkdc, VERIFIED, n ≤ 10^7) is the previous table.

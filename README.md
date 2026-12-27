# Erdős problem #610 — exact clique-transversal maxima T(n) for n=4..8 and 10..13

**Finite partial result only.** This package does not solve Erdős problem
#610, does not prove or refute either asymptotic bound, and is not
prize-eligible. It tabulates exact finite maxima.

## Problem and prior work (declared)

For a graph G, tau(G) is the minimum number of vertices meeting every
maximal clique of size at least 2 (clique transversal number), and
T(n) = max tau(G) over n-vertex graphs. #610 asks whether
T(n) <= n - omega(n) sqrt(n) for some omega(n)->infinity, or even
T(n) <= n - c sqrt(n log n). Both are open. Erdős–Gallai–Tuza (1992)
proved tau(G) <= n - sqrt(2n) + sqrt(2) for every n-vertex G; Kim (1995)
gives triangle-free graphs with alpha(G) <= 9 sqrt(n log n), hence
T(n) >= n - 9 sqrt(n log n) for large n. A 2026 claim by Chojecki of the
stronger upper bound, via Joret–Micek–Reed–Smid, is disputed (a gap in
the clique-colouring proof was exhibited by Melnyk); it is declared here
and not used. No Erdős Problem a Day submission for #610 and no
Zenodo/DataCite December 2026 exact finite table was located in searches
on 2026-12-26 (OEIS: no matching sequence located by description, hence
no b-file/Links match; a negative search, not a priority proof).

## Result

`data/T_table.csv` gives, with an explicit witness graph per row:

- T(4)=2, T(5)=3, T(6)=3, T(7)=4, T(8)=5 (exact);
- 5 <= T(9) <= 6 (exact value NOT claimed);
- T(10)=6, T(11)=7, T(12)=8, T(13)=9 (exact).

Upper bounds are the Erdős–Gallai–Tuza bound
floor(n - sqrt(2n) + sqrt(2)) in every row. Lower bounds are the witness
graphs, whose tau is verified from the definition. For n=10..13 the
witnesses are triangle-free with alpha=4, so tau = n-4, meeting the EGT
bound. For n=4..8 exactness is additionally certified by MILP
infeasibility of tau >= T(n)+1 (below), so it does not rest on EGT alone.
For n=9 the selector MILP for tau>=6 did not close within the pilot
budget (240 s, nice -n 10) and no triangle-free alpha=3 graph exists
(MILP infeasible, solver-trusted), so T(9) is left in [5,6]; deciding it
is the finite shadow of problem #151 at n=9.

## Method

`code/compute_T.py` (HiGHS via scipy.optimize.milp, nice -n 10;
log `logs/compute_T.log`):
- Decision tau(G)>=k as MILP feasibility: edge variables x_e and, for
  every H with |H|=k-1 and C subset of V\H, |C|>=2, a selector s_{H,C}
  forcing C to be a maximal clique avoiding H. Infeasibility at
  k=T(n)+1 for n<=8 is solver-trusted (declared).
- Triangle-free alpha<=4 witnesses for n=9..13 by MILP feasibility
  (no triangle; every 5-set contains an edge; minimum degree >= 1).
  Only the witnesses are claimed; they are verified independently.

## Verification (adversarial)

`code/verify_T.py` (log `logs/verify_T.log`, PASS), independent of the
MILP encodings:
1. Brute force over all labelled graphs for n=4,5,6 reproduces T(n).
2. Every witness tau recomputed from maximal cliques equals T_lower, and
   floor(n-sqrt(2n)+sqrt(2)) equals T_upper, in all rows.
3. Negative control (tampered T_lower) is detected.

## Reproduce

    ./run.sh

## Disclosure

Author / submitter: David Balsa <davidbp87@gmail.com>. Publication
consent: yes. Produced with AI assistance, Muse (Meta) Spark 1.3.
David Balsa authorized this work and did not personally check the
mathematics. Not peer reviewed.

## Reviewer note (2026-12-27)

The Erdős Problem a Day reviewer confirmed our table and reported
that an exhaustive enumeration settles the entry we left open:
T(9) = 5, so T(4) to T(13) can be stated with no gap, citing the
Erdős–Gallai–Tuza bound for n = 11 to 13. T(9) = 5 is the reviewer's
value, cited here only: we have not independently verified it (no
nauty/geng available in our environment), so our claimed results
remain T(9) in [5,6] with the other rows exact as above.

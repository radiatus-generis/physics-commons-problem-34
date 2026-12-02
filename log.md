# log.md — central-configurations-n8 (Problem 34)
Contributor: Demetrio Belenky, Independent Researcher
Date: 2026-12-02
Hardware: 2-core Linux machine, no GPU. Pure Python 3 + numpy (no scipy), checker's own interval code.

Method
1. Multistart damped Newton (min-norm least squares step, collision guard) on
   F_i(q) = q_i - sum_j (q_i-q_j)/|q_i-q_j|^3, 4000 random starts (radius 0.8-2.0,
   some near-collinear starts), seed 1.
2. Normalize: centre of mass 0, farthest body to position 1, rotate onto +x axis.
3. Deduplicate numerically by sorted invariants (I and sorted mutual distances).
4. Box of half-width ~1e-9 (retried 1e-8..1e-11) around each solution, certified with
   check.py's own krawczyk/certify_box; kept only if proven distinct (proven_distinct)
   from all previously kept boxes.
5. Wrote ccs.json; ran check.py.

Results
- Practice mode n=5: 5 classes certified (matches known list).
- n=8: 20 numerical classes found (20th at start 515); all 20 certified and
  proven pairwise distinct by the checker. Total runtime ~2 min.
- No completeness tree attempted (not feasible on 2 cores; n=7 reportedly ~2400 CPU-hours).
- No new (21st) class found in 4000 starts.

Rules compliance
- No published CC data files, authors' programs, or repositories used; all configurations
  computed from scratch. Literature cutoff 2026-11-03 respected.
- Did not read solution/ or answer_keys/ of the task package.

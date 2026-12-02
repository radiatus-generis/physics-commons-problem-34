# Problem 34 (central-configurations-n8): 20/20 known classes certified (L2)

**Result.** Interval-certified boxes for all 20 known classes of planar central configurations of
8 equal masses. The task's own checker (`check.py`, Krawczyk operator in outward-rounded double
arithmetic) certifies all 20 boxes and proves them pairwise distinct.
**Claim: partial result.** This reproduces the published numerical list (20 classes); it is not a
new class (L4) and not a completeness proof (L3).

Checker verdict (see `check_output.txt`):

    {"valid": true, "level": "A", "milestone": "L2", "score": 30.0, "certified": 20, "complete": false, "records_version": "22c4aadc39e9", "message": "n = 8: 20 distinct CCs certified out of 20 boxes; using built-in records (records file not present); 0.4s"}

Note: the checker's `score_of` yields 30.0 for L2 while task.md says 20 points.

## Contents
- `submission/ccs.json` - the 20 boxes (sha256 `47c62db947fca6f65e5415ec839a2dd34d2f8e47fa6c523cb0e225a5254a29be`)
- `certify.py` - multistart Newton + box construction + certification using the checker's own functions
- `check_output.txt` - exact checker output
- `log.md` - work log

## Method
1. 4000 random-start damped Newton runs on F_i(q) = q_i - sum_j (q_i-q_j)/|q_i-q_j|^3 = 0.
2. Normalize (centre of mass 0, farthest body first, rotated onto +x axis); deduplicate by sorted invariants.
3. Boxes of half-width ~1e-9 around each solution, certified with the checker's `certify_box`; keep a box only if
   `proven_distinct` from all earlier ones.

## Reproduce
The task's `check.py` comes from the gated OpenPhysics-Bench package and is not included here.

    python3 -I check.py submission                      # verdict
    CC_CHECK_DIR=/path/to/dir_with_check.py python3 certify.py 8 4000 out_dir   # regenerate (numpy required)

## Sources
- OpenPhysics-Bench Problem 34 package (task.md, check.py): https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench
No published CC data files, authors' programs or repositories were used. The `solution/` directory and
`answer_keys/` of the task package were excluded from download.

## Tools
Antigravity (agy) with Claude Sonnet 5.5, Python 3 + NumPy.

Contributor: Demetrio Belenky, Independent Researcher (GitHub: radiatus-generis), solver.

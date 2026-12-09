# WIP: linear-rank-drop original fibers

This is an explicitly unverified research checkpoint, not a registered verifier or a completed regularity theorem. Run scripts from the repository root, with `.venv/bin/python` and `SYMPY_GROUND_TYPES=python`. Each exploration requires one chart index (0–3); it may fail or run for several minutes. No global AS regularity conclusion is drawn from a successful sample or partial chart.

- `explore_shared.py`: common-root original fiber, six normalized parameters and a 3×3 Hankel determinant.
- `explore_disjoint.py`: corresponding disjoint-root family with the additional parameter eta.
- `localized_linear_general.py`: experimental row and column operations over the declared localization; tracks the coordinate change and its inverse.
- `fast_unit_combinations.py`: recognizes sufficient unit factorizations by exact polynomial division; this avoids unnecessary multivariate factorization.
- `WIP.tex`: current mathematical conclusions, uncompleted obligations and the next independent approach.
- `derivation_notes.txt`: implementation details and earlier failed attempts; timestamps and sessions are historical.

Observed status on 2026-10-25: shared chart 0 passed all finite-dual dimensions and perfect pairings. Shared chart 1 reached degree 3 and was interrupted during an expensive degree-4 search after about eight minutes. Disjoint chart 0 stopped during degree 3 because the search found no further admitted unit operation. Neither outcome proves nonregularity.

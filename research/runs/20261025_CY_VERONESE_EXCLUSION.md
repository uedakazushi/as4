# 2026-10-25 CY Veronese exclusion

`SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_veronese_exclusion.py`: PASS on its first formal run.

An exploratory Groebner basis for the rank-one Schur equations contained gamma^4. The proof replaces that computation with the necessary three-by-three congruence and the elementary Pluecker identity; an explicit ideal-membership expression for 3 gamma^2 is verified coefficientwise.

The zero-volume exclusion uses rank and actual square relations, with no finite Hilbert-function inference. Verifier84 and the proof cover all twelve parameters. Independent audit pending.

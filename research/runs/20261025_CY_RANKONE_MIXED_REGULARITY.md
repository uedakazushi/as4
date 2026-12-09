# 2026-10-25 CY wedge-rank-one regularity

`SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_rankone_mixed_regularity.py`: PASS.

All ten-parameter Ore diamonds, top identities and central-quadratic commutators pass. All boundary gauge transformations pass. Rational-unit elimination gives dimensions1,4,10,20,35,58 with matrix ranks6,20,45,82. The explicit zero-parameter boundary example has dual dimensions1,4,6,4,1,0 and flattening ranks4,6,4.

Exploratory generic rational-function RREF runs with nine or six parameters, and a four-parameter fraction-free run, were stopped because of intermediate-expression growth. They did not fail a mathematical assertion. An exact pivot strategy choosing rational units completed the full symbolic four-parameter calculation in seconds. The prior quotient routine is unchanged; the new restricted helper asserts a rational-unit pivot exists at every nonzero residual.

Independent audit pending. Orbit normal forms and the other two nonisotropic planes remain.

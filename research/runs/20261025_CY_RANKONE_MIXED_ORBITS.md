# 2026-10-25 CY rank-one mixed orbit completion

`SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_rankone_mixed_orbits.py`: PASS.

Support counts by cardinality:1,4,12,19,19,12,4,1. Every pair of weights has nonzero determinant of magnitude at most5. Full-support involution:(b,d,f,g,i)->(-g/f²,i/f³,f,-b f²,d f³). All Aut by the exact torus/swap stabilizer; the principal chart has Aut=Gm except on the two displayed fixed equations, where it is Gm×C2.

The previous finite Hilbert exploration for rank2 was stopped after degree8 (dimensions1,4,10,20,35,56,84,120,165) due to rational coefficient growth; the rank3 part of that run did not start. Earlier rank3 checks remain only through7. These are samples, not regularity proofs. In both dense rational rank2/rank3 samples, center dimensions in degrees2,3,4 were2,0,3. No general center or regularity theorem is inferred from those computations.

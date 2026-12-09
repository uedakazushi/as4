# 2026-10-25 explicit answer example for Question2.12

`SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_frobenius_nonkoszul_q212.py`: PASS on the first formal run.

Direct E relation ranks in degrees2,3,4,5:10,60,255,1024. All three complementary Frobenius pairing determinants:-1. Direct E! degree5 relation rank:966, quotient dimension58. Normalized bar differential ranks in internal degree5:0,56,568,966. Tor_4,5 dimension2.

The primary paper's Question2.12 was read on p11 of arXiv:2511.08390v1. Targeted priority search is recorded separately; no priority claim or external publication is made. Original classification work continues.

The final verifier also extracts two explicit bar-cycle representatives (102 and106 terms), checks that their boundaries vanish, and verifies independence modulo the image of d5 by exact elimination. They are stored in the certificate; the full rerun passes.

# Normal regular sequence / full Hilbert audit

Status: pending separate-reader audit. This file records self-checks, not an independent endorsement.

- All sixteen cubic identities use exact quotient-field arithmetic plus polynomial maximal-minor gcd certificates, so no exceptional fiber is discarded silently.
- Constant Gaussian pivots are units over Q(zeta8)[lambda]. Gcd one in the original cubic matrix proves saturation at every finite value; the second gcd is supported on the explicitly inverted polynomial.
- The all-degree lower bound follows from generic regularity by specialization of finite relation matrices in each arbitrary degree.
- Normality gives the exact Hilbert identity with nonnegative annihilator corrections. The finite quotient Hilbert series yields an upper bound equal to the lower bound, forcing every annihilator to vanish.
- Koszulity and finite global dimension are not inferred from the Hilbert series or normal regular sequence alone.

Validation: individual normality verifier and all forty formal verifiers PASS under SYMPY_GROUND_TYPES=python. Three PDFs rebuilt, theorem page68 visually checked.

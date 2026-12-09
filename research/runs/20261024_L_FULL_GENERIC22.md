# 2026-10-24: full L_t finite-exception reduction

Replaced generic-field Groebner coverage with explicit all-parameter minors and rank-five witnesses. Every full-chart target has (t²+1)(t²+i)(t³-1)=0: seven nonzero values.

The two surviving square branches and the already certified quartic branch exhaust the complement. The linked generator change Y -> Y+cX, S -> S-c(1+t+t²)Z is essential to remove q3 while preserving the full cubic pair.

Current exploratory next step: work/L_full_special_Q.py computes Q patches afresh at t=1,-i,i. At t=i the residual map has a one-dimensional kernel, which is retained by solving N b = Q z directly. work/L_full_special_B.py records all B coefficients for fixed normalized Q; these samples are not yet formal classifications.

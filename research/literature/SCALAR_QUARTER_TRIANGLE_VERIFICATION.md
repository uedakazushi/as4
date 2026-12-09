# Elimination replay restored after audit correction

[The corrected audit](../audits/SINGULAR-SLIMGB-20261028.md) identifies an output-reading error: the saved nine-weight result is a16-polynomial nonunit basis, consistent with the exact point. No backend contradiction was found. The six-weight verifier is registered again and checks all original generators, all ten targets, and the nonmembership control1. Independent mathematical audit remains pending.

# Exact six-weight triangle elimination

The verifier `code/verify_scalar_quarter_zero_commutator_six_weights_complete.py` requires **Singular 4.4.1** in addition to the pinned Python dependencies. It uses exact rational SlimGB, not floating-point solving. The local workspace binary is `/workspace/as4-cas/root/usr/bin/Singular`; elsewhere install Debian's singular-ui, singular-data and singular-modules packages, or select an existing binary with `AS4_SINGULAR`.

The Python verifier reconstructs the original global inverse-parameter ideal from the committed cyclic kernel, executes the displayed elimination with a600MB process limit and30-second timeout, rejects any Singular error even if the process exit code is zero, and independently verifies all12 candidate-to-Ore isomorphisms over the exact cyclotomic field. A missing CAS or timeout is a failure, not a skipped PASS.

This is a replayed exact Groebner computation, rather than a polynomial-multiplier proof certificate. Attempts to retain every ideal-membership multiplier hit the600MB process cap; this does not invalidate the smaller exact Groebner replay. Independent mathematical audit remains pending. All nonzero parameters are inverted by explicit variables, so exceptional values are not discarded by passing to a rational-function coefficient field.

No conclusion about seven or more repeated multidegrees or other base geometries is obtained here.

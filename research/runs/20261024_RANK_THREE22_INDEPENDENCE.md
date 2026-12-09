# 2026-10-24: independent cubic pairs in rank-three projections

A dependent pair can be normalized to A2=0. Rank equality transfers four zero columns to the lower block. Restoring all coefficients leaves only B1=h S³+r SZS, B2=k S³+s SZS. The SZS terms give a two-cycle, and their absence leaves projection rank at most one. Thus both pairs are independent in rank (3,3).

Corrected direct verifier and full 35-script suite PASS; all three PDFs rebuilt and the new proof visually checked. Exploratory finite-field scans of all Gr(2,4) points suggest p=0,+/-i for independent rank-three compatibility, but this is neither a characteristic-zero proof nor a complete finite-field regularity classification. Exact sample restoration is running separately.

An initial checker run failed because the explicit B list omitted its final zero, leaving u31 unsubstituted. The list was corrected to all sixteen entries and its length is now asserted. The mathematical four-dimensional kernel was unchanged. The earlier PASS wording was premature; the corrected direct run and full suite must be recorded separately.

The corrected full run completed successfully. The explicit p=i, c=(1,0,0,0,0,1,0,1) candidate has exact Hilbert dimensions through degree eight equal to the target, and a new finite apolar filtration was found in work/search_rank33_filtration.py. This positive construction is not yet in the formal claim ledger.

# Nondegenerate symmetric hyperplane exclusion

Proof: QUANTUM_SYMMETRIC33.tex. Claim: C-QUANTUM-SYMMETRIC33-EMPTY. The seven normalized charts cover all Gr(2,4). At01z0 the maximal minors force y=0,v=x; at01z1 they force x=y=0,v=-1. At03 they force y=-x²; x=0 and x!=0 are separate kernel computations. Charts02/12/13 have zero kernel;23 has a rank-one H kernel. Every remaining H has rank at most two.

Individual verifier PASS with SYMPY_GROUND_TYPES=python. Full existing46-script recheck and PDF rebuild in progress. Shared helper zero-pivot bug fixed, regression added, existing three dependent certificates rechecked successfully; no published mathematical conclusion changed. New result is proof_written, independent audit pending. Global classification remains incomplete.

Exploratory generic quantum work is not a theorem: z0x1 gives a unit Groebner ideal over Q(i)(p); denominator tracking in two generator orders leaves only p²+i in their shared artificial exception set beyond p(p²-1)(p²+1)(p²-i). This needs a formal identity certificate and treatment of the eighth roots. The z1 generic lex computation was stopped after about20 minutes; a grevlex/FGLM route now runs on the cached6x2 residual. Full specializations and other charts remain.

検証完了：既存46本の修正後full suite終了コード0、追加47番目も個別PASS。三PDF再構築、page78目視確認、make checkとgit diff --check PASS。

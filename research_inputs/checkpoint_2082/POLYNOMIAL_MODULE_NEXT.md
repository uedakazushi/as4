# Next method: polynomial gcd pivots, avoiding localized source fractions

OldD0eigenbasis(q=c²+t*d²,t=u+1),compact12basisfrom1943chi0: multiplyN by(t*(t+1)), known unit. CharacterweightsS=[2,1,2,1,1,0,2,1,1,1,1,0], E=[-,-,+,-,+,+,-,+,-,-,+,-]. Filter vi*Pf8 with Sweight11 andEcharacterproductfirst6=-1; targetsPvi² where freecoordSweight2 (indices3,4,6,7,10). Matrix865x447. The full sparse-binomial version is1737x885. Both need5necessaryzeros, no proof yet.

Keep all source matrix entries as fmpq_poly over QQ[u], not Laurent fractions.
Choose constant pivot entries first (Markowitz). Then eliminate a column using
a pivot equal to its polynomial gcd, constructing the gcd row by exact xgcd.
Other source column coefficients are divisible by that gcd, so polynomial
quotients eliminate without introducing rational functions. Preserve row module
by retaining the gcd row and transforming/removing original rows exactly.
Targets can be multiplied by known units u,u+1,u+2 to make division exact;
record those unit multipliers. If the gcd has an unknown nonunit factor h and
some target coefficient is not divisible by h, record an actual degree5-module
obstruction polynomial h, not an AS existence theorem. A higher-degree witness
or exceptional-fiber classification may still establish global necessity.

This is materially different from normalized unit field Gaussian elimination,
which produced large polynomial degrees and fractional coefficient growth.
Use bounded loops/progress messages and preserve partial states if needed.
Independent polynomial arithmetic/xgcd controls are available. No agents.

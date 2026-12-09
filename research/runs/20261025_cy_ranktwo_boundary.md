# CY rank-two discriminant boundaries

- Proof: `research/proofs/CY_RANKTWO_BOUNDARY.tex`.
- Exact verifier 88: `SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_ranktwo_boundary.py` PASS.
- Both discriminant divisors are excluded in full by an exponential quotient on a dense chart and closed rank conditions on the original polynomial relation matrices. This proves a necessary condition only.
- Project and diff checks PASS. Three PDFs rebuilt; paper 170 pages. Page 167 visually inspected. No new overfull line or undefined reference.
- Independent audit pending; novelty unsearched.

Exploration, not used as proof:

1. The rank-two degenerate chart with q2=c²+t a²+ab and q3=d²+a²+2yab+z b² was sampled over QQ. Dimensions through six are (1,4,10,20,35,57,90) at (u,v,w,t,y,z)=(1,2,3,4,5,6), but a further special point gives (1,4,10,20,35,60,108).
2. A six-parameter rational-function elimination reached degree four but grew too slowly at degree five; it was stopped. A polynomial column operation removes the degree-three nonunit pivot, but further elementary unit pivots do not complete degree four. These computational failures are not mathematical exclusions. The exponential-quotient argument supersedes both attempts.
3. Dense rank-two and rank-three rational coefficients (-1)^i(i+1), i=0,...,14, in the kernel bases of certificate83 have polynomial-ring Hilbert dimensions through degree12 over GF(1000003). This modular diagnostic does not prove characteristic-zero dimensions or AS regularity. Earlier exact rational computations reached degree8 for rank two and degree7 for rank three.
4. Both dense samples have two central quadrics, no central cubics, and three central quartics. These samples do not establish a generic center theorem or identify a Clifford/Sklyanin family.

Next: both discriminants nonzero; h8 and h14 may still vanish. The subchart h8=h14=0 may admit a double Ore/PBW presentation after changing c,d. Generic h8*h14!=0 is not justified by that subchart and needs a separate method. Keep all boundary values.

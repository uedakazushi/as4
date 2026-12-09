# T/P Koszul-filtration exploration

2026-10-26. T is now formally solved by verifier250. Its proof does not depend on these finite-field records. P is now formally solved by verifier251, including e=0/f=0 boundaries.

The initial coordinate-point and point-pair/triple span searches fail. Adding every rational line-module plane through the rational points succeeds for T overF3697 and P overF1181. These finite-field successes are discovery aids only, not characteristic-zero proofs. The T pattern lifts exactly overQQ(i)(lambda), with uniform minors covering every parameter except the two already-regular imaginary specializations and excluded0,-1,-2.

The T proof uses four planes in a colon cycle and all hyperplanes containing one of two fixed planes. A simultaneous induction on Tor degree and dimension of the generating subspace proves that an infinite Koszul filtration suffices. The two rank-two bilinear forms have constant nonzero2x2determinants. This eliminates the need to choose a finite hyperplane orbit separately at each parameter.

For P, the direct canonical-degree-two universal dual elimination stops at degree3 with no individually invertible remaining entry. This is a limitation of that elimination strategy, not an obstruction to regularity. A separate exact Hilbert calculation at lambda=-1/2 with r indeterminate gives1,4,10,20,35,56 through degree5; it does not prove Koszulity or regularity.

The P symbolic closure script verified the required four seed colon relations and opposite(A)=B, opposite(B)=A. It then failed an unnecessary larger closure that included opposite(C/D): a new plane has degree-two ideal dimension6. The final proof uses only hyperplanes containing A/B, so this failed extra closure is not needed. The partial exploration remains archived as such.

Verifier251 avoids large dual elimination by constructing the finite apolar algebra of the cyclic quartic first. Its2+2flattening has imageR and rank6, while cyclicity plus Sym(R)=U proves1+3conciseness uniformly. Four planes and two families of hyperplanes then give a Koszul filtration, forcing the finite algebra to be quadratic. Fixed minors have unit Gaussian norms over the five-factor localization lambda*(lambda+1)*(r-1)*a*d. This proves every allowed specialization, including lambda=-1/2 and e/f-zero boundaries. The exploration's finite-field minor selection was replaced by fixed symbolic minors in the formal verifier; no stored exploration data is an input to that proof.

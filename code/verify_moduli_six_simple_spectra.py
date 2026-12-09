"""Finite marked triples for the two four-simple spectra of true order six."""
from itertools import combinations
from math import gcd
from verify_moduli_finite_projective_spectra import support_counts

# Character exponents from FH1 with two independent highest-form scales.
fh = {
    (1,"1"):[(2,-1),(2,0),(1,1),(0,2)],
    (1,"-1"):[(-1,2),(2,0),(1,1),(0,2)],
    (1,"h2=-1"):[(1,1)],
    (-1,"-1"):[(2,-1),(-1,2),(2,0),(0,2)],
    (-1,"1"):[(2,0),(0,2)],
    (-1,"h4=-1"):[(1,1)],
}
eligible={}
for tag,chars in fh.items():
    fixed=[(p,q) for p,q in chars if (p-q)%3==0]
    determinants=[abs(p*s-q*r) for (p,q),(r,s) in combinations(fixed,2)]
    index=gcd(*determinants)
    if index:
        assert len(fixed)==2 and index==3
        eligible[tag]=fixed
assert set(eligible)=={(1,"1"),(1,"-1"),(-1,"-1")}
for eps,h in eligible:
    triple=0 if eps==1 else 3
    target=(0,2,3,4) if eps==1 else (0,1,3,5)
    assert len(list(support_counts((1,1,1,1),6,target)))==1
    for j in (1,2):
        g=(2*j%6,-2*j%6,0,0)
        nu=tuple((4*t+n)%6 for t,n in zip(g,(triple,)*3+(3-triple,)))
        assert tuple(sorted(nu))==target
        assert tuple((-2*n)%6 for n in nu)==g
print("PASS FH1 all fixed characters; six marked orbits, group lattice index 3.")

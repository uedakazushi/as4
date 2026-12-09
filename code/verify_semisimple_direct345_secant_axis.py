"""All closed fibers of the a=0 slice of the invertible RP1 secant pencil."""
from itertools import combinations
import sympy as sp

from verify_semisimple_direct345_mixed_rank_two_pencils import adjacent
from verify_semisimple_direct345_tangent_open import t, verify_frobenius, verify_filtration


def relations(k, a, c):
    eye = sp.eye(4)
    e, ep = eye[:,[0,3]], eye[:,[1,2]]
    h = sp.Matrix([[1,1],[k,k+1]])
    b = (k+1)*a
    f = sp.Matrix([[0,a,-a,1],[a,c,-1,b],[-a,-1,-c,-b],[1,b,-b,0]])
    even = f.col_join(adjacent(e,ep,h).T)
    odd = (e*sp.Matrix([[0,1],[-1,0]])).col_join(-ep*h.T)
    rel = sp.zeros(16,6)
    for i,word in enumerate([0,1,4,5,10,11,14,15]):
        rel[word,:4] = even[i,:]
    for i,word in enumerate([2,3,6,7,8,12,9,13]):
        rel[word,4:] = odd[i,:]
    return rel.applyfunc(sp.cancel)


def verify_coordinate_ranks():
    k,a,c = sp.symbols("k a c")
    rel = relations(k,a,c)
    pairs = list(combinations(range(4),2))
    even_words = [0,1,4,5,10,11,14,15]
    even = rel[even_words,:4]
    u = (k+1)*a*a
    predicted = [-(2*u+k)/(k+1), u-c, k*u, (k+1)*u, k*(k+1)*(u+c), -k*(k+1)]
    equation = c*c-(2*k+1)*(2*a*a-1/(k+1))
    for (i,j),det in zip(pairs,predicted):
        block = even[[2*i,2*i+1,2*j,2*j+1],:]
        assert sp.cancel(sp.rem(block.det()-det,equation,c)) == 0
        odd = rel[[4*l+m for l in (i,j) for m in range(4) if (l<2)!=(m<2)],4:]
        minors = [odd[list(rows),:].det() for rows in combinations(range(4),2)]
        assert sp.rem(k*(k+1),sp.gcd_list(minors),k)==0
    print("PASS secant coordinate-plane determinants on RP1")


def verify():
    k = -(t*t+1)/(t*t+2)
    rel = relations(k,0,t)
    excluded = (t*t+1)*(t*t+2)
    verify_frobenius(rel,[10,11,14,15,2,7],excluded)
    letters = dict(zip("xyzw", sp.eye(4).tolist()))
    trace = [
        ("x","","w"), ("w","","y"), ("y","","z"), ("z","","x"),
        ("x w","x","y z"), ("y z","y","x w"),
        ("x y z","y z","y z w"), ("y z w","y z","x y w"),
        ("x y w","x w","x z w"), ("x z w","x w","x y z"),
        ("full","x y z","full"),
    ]
    verify_filtration(letters,trace,(rel*(t*t+2)).applyfunc(sp.cancel),excluded)
    print("PASS secant a=0: Frobenius and Koszul filtration for every k*(k+1) != 0")


if __name__ == "__main__":
    verify_coordinate_ranks()
    verify()

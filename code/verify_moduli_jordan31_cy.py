"""Principal (3,1) invariants of CY four-tensors, rank-six charts and tangents."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks

WORDS = list(product(range(4), repeat=4))
WEIGHT = (1,0,-1,0)
a,b,c,d,e,f = sp.symbols("a b c d e f")
g,h,i,j,k,l = sp.symbols("g h i j k l")
m,n = sp.symbols("m n")
COEFFICIENTS = [(a,b,c,d,e,f),(g,h,i,j,k,l),(m,n)]


def invariant_basis():
    def orbit(w):
        terms = tuple(dict.fromkeys(w[i:]+w[:i] for i in range(4)))
        return {x:(-1)**i for i,x in enumerate(terms)} if len(terms)%2 == 0 else {}

    orbits = [orbit(w) for w in WORDS if orbit(w) and w == min(orbit(w))]
    blocks = []
    for weight in range(-4,5):
        selected = [o for o in orbits if sum(WEIGHT[x] for x in min(o)) == weight]
        source = sp.Matrix(256,len(selected),lambda i,j:selected[j].get(WORDS[i],0))
        deriv = sp.zeros(256,len(selected))
        for j,o in enumerate(selected):
            for word, coeff in o.items():
                for pos,x in enumerate(word):
                    if x in (1,2):
                        new = word[:pos]+(x-1,)+word[pos+1:]
                        deriv[WORDS.index(new),j] += coeff
        kernel = deriv.nullspace()
        if kernel:
            blocks.append(source*sp.Matrix.hstack(*kernel))
    assert [B.cols for B in blocks] == [4,6,6,2]
    return blocks


def top_rank(basis):
    A,B,C,D = sp.symbols("A B C D")
    M = (basis*sp.Matrix([A,B,C,D])).reshape(16,16)
    unit = sp.eye(16)
    def v(x,y):
        return unit[:,4*x+y]
    trivial = sp.Matrix.hstack(v(3,3),v(0,2)+v(2,0)-v(1,1))
    plus = sp.Matrix.hstack(v(3,0),v(0,3),v(0,1)-v(1,0))
    minus = sp.Matrix.hstack(v(3,2),v(2,3),v(1,2)-v(2,1))
    assert trivial.T*M*trivial == sp.Matrix([[0,-3*C],[-3*C,-6*A]])
    assert plus.T*M*minus == sp.Matrix([[D,C,2*B],[C,-D,-2*B],[2*B,-2*B,-2*A]])
    assert M[0,10] == A


def verify_chart(blocks, top_parameter):
    top = (blocks[0]*sp.Matrix([0,1,0,top_parameter])).reshape(16,16)
    tensor = top.copy()
    for block, coeff in zip(blocks[1:],COEFFICIENTS):
        tensor += (block*sp.Matrix(coeff)).reshape(16,16)
    unit = sp.eye(16)
    exterior = sp.Matrix.hstack(*[unit[:,4*i+j]-unit[:,4*j+i]
                                  for i in range(4) for j in range(i+1,4)])
    symmetric = sp.Matrix.hstack(*exterior.T.nullspace())
    initial = exterior.T*top*exterior
    assert initial.det() == -4096
    leading = exterior.T*tensor*exterior
    change = sp.eye(6)-initial.inv()*leading
    assert (change**5).is_zero_matrix
    inverse = sum((change**j for j in range(5)),sp.zeros(6))*initial.inv()
    cross = exterior.T*tensor*symmetric
    schur = (symmetric.T*tensor*symmetric-cross.T*inverse*cross).applyfunc(sp.expand)
    def normalized(equations):
        return set(sp.monic(x) for e0 in equations if (x:=sp.expand(e0)) != 0)
    equations = normalized(schur)
    if top_parameter:
        substitutions = {a:0,d:-c/2,e:0,g:0,i:0,j:-(4*b**2-c**2+8*h)/4,k:0,m:0}
        residual = []
    else:
        substitutions = {k:a*e/2+b*b-c*c/4+2*h,i:-a*f/2-b*e-c*e/2,
                         g:-a*b-a*c/4,d:-c/2}
        H = 4*b*b-c*c+8*h
        residual = [a*b, a*f+2*c*e,
                    2*a*(b*e+c*e+l)+(b+c)*H-4*e*j,
                    a**3*f+4*a*a*b*e+2*a*a*c*e+3*a*b*(2*b+c)**2
                    +8*a*e*j-16*a*n + 4*H*j-16*(2*b+c)*m]
    # Linear eliminations with nonzero constant pivots prove equality of the ideals.
    pending = set(substitutions)
    solved = {}
    while pending:
        for var in sorted(pending,key=str):
            pivot = next((q for q in sorted(equations,key=str)
                          if q.diff(var) != 0 and not q.diff(var).free_symbols),None)
            if pivot is not None:
                break
        else:
            raise AssertionError("missing invertible linear pivot")
        value = sp.expand(var-pivot/pivot.diff(var))
        solved[var] = value
        pending.remove(var)
        equations = normalized([q.subs(var,value) for q in equations])
    free = [x for row in COEFFICIENTS for x in row if x not in solved]
    reference = sp.groebner(residual, *free, domain=sp.QQ, order="grevlex")
    assert sp.groebner(list(equations), *free, domain=sp.QQ, order="grevlex") == reference
    lifted = {}
    for var in reversed(solved):
        lifted[var] = sp.expand(solved[var].subs(lifted, simultaneous=True))
        assert reference.reduce(lifted[var]-substitutions[var])[1] == 0
    if top_parameter:
        jordan = sp.zeros(4)
        jordan[0,1] = jordan[1,2] = 1
        base = top*exterior
        twist = sp.kronecker_product(sp.eye(4),(-jordan/4).exp())*base
        assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.QQ)) == (44,42)
    return tensor


if __name__ == "__main__":
    blocks = invariant_basis()
    top_rank(blocks[0])
    verify_chart(blocks,0)
    verify_chart(blocks,1)
    print("PASS: 18 CY invariants, both complete (3,1) Schur charts and the exact 18-dimensional tangent.")

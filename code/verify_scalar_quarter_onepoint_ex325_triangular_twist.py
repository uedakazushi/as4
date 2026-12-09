"""Nontrivial permutations of the triangular base scheme cannot be endpoint twists."""
from itertools import combinations, product
from sympy import I, Integer, Matrix, cancel, factor, gcd, symbols


def necklaces(permutation):
    seen = set()
    out = []
    for w in product(range(3),repeat=3):
        if w in seen:
            continue
        orbit = []
        while w not in seen:
            orbit.append(w)
            seen.add(w)
            x,y,z = w
            w = permutation[z],x,y
        if all(x!=y and y!=z for x,y,z in orbit):
            out.append(orbit)
    return out


def rank_obstruction(permutation,scales,amplitudes):
    g = {}
    for orbit,amplitude in zip(necklaces(permutation),amplitudes):
        v = Integer(amplitude) if isinstance(amplitude,int) else amplitude
        for w in orbit:
            g[w] = cancel(v)
            v = v/scales[w[2]]
    expr = Integer(0)
    for m in range(3):
        n = permutation[m]
        matrix = Matrix([[g.get((j,x,m),0)+I*scales[m]*g.get((j,n,x),0)
                          for x in range(3)] for j in range(3)])
        for r,c in product(combinations(range(3),2),repeat=2):
            num = cancel(matrix.extract(r,c).det()).as_numer_denom()[0]
            expr = gcd(expr,num,extension=I)
    return factor(expr)


def main():
    l,v = symbols('l v',nonzero=True)
    c3,c2 = (1,2,0),(1,0,2)
    assert [len(o) for o in necklaces(c3)]==[9]
    assert [len(o) for o in necklaces(c2)]==[2,6]
    assert rank_obstruction(c3,(1,1,l),(1,))==1
    for sign in (1,-1):
        assert rank_obstruction(c2,(1,l,sign/l),(0,1)) in (1,l)
        q = rank_obstruction(c2,(1,1,sign),(v,1))
        assert q != 0 and not q.free_symbols
    print('PASS. Neither a three-cycle nor a transposition of the triangular base points gives a one-point lift.')


if __name__=='__main__':
    main()

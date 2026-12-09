"""Order-three markings of reversal-even minus-identity bases with 1, 3, 4 commutators."""
from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks


def pair(i, j, sign=1):
    q = sp.zeros(4)
    q[i, j], q[j, i] = 1, sign
    return q.reshape(16, 1)


def families(a, b):
    c = lambda i, j: pair(i, j, -1)
    const = [pair(0,1), pair(0,2)+pair(1,1),
             a*pair(0,0)+b*pair(3,3)+pair(1,2)+pair(0,3),
             pair(1,3)+pair(2,2), pair(2,3), c(0,3)]
    klein = [-pair(0,0)+pair(1,3), -pair(0,2)+pair(3,3),
             a*pair(1,1)+pair(1,2)+b*pair(2,2),
             c(0,1), c(2,3), c(0,3)-c(1,2)]
    return (const,(0,1,2,0)), (klein,(1,0,0,2))


def singular_center():
    words = list(combinations_with_replacement((0,1,3),4))
    words += [(1,)*(4-j)+(2,)*j for j in range(1,5)] + [(2,2,3,3)]
    symbols = {w: sp.Symbol('t'+''.join(map(str,w))) for w in words}
    pairs = [(2,2),(2,1),(0,0),(0,1),(0,3),(1,1),(1,3),(3,3)]
    seen = set()
    for weights in product(range(3),repeat=4):
        if len(set(weights))!=3 or (weights[2]+weights[3])%3:
            continue
        if weights > tuple((-i)%3 for i in weights):
            continue
        seen.add(weights)
        kept = {w:v for w,v in symbols.items() if sum(weights[i] for i in w)%3==0}
        gram = sp.Matrix(8,8,lambda i,j:kept.get(tuple(sorted(pairs[i]+pairs[j])),0))
        ix = [[i for i,w in enumerate(pairs) if sum(weights[j] for j in w)%3==k] for k in range(3)]
        if weights==(0,0,1,2):
            assert {2,3,5} <= set(ix[0])
        elif weights==(0,1,1,2):
            assert not any(gram[:,1])
        elif weights==(0,1,2,1):
            assert {1,2} <= set(ix[0]) and gram[1,2]==0
        elif weights==(1,0,1,2):
            assert ix[1]==[1,3,7] and ix[2]==[0,2,6]
            assert gram[1,2]==gram[1,6]==0
        elif weights==(1,0,2,1):
            assert ix[1]==[0,3,6] and ix[2]==[1,2,4,7]
            assert gram[0,2]==gram[0,4]==0
        else:
            assert weights==(1,2,0,0)
            assert {0,3} <= set(ix[0]) and gram[0,3]==0
    assert len(seen)==6


def two_lines():
    a,b,c,d,e,f,g = sp.symbols('A B C D E F G')
    gram = sp.Matrix([[a,b,c],[b,d,0],[c,0,e]])
    valid = gram.det()*(c*g-e**2)*(sp.Matrix([d,f,0]).T*gram.adjugate()*sp.Matrix([e,0,g]))[0]
    for x,y,z,h in product(range(3),repeat=4):
        if len({x,y,z,h})!=3 or (2*h-x-z)%3:
            continue
        weights = [4*x,3*x+y,3*x+z,2*(x+y),2*(x+z),x+3*y,x+3*z]
        assert valid.subs({v:0 for v,w in zip((a,b,c,d,e,f,g),weights) if w%3}).expand()==0


def main():
    singular_center()
    two_lines()
    for cols, weights in families(2,3):
        relation = sp.Matrix.hstack(*cols)
        for zeta in (35,61):
            assert zeta!=1 and zeta**3%97==1
            twist = sp.Matrix(16,6,lambda i,j:relation[i,j]*pow(zeta,weights[i%4],97))
            assert theta_ranks(DomainMatrix.from_Matrix(twist).convert_to(sp.GF(97)))==(44,44)
    print('PASS singular-center six cases, two-line character exclusion, four rank pairs (44,44).')


if __name__=='__main__':
    main()

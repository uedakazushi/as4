"""Finite AS decision for rational points of the transverse uncoupled graph family."""
import argparse
from functools import lru_cache

import sympy as sp
from verify_scalar_minus_one_odd_star_graph_uncoupled_core import P,Q,a,b,h,basis,rules
from verify_scalar_minus_ternary_secant_square_regular import (
    ALPHABET,cyclic_top_check,koszul_spaces,differential_rank,
)

old_to_new=dict(zip(ALPHABET,'pquv'))
encode=str.maketrans('pquv',ALPHABET)


@lru_cache(None)
def algebra_basis(degree):
    return [(i,j,w) for i in range(degree//2+1) for j in range(degree//2-i+1)
            for w in basis(degree-2*i-2*j)]


def action(values):
    table={}
    for left,row in rules.items():
        terms=[]
        for w,value in row.items():
            for (i,j),coefficient in sp.Poly(sp.sympify(value).subs(values),P,Q).terms():
                if coefficient:
                    terms.append((i,j,w,coefficient))
        table[left]=terms

    @lru_cache(None)
    def normal(w):
        for left,terms in table.items():
            k=w.find(left)
            if k<0:
                continue
            prefix=w[:k]
            swap=(prefix.count('u')+prefix.count('v'))%2
            out={}
            for i,j,v,c in terms:
                ii,jj=(j,i) if swap else (i,j)
                for (l,m,s),d in normal(prefix+v+w[k+len(left):]).items():
                    dest=(ii+l,jj+m,s)
                    out[dest]=out.get(dest,0)+c*d
            return {s:v for s,v in out.items() if v}
        return {(0,0,w):1}

    @lru_cache(None)
    def act(letter,term):
        i,j,w=term
        letter=old_to_new[letter]
        if letter in 'uv':
            i,j=j,i
        return {(i+l,j+m,v):c for (l,m,v),c in normal(letter+w).items()}
    return act


def regular(n,o,g):
    n,o,g=map(sp.Rational,(n,o,g))
    if n*n-o*o!=1 or not g or g==o:
        return False
    values={a:(-o-g)/4,b:(-o+g)/4,h:-n/2}
    rows=[{'qp':1,'pq':-1},{'uq':1,'pu':-1},{'qv':1,'vp':-1},
          {'vv':1,'uu':1,'pp':-values[h],'qq':-values[h]},
          {'uv':1,'pp':-values[a],'qq':-values[b]},
          {'vu':1,'pp':-values[b],'qq':-values[a]}]
    spaces,diffs=koszul_spaces([{w.translate(encode):v for w,v in rel.items() if v} for rel in rows])
    try:
        cyclic_top_check(spaces)
    except AssertionError:
        return False
    act=action(values)
    coefficients=list(values.values())+[c for row in diffs for terms in row for _,_,c in terms]
    prime=101
    while any(sp.denom(c)%prime==0 for c in coefficients):
        prime=int(sp.nextprime(prime))
    for degree in range(1,13):
        sizes=[len(spaces[i])*len(algebra_basis(degree-i)) for i in range(5)]
        for modulus in (prime,None):
            ranks=[0]+[differential_rank(diffs[i],act,i,degree,modulus,algebra_basis)
                       for i in range(1,5)]+[0]
            if all(ranks[i]+ranks[i+1]==size for i,size in enumerate(sizes)):
                break
        else:
            return False
    return True


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parameters',nargs=3,metavar=('n','o','g'),type=sp.Rational)
    args=parser.parse_args()
    if args.parameters:
        print('REGULAR IN THIS STRATUM' if regular(*args.parameters) else 'EXCLUDED FROM THIS STRATUM')
    else:
        assert regular(1,0,1)
        print('PASS uncoupled graph cyclic top and exact Koszul ranks through 12 at (1,0,1)')

#!/usr/bin/env python3
"""Exact coefficient verification of the cyclic odd-tensor recognition lemma.

The proof in the manuscript uses the perfect E2 pairing and c(R)=0.
This script verifies the universal tensor identity, not AS regularity.
Only Python standard-library rational arithmetic is needed.
"""
from fractions import Fraction as Q
from itertools import permutations, product
import json


WORDS = tuple(product(range(4), repeat=4))


def epsilon(word):
    if len(set(word)) != 4:
        return 0
    return (-1) ** sum(word[i] > word[j] for i in range(4) for j in range(i+1,4))


def odd_tensor(N):
    result = {}
    for word in WORDS:
        result[word] = Q(3,4) * sum(
            (-1)**position * N[a][word[position]]
            * epsilon(word[:position] + (a,) + word[position+1:])
            for position in range(4) for a in range(4))
    return result


def operator_of(phi):
    return [[Q(1,6)*sum(epsilon((a,i,j,k))*phi[b,i,j,k]
                       for i,j,k in product(range(4),repeat=3))
             for b in range(4)] for a in range(4)]


def main():
    # A basis of sl(4), and thus an all-coefficient linear verification.
    basis=[]
    for a,b in product(range(4),repeat=2):
        if a != b:
            N=[[Q(0) for _ in range(4)] for _ in range(4)]
            N[a][b]=Q(1)
            basis.append(N)
    for a in range(3):
        N=[[Q(0) for _ in range(4)] for _ in range(4)]
        N[a][a]=Q(1); N[3][3]=Q(-1)
        basis.append(N)
    for N in basis:
        phi=odd_tensor(N)
        assert operator_of(phi)==N
        for w in WORDS:
            assert phi[w]==phi[w[-1:]+w[:-1]]
            assert phi[w]==-phi[w[::-1]]
    necklaces={min(w[i:]+w[:i] for i in range(4)) for w in WORDS}
    dihedral={min(*(w[i:]+w[:i] for i in range(4)),
                   *(w[::-1][i:]+w[::-1][:i] for i in range(4)))
              for w in WORDS}
    assert (len(necklaces),len(dihedral))==(70,55)
    N=[[Q(0) for _ in range(4)] for _ in range(4)]
    N[0][0]=Q(1)
    for a in range(1,4): N[a][a]=Q(-1,3)
    phi=odd_tensor(N)
    for w in WORDS:
        if w.count(0)==1:
            at=w.index(0)
            horizontal=w[at+1:]+w[:at]
            expected=epsilon((0,)+horizontal)
        else:
            expected=0
        assert phi[w]==expected
    for a,b,c in product(range(4),repeat=3):
        assert phi[0,a,b,c]==phi[a,0,b,c]
    # Every reflection-even cyclic basis tensor pairs [z,a] with Sym^2 to zero.
    for representative in dihedral:
        orbit={representative[i:]+representative[:i] for i in range(4)}
        reverse=representative[::-1]
        orbit|={reverse[i:]+reverse[:i] for i in range(4)}
        for a,b,c in product(range(4),repeat=3):
            assert (int((0,a,b,c) in orbit)+int((0,a,c,b) in orbit)
                    -int((a,0,b,c) in orbit)-int((a,0,c,b) in orbit))==0
    print(json.dumps({'status':'PASS','field':'Q',
        'cyclic_dimension':70,'reversal_even_dimension':55,'reversal_odd_dimension':15,
        'sl4_basis_elements_verified':len(basis),'tensor_coefficients_per_basis':256,
        'odd_inverse_factor':'3/4','semisimple_13_center_pairing_identity':True,
        'scope':'Universal coefficient identities; centrality follows from c(R)=0 and perfect E2 pairing. No AS claim.'},indent=2))


if __name__=='__main__':
    main()

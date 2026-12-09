"""All ordinary Ore extensions of the isolated Iyudu-Shkarin bases T12 through T15."""
from argparse import ArgumentParser
from itertools import product

import sympy as sp
from verify_moduli_nil22_retwists import theta_ranks


def word(i,j):
    return sp.eye(16)[:,4*i+j]


def ore(q, mark, s):
    cross = [word(3,j)-sum((s*mark[i,j]*word(i,3) for i in range(3)),sp.zeros(16,1))
             for j in range(3)]
    return sp.Matrix.hstack(*q,*cross)


def four_rows(rho, ratio):
    q = [word(0,0)+word(1,1), word(0,1)-word(1,0)+word(2,2),
         word(2,1)+rho*word(1,2)]
    return q, sp.diag(1,ratio**2,ratio)


def three_rows(root, j):
    q = [word(1,0)+root*word(2,1)+root**2*word(2,0),
         word(0,1)+word(2,1)+root**2*word(0,2),
         word(1,0)+word(1,2)+root*word(0,2)]
    theta = sp.Matrix([[0,0,root],[1,0,0],[0,1,0]])
    assert theta**3 == root*sp.eye(3)
    return q, theta**j


def check(q,mark,field):
    # Build the relation insertions in the common x,y,z,t order. Verify that
    # the mark is a genuine automorphism of the base before extending it.
    q3 = sp.Matrix.hstack(*q)[[4*i+j for i,j in product(range(3),repeat=2)],:].to_DM().convert_to(field)
    matrix = sp.kronecker_product(mark,mark).to_DM().convert_to(field)
    assert q3.hstack(matrix*q3).rank()==3
    assert theta_ranks(ore(q,mark,2).to_DM().convert_to(field))==(44,45)


def main(exact):
    F=sp.GF(97)
    for rho in (22,75):
        assert rho**2%97==96
        for ratio in (1,-1,22,75):
            check(*four_rows(rho,ratio),F)
    for root in (35,61):
        assert (root**2+root+1)%97==0
        for j in range(3):
            check(*three_rows(root,j),F)
    if exact:
        # Galois conjugation gives the omitted sign/root conjugates.
        for ratio in (1,-1,sp.I,-sp.I):
            check(*four_rows(sp.I,ratio),sp.QQ_I)
        root=(-1+sp.sqrt(-3))/2
        for j in range(3):
            check(*three_rows(root,j),sp.QQ.algebraic_field(root))
    print("PASS: 8 fourth-root and 6 cubic markings, full relation preservation, all full tangents 15")


if __name__ == "__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--exact",action="store_true",help="also check the characteristic-zero tangents")
    main(parser.parse_args().exact)

"""Verify the rank-three mixed map and its two possible four-variable top tensors."""
from itertools import combinations, product

import sympy as sp
from sympy.utilities.iterables import partitions

from verify_scalar_minus_four_commutators import PAIRS, WORDS, mixed_tensor


def parts(degree):
    return [tuple(s for s,count in p.items() for _ in range(count)) for p in partitions(degree)]


def jordan_types():
    allowed = []
    for multiplicities in parts(4):
        for shapes in product(*(parts(n) for n in multiplicities)):
            blocks = [sp.Matrix.jordan_block(n,eigen) for eigen,shape in enumerate(shapes) for n in shape]
            matrix = sp.diag(*blocks)
            columns = []
            for i,j in PAIRS:
                v = sp.zeros(4)
                v[i,j],v[j,i] = 1,-1
                image = matrix*v-v*matrix.T
                columns.append(image.reshape(16,1))
            rank = sp.Matrix.hstack(*columns).rank()
            kernel = sum(min(i,j) for shape in shapes for i,j in combinations(shape,2))
            assert rank+kernel==6
            if rank==3:
                allowed.append(sorted([sorted(shape) for shape in shapes]))
    assert sorted(allowed)==sorted([[[1],[1,1,1]],[[1,1,2]]])


def blocks():
    std = [sp.eye(4)[:,i] for i in range(4)]
    v = std[0]
    for u,w in product(std,repeat=2):
        q,p = v*u.T+u*v.T,v*w.T+w*v.T
        b,c = v*u.T-u*v.T,v*w.T-w*v.T
        for i,j,k,l in WORDS:
            value = q[i,l]*p[j,k]+p[i,l]*q[j,k]-q[i,k]*p[j,l]-p[i,k]*q[j,l]
            assert value==b[i,j]*c[k,l]+c[i,j]*b[k,l]
    for place in (0,1):
        tensor = mixed_tensor(v*std[place].T)
        flattened = sp.Matrix(16,16,lambda i,j:tensor[(i//4,i%4,j//4,j%4)])
        assert flattened.rank()==6
        first = sp.Matrix(4,64,lambda i,j:tensor[(i,j//16,(j//4)%4,j%4)])
        assert first.rank()==(4 if place==0 else 3)
        if place==0:
            targets = [v*u.T+u*v.T for u in std[1:]]+[u*w.T-w*u.T for u,w in combinations(std[1:],2)]
            assert flattened.row_join(sp.Matrix.hstack(*(q.reshape(16,1) for q in targets))).rank()==6


if __name__=="__main__":
    jordan_types()
    blocks()
    print("PASS scalar minus three commutators: every nonzero mixed top is the quantum star")

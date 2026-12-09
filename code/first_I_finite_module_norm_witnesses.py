"""Actual finite block multiplication determinants for indexed matrix norms."""
from flint import nmod_mat


def witness(ff,M):
    r=len(M);assert 1<=r<=5 and all(len(row)==r for row in M);cache=getattr(ff,'operator_cache',None)
    if cache is None:ff.operator_cache={};cache=ff.operator_cache
    def operator(c):
        if c not in cache:
            columns=[ff.mul(c,tuple(int(i==j)for i in range(8)))for j in range(8)];cache[c]=list(map(list,zip(*columns)))
        return cache[c]
    A=[[0]*(8*r)for _ in range(8*r)]
    for i in range(r):
        for j in range(r):
            B=operator(M[i][j])
            for a in range(8):
                for b in range(8):A[8*i+a][8*j+b]=B[a][b]
    d=int(nmod_mat(A,ff.p).det());return{'p':ff.p,'h':ff.h,'t':ff.t,'i':ff.imag,'module_rank':8*r,'actual_block_multiplication_matrix':A,'determinant':d}

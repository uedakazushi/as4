import sympy as s,sys,json
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import S,K,cyclic,INDEX,WORDS
B=S+[s.I*v for v in K];ij=list(combinations(range(16),2));W=s.Matrix.hstack(*[s.kronecker_product(B[j],B[k])-s.kronecker_product(B[k],B[j])for j,k in ij]);M=s.Matrix.hstack(*[cyclic(W[:,j],s.I)for j in range(120)]);perm=[INDEX[(w[::-1])[1:]+(w[::-1])[:1]]for w in WORDS];bar=M.applyfunc(lambda e:e.xreplace({s.I:-s.I}));assert(bar-s.I*M[perm,:]).applyfunc(s.expand)==s.zeros(256,120);R=((M+bar)/2).applyfunc(s.expand);assert(M-R+s.I*R[perm,:])==s.zeros(256,120);assert all(not v.has(s.I)for v in R)
rankW=len(DomainMatrix.from_Matrix(W).convert_to(s.QQ_I).rref()[1]);rankR=len(DomainMatrix.from_Matrix(R).convert_to(s.QQ).rref()[1]);assert rankW==120 and rankR==60;print('UNIVERSAL_REAL_CYCLIC_CONSTRAINTS_PASS',rankW,rankR)

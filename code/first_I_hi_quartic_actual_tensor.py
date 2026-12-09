#!/usr/bin/env python3
"""Original hi quartic tensor prefix for a different nil-parent rank method.

600s/2GiB total,coordinate degree100/40000bits,scalar norms1600/250000bits,
one million quartic products.At most128 modular embeddings select pivots.
No AS conclusion is made by this geometry discovery alone.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat,nmod_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from first_I_hi_quartic_coefficient_algebra import QuarticAlgebra,decode_basis
from first_I_hi_native_quotient import encode_field


def construct():
    signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();Tvar=sp.Symbol('T');B=GaussianMultivariateFunctionField(Tvar)
    parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');F=QuarticAlgebra(B,decode_basis(B,parent['generic_native_Groebner_basis']));T=F(B(Tvar));ii=F(B(sp.I));pp,ps,pu=linear_frame(B)
    C0,W0,R0=tensor(B,pp);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(pp,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(pp,pu)])
    field_matrix=lambda A,D,E:[[F(a)+F(b-a)*F.s+F(c-a)*F.u for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)]
    WP=field_matrix(W0,Ws,Wu);RP=field_matrix(R0,Rs,Ru)
    # Use the opposite hand,to match the retained37-adic h=i seed.
    R=[[row[4*j+i]for i in range(4)for j in range(4)]for row in RP];W=[[F.zero for _ in range(16)]for _ in range(16)]
    for word in itertools.product(range(4),repeat=4):rev=word[::-1];W[4*word[0]+word[1]][4*word[2]+word[3]]=-WP[4*rev[0]+rev[1]][4*rev[2]+rev[3]]
    return B,F,T,ii,W,R

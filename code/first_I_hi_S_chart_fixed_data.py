"""Fresh original S=1 tensor and decoded proved/discovered cycle data."""
import itertools
import sympy as sp
from first_I_hi_quartic_coefficient_algebra import QuarticAlgebra,Element,decode_basis,decode_field
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction


def load(r):
    tv=sp.Symbol('T');B=GaussianMultivariateFunctionField(tv);F=QuarticAlgebra(B,decode_basis(B,r['new_S_chart_order']['generic_native_Groebner_basis']));T=F(B(tv));p,ps,pu=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)]);matrix=lambda A,D,E:[[F(b-a)+F(c-a)*F.s+F(a)*F.u for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)];WP=matrix(W0,Ws,Wu);RP=matrix(R0,Rs,Ru);R=[[row[4*j+i]for i in range(4)for j in range(4)]for row in RP];W=[[F.zero for _ in range(16)]for _ in range(16)]
    for word in itertools.product(range(4),repeat=4):rev=word[::-1];W[4*word[0]+word[1]][4*word[2]+word[3]]=-WP[4*rev[0]+rev[1]][4*rev[2]+rev[3]]
    Q=NativeQuadraticFunctionField(F,T*(T-4));dec=lambda c:NativeQuadraticFraction(Q,Element(F,[decode_field(B,x)for x in c[0]]),Element(F,[decode_field(B,x)for x in c[1]]));vec=lambda v:[dec(c)for c in v];pairing=r['new_S_chart_pairings'];pr=pairing['plane_cycle']['records'];z,o=Q.zero,Q.one;up=[z,o,(-Q(T)+Q.generator)/2,z];um=[z,o,(-Q(T)-Q.generator)/2,z];eu,au=vec(pr[0]['canonical_plane_generator']),vec(pr[0]['second_plane_generator']);em,am=vec(pr[1]['canonical_plane_generator']),vec(pr[1]['second_plane_generator']);planes={'P+':[up,eu],'P-':[um,em],'Q+':[up,au],'Q-':[um,am]};qs={'P+':vec(pairing['plus_q']),'P-':vec(pairing['minus_q'])};return B,F,Q,[[Q(c)for c in row]for row in R],W,planes,qs,pairing

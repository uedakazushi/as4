"""Scalar Pfaffian inverse giving six relations with fixed symmetric image.

Discovery only. The full quartic P inverse is used on the declared LMH-unit
locus. Scalar formulas1600/250000bits; every returned relation coordinate
passes the original both-variable100/40000bits gate.120s stages/600s/2GiB.
"""
import functools,json,signal,time
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_quartic_tensor import construct
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,h,u,n,t,Y,v,C,R,W,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[lift(c)for c in E.q]);convert=lambda c:Element(G,[lift(x)for x in c.values]);CC=[[convert(c)for c in row[:6]]for row in C[:6]];RR=[[convert(c)for c in row]for row in R];zero,one=G.zero,G.one
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*CC[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));pv,scale=primitive(dict(enumerate(P.values)),K);PP=Element(G,[pv[j]for j in range(4)]);print('RATIONAL_NIL_SCALAR_PF_PRIMITIVE','scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);stage();Pi=G.inverse(PP)/scale;assert P*Pi==one;print('RATIONAL_NIL_SCALAR_PF_INVERSE','scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);stage();inv=[[zero]*6 for _ in range(6)]
    for i in range(6):
        for j in range(i+1,6):inv[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]))*Pi;inv[j][i]=-inv[i][j]
    assert all(sum((CC[i][k]*inv[k][j]for k in range(6)),zero)==int(i==j)*one for i in range(6)for j in range(6));print('RATIONAL_NIL_ACTUAL_SKEW6_INVERSE_EXACT','scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);stage();out=[[-sum((inv[i][j]*RR[j][word]for j in range(6)),zero)for word in range(16)]for i in range(6)]
    def returned(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
    RC=[[Element(E,[returned(c)for c in x.values])for x in row]for row in out];U=[[E.zero]*16 for _ in range(6)];specs=[[(1,E.one/2),(4,E.one/2)],[(3,E.one/2),(12,E.one/2)],[(7,E.one/2),(13,E.one/2),(0,-E.one)],[(11,E.one/2),(14,E.one/2)],[(15,E.one),(2,-E.one/2),(8,-E.one/2)],[(5,E.one),(10,E.one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for i,row in enumerate(specs):
        for j,c in row:U[i][j]=c
    assert all(RC[i][4*a+b]+RC[i][4*b+a]==2*U[i][4*a+b]for i in range(6)for a in range(4)for b in range(4));enc=lambda c:[encode(x)for x in c.values]
    report={'status':'EXACT_TWO_PARAMETER_RATIONAL_NIL_CANONICAL_SIX_RELATIONS_SYMMETRIC_PROJECTION_FIXED_NO_AS_CLAIM','source':source,'formula':'Rcanonical=-C0^-1 times FCfirst6columns;C0^-1_ij=(-1)^(i+j)Pf(C0 removeij)/P for i<j','full_quartic_P_inverse_domain':'LMH!=0 on the full marked quartic;individual Punit points on L/M/H are handled by retained allclosed125/126/129','scalar_P':[encode(c)for c in P.values],'canonical_relations':[[enc(c)for c in row]for row in RC],'all_actual_6x6_inverse_products_and_6x16_symmetric_projection_identities_exact':True,'symmetric_pivots':'ab,ad,bd,cd,d2,b2 give constant diagonal1,1,1,1,2,2 after symmetrization;hence no arbitrary six-W-row dependence minor is needed','accepted_parameter_degrees':B.max_degrees,'scalar_max_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_canonical_relations.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'accepted',B.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,h,u,n,t,RC,W,report


if __name__=='__main__':run()

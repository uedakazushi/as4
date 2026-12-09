#!/usr/bin/env python3
"""Restrict actual frozen rank/colon units to the Punit F2 component.

600s/2GiB;constant Gaussian coordinates40000bits,million products.
No rank6 assertion at the known Pzero point is made.The full fourpoint
order is split by an exact rank1 idempotent before checking any units.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_quartic_actual_tensor import construct
from first_I_hi_quartic_coefficient_algebra import decode_field
from first_I_hi_native_quotient import field_bounds,encode_field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField


def compute():
    start=time.monotonic();B,FF,T,ii,W,R=construct();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));G=NativeQuadraticFunctionField(B,B(-7));tau=G(5)+G.generator;assert tau*tau-10*tau+32==0;ell=G(B(sp.I))*(G.generator-3);assert ell*ell==tau*(tau-4);counts={'products':0}
    def bound(c):
        for v in[c.a,c.b]:
            field_bounds(v)
            for p in[v.real,v.imag,v.den]:assert p.degrees()[0]<=0
        return c
    def evpoly(p):
        out=G.zero
        for m,a in p.to_dict().items():out+=G(B(sp.Rational(str(a))))*tau**int(m[0])
        return bound(out)
    def evB(c):
        denominator=evpoly(c.den);assert denominator;return bound((evpoly(c.real)+G(B(sp.I))*evpoly(c.imag))/denominator)
    table=[[[(k,evB(c))for k,c in terms]for terms in row]for row in FF.table]
    class C:
        def __init__(self,values):assert len(values)==4;self.values=tuple(bound(G(x))for x in values)
        def __bool__(self):return any(self.values)
        def __eq__(self,other):return self.values==lift(other).values
        def __neg__(self):return C([-x for x in self.values])
        def __add__(self,other):return C([a+b for a,b in zip(self.values,lift(other).values)])
        __radd__=__add__
        def __sub__(self,other):return self+-lift(other)
        def __rsub__(self,other):return lift(other)+-self
        def __mul__(self,other):
            counts['products']+=1;assert counts['products']<=1000000;other=lift(other);out=[G.zero]*4
            for i,a in enumerate(self.values):
                if not a:continue
                for j,b in enumerate(other.values):
                    if not b:continue
                    for k,c in table[i][j]:out[k]+=a*b*c
            return C(out)
        __rmul__=__mul__
        def __pow__(self,n):
            assert 0<=n<=16;out=one
            for j in range(n):out*=self
            return out
    def lift(x):return x if isinstance(x,C)else C([G(x),G.zero,G.zero,G.zero])
    zero=lift(0);one=lift(1);basis=[C([G(int(i==j))for j in range(4)])for i in range(4)];sf=C([evB(c)for c in FF.s.values]);uf=C([evB(c)for c in FF.u.values])
    def matrix(value):return list(map(list,zip(*[(value*b).values for b in basis])))
    def det(M):
        n=len(M);out=G.zero
        for p in itertools.permutations(range(n)):
            value=G.one
            for i,j in enumerate(p):value*=M[i][j]
            out+=(-1 if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2 else 1)*value
        return bound(out)
    def rref(rows):
        A=[row[:]for row in rows];piv=[];k=0
        for col in range(len(A[0])):
            hit=next((j for j in range(k,len(A))if A[j][col]),None)
            if hit is None:continue
            A[k],A[hit]=A[hit],A[k];inv=G.one/A[k][col];A[k]=[bound(c*inv)for c in A[k]]
            for j in range(len(A)):
                if j!=k and A[j][col]:c=A[j][col];A[j]=[bound(x-c*y)for x,y in zip(A[j],A[k])]
            piv.append(col);k+=1
            if k==len(A):break
        return A,piv
    closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz')['fresh_original_projective_resultant_and_native_Macaulay_matrices']['closed_discovery'];P=zero
    for m,c in closed['actual_homogeneous_main_P']:P+=lift(evB(decode_field(B,c)))*sf**m[0]*uf**m[1]
    MP=matrix(P);rr,piv=rref(MP);assert len(piv)==3;free=next(j for j in range(4)if j not in piv);v=[G.zero]*4;v[free]=G.one
    for i,col in enumerate(piv):v[col]=-rr[i][free]
    e=C(v);assert not P*e;ee=e*e;j=next(j for j,x in enumerate(e.values)if x);alpha=ee.values[j]/e.values[j];assert alpha and ee==e*alpha;delta=e*(G.one/alpha);assert delta*delta==delta and not P*delta;assert len(rref(matrix(delta))[1])==1;good=one-delta;assert good*good==good and len(rref(matrix(good))[1])==3;Pgoodnorm=det(matrix(P*good+delta));assert Pgoodnorm
    old=archive('certificates/first_I_hi_uniform_Koszul_open.json.gz')['all_original_cycles_norms_and_poles']
    # All frozen source identities remain evaluable at both F2 embeddings.
    for coefficients in old['all_regular_scalar_denominator_polynomials']:
        assert evpoly(B.context.from_dict({(j,):fmpq(c)for j,c in enumerate(coefficients)if fmpq(c)}))
    def encoded(c):
        a,b=[C([evB(decode_field(B,x))for x in coords])for coords in c];return a+b*ell
    norm_records=[]
    for record in old['all15_actual_unit_norms']:
        value=encoded(record['actual_field_unit']);restricted=value*good+delta;norm=det(matrix(restricted));print('HI_F2_PARTIAL_ACTUAL_UNIT',record['label'],'nonzero',bool(norm),flush=True);assert norm
        norm_records.append({'label':record['label'],'actual_closed_value':[[encode_field(v.a),encode_field(v.b)]for v in value.values],'unit_on_Punit_component_norm':[encode_field(norm.a),encode_field(norm.b)]})
    encG=lambda c:[encode_field(c.a),encode_field(c.b)];encC=lambda c:[encG(v)for v in c.values]
    assert not det(matrix(delta));bad_delta=delta+one;assert bad_delta*bad_delta!=bad_delta
    report={'status':'HI_F2_ALL15_ACTUAL_UNITS_NONZERO_ON_ALL_THREE_PUNIT_POINTS','coefficient_field':'QQ(i,g),g^2=-7,T=5+g;both embeddings retained','ell':encG(ell),'actual_main_P':encC(P),'main_P_multiplication_rank':3,'rank1_Pzero_idempotent':encC(delta),'rank3_Punit_complement_idempotent':encC(good),'Punit_component_P_norm':encG(Pgoodnorm),'all_frozen_regular_coordinate_denominators_nonzero_at_F2':True,'all15_actual_partial_unit_norms':norm_records,'zero_on_Punit_component_is_not_unit_and_idempotent_change_rejected':True,'closed_quartic_products':counts['products'],'limits':['All-degree Frobenius/Koszul proof and independent fixed validation must be connected before closed AS adoption.','The rank1Pzero component remains the alreadyprovedNONAS case;no AS assertion is made there.','No original candidate exhaustiveness or fullAS4 classification.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_F2_partial_norms.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')

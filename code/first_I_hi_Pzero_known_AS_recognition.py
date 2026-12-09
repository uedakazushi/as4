#!/usr/bin/env python3
"""Recognize the actual hi/Pzero tensors by explicit four-point coordinates.

120s/2GiB;24 point permutations;field QQ(i,sqrt(-7));all products exact.
Only equality of full six-dimensional relation spaces proves recognition.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT,archive
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_hi_quartic_coefficient_algebra import decode_field
from first_I_hi_native_quotient import encode_field
from first_I_hi_Pzero_actual_tensor import compute as original


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));raw=original();signal.alarm(max(1,int(120-(time.monotonic()-start))));T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);G=NativeQuadraticFunctionField(B,B(-7));g=G.generator;ii=G(B(sp.I));tau=G(5)+g
    def dec(c):return G(decode_field(B,c[0]))+G(decode_field(B,c[1]))*g
    def enc(c):return[encode_field(c.a),encode_field(c.b)]
    def expression(c):return B.to_sympy(c.a)+sp.sqrt(-7)*B.to_sympy(c.b)
    R=[[dec(c)for c in row]for row in raw['actual_full_flattening_relation_basis']];pairs=list(itertools.combinations(range(4),2));ell=ii*(8-tau);root=(1-ii)*(1+g)/2;assert ell*ell==tau*(tau-4)and root*root==ell
    points=[[G.zero,G.one,(-tau+sgn*ell)/2,G.zero]for sgn in[1,-1]]+[[ii*v,ii,v,G.one]for v in[-2*(1+ii)+root,-2*(1+ii)-root]]
    def rref(rows,n):
        A=[row[:]for row in rows];k=0;piv=[]
        for col in range(n):
            hit=next((j for j in range(k,len(A))if A[j][col]),None)
            if hit is None:continue
            A[k],A[hit]=A[hit],A[k];iv=G.one/A[k][col];A[k]=[c*iv for c in A[k]]
            for j in range(len(A)):
                if j!=k and A[j][col]:co=A[j][col];A[j]=[a-co*b for a,b in zip(A[j],A[k])]
            piv.append(col);k+=1
            if k==len(A):break
        return A[:k],piv
    def null(rows,n):
        A,piv=rref(rows,n);out=[]
        for j in range(n):
            if j in piv:continue
            v=[G.zero]*n;v[j]=G.one
            for k,col in enumerate(piv):v[col]=-A[k][j]
            assert all(not sum((a*b for a,b in zip(row,v)),G.zero)for row in rows);out.append(v)
        return out
    # Direct full-source evaluation verifies every proposed reduced basepoint.
    for v in points:
        assert all(not sum((co*v[a]*v[b]for co,(a,b)in zip(row,itertools.product(range(4),repeat=2))),G.zero)for row in R)
    assert len(rref(points,4)[0])==4
    def transport(P):
        return[[sum((row[4*i+j]*P[i][a]*P[j][b]for i,j in itertools.product(range(4),repeat=2)),G.zero)for a,b in itertools.product(range(4),repeat=2)]for row in R]
    chosen=None
    for perm in itertools.permutations(range(4)):
        P=[[points[perm[j]][i]for j in range(4)]for i in range(4)];RR=transport(P);assert all(not row[5*i]for row in RR for i in range(4));S=[[row[4*a+b]+row[4*b+a]for a,b in pairs]for row in RR];hs=null(S,6);assert len(hs)==1;h=hs[0]
        if not all(h):continue
        m1,m2,m3=h[0]*h[5],h[1]*h[4],h[2]*h[3]
        if m1==m2+m3:chosen=perm,P,RR,h,m2/m3;break
    assert chosen,'No additive full-six support among the bounded24 permutations';perm,P,RR,h,x=chosen;assert x and x!=-1
    scales=[G.one,h[3]/h[1],h[3]/h[0],h[2]*h[3]/(h[0]*h[1])];H=[[P[i][j]*scales[j]for j in range(4)]for i in range(4)];actual=transport(H);lam=h[0]*h[1]/h[3];targeth=[G.one,G.one,G.one,G.one,x,x+1]
    assert all(h[k]/(scales[a]*scales[b])==lam*targeth[k]for k,(a,b)in enumerate(pairs))
    known=archive('certificates/scalar_quarter_six_edge_line_family_certificate.json');assert known['status']=='PASS'
    X=sp.Symbol('x')
    def at(text):
        f=B(sp.sympify(text).subs(X,T))
        def poly(p):return sum((G(B(sp.Rational(str(c))))*x**int(m[0])for m,c in p.to_dict().items()),G.zero)
        return(poly(f.real)+ii*poly(f.imag))/poly(f.den)
    Z=[[at(c)for c in row]for row in known['Z']];KB=[[at(c)for c in row]for row in known['B']];KR=[[sum((Z[i][j]*KB[j][k]for j in range(11)),G.zero)for i in range(16)]for k in range(11)]
    can,piv=rref(KR,16);assert len(can)==6;ac,ap=rref(actual,16);assert len(ac)==6
    assert ac==can,'The additive projection does not suffice:actual full relation space differs from known family'
    assert len(rref(actual+KR,16)[0])==6
    invariant=x+G.one/x;print('HI_PZERO_KNOWN_AS_PARAMETER','x',expression(x),'u',expression(invariant),'permutation',perm,flush=True)
    report={'status':'HI_PZERO_ALL_ACTUAL_FULL_RELATIONS_EXPLICITLY_ISOMORPHIC_TO_KNOWN_SIX_EDGE_FAMILY','original_tensor_and_projection':raw,'four_original_reduced_basepoints':[[enc(c)for c in row]for row in points],'ell':enc(ell),'root':enc(root),'selected_point_permutation':perm,'actual_old_generators_as_matrix_times_known_generators':[[enc(c)for c in row]for row in H],'known_six_edge_parameter_x':enc(x),'complete_known_class_parameter_u':enc(invariant),'known_full_relation_basis':[[enc(c)for c in row]for row in can],'exact_sixdimensional_full_relation_spaces_equal':True,'known_parameter_nonzero_and_not_minus_one':True,'known_parameter_equals_nonAS_value_one':x==1,'limits':['Recognition at x=1 gives the known NONAS cubic obstruction,rather than AS existence.','The two Pzero parameter values and oppositeh branch are covered by coefficient embeddings and actualJ;other closedhi fibers still need AS proofs.']}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();out=ROOT/'work/first_I_hi_Pzero_known_AS_recognition.json';assert not out.exists();out.write_text(json.dumps(r,indent=2)+'\n')

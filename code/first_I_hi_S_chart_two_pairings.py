#!/usr/bin/env python3
"""Positive generic four-hyperplane colon cycle above canonical nil planes.

600s/2GiB,degree100/40000bit/one million field products unchanged.
All interpolation is bounded and accepted only by original exact products.
No full hyperplane inventory or stopped six-point RREF is performed.
"""
import itertools,json,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_hi_S_chart_canonical_plane_orbit import run as plane_orbit
from primitive_quartic_norm import norm as primitive_norm
from bounded_modular_quartic_division import divide
from first_I_hi_native_quotient import encode_field


def run():
    start=time.monotonic();plane_report,data=plane_orbit();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,planes,pool,evalB,evalF,evalQ=data;one,zero=Q.one,Q.zero;units=[]
    def total(values):return sum(values,zero)
    def dot(a,b):return total(x*y for x,y in zip(a,b))
    def det(M):
        out=zero;n=len(M)
        for p in itertools.permutations(range(n)):
            v=one
            for i,j in enumerate(p):v*=M[i][j]
            out+=(-1 if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2 else 1)*v
        return out
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    def normalize(vector,label):
        pivot=next(j for j,c in enumerate(vector)if c);indices=[j for j in range(len(vector))if j!=pivot];out=[zero]*len(vector);out[pivot]=one;metadata=[]
        for k in range(0,len(indices),4):
            ix=indices[k:k+4];values,meta=divide(Q,vector[pivot],[vector[j]for j in ix]);metadata.append(meta)
            for j,c in zip(ix,values):out[j]=c
        assert all(vector[pivot]*a==b for a,b in zip(out,vector));print('HI_PROJECTIVE_FUNCTIONAL_NORMALIZED',label,'products',F.multiplications,'seconds',time.monotonic()-start,flush=True);return out,pivot,metadata
    def plane_ann(parent,x,ann,label):
        N=colmatrix(ann,x);lam=None
        for a,b in itertools.combinations(range(4),2):
            v=[N[1][a]*N[2][b]-N[2][a]*N[1][b],N[2][a]*N[0][b]-N[0][a]*N[2][b],N[0][a]*N[1][b]-N[1][a]*N[0][b]]
            if any(v):lam=v;break
        assert lam is not None and all(not total(lam[i]*N[i][j]for i in range(3))for j in range(4))
        q=[total(lam[i]*ann[i][j]for i in range(3))for j in range(6)];other=um if label=='plus'else up;den=total(q[k]*total(R[k][4*a+b]*parent[a]*other[b]for a,b in itertools.product(range(4),repeat=2))for k in range(6));assert den;normal=[];meta=[]
        for j in range(0,6,3):
            out,metadata=divide(Q,den,q[j:j+3]);normal.extend(out);meta.append(metadata)
        assert all(a*den==b for a,b in zip(normal,q))
        for g in[parent,x]:
            assert all(not total(normal[k]*total(R[k][4*a+b]*g[b]for b in range(4))for k in range(6))for a in range(4))
        return normal,meta
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    pu,eu,au,annu=planes[0];pm,em,am,annm=planes[1];qp,qpm=plane_ann(pu,eu,annu,'plus');qm,qmm=plane_ann(pm,em,annm,'minus');parents=[[pu,eu],[pm,em]];qs=[qp,qm]
    Ls=[[[total(q[k]*R[k][4*a+b]for k in range(6))for b in range(4)]for a in range(4)]for q in qs]
    for side,L in enumerate(Ls):
        assert all(not total(v[a]*L[a][b]for a in range(4))for v in parents[1-side]for b in range(4))
    pair=lambda L,x,y:total(L[a][b]*x[a]*y[b]for a,b in itertools.product(range(4),repeat=2));A=[[pair(Ls[0],x,y)for y in parents[1]]for x in parents[0]];BB=[[pair(Ls[1],x,y)for y in parents[0]]for x in parents[1]];assert A[0][0]==BB[0][0]==one
    J=[[zero,-one],[one,zero]];mul=lambda X,Y:[[total(X[i][k]*Y[k][j]for k in range(2))for j in range(2)]for i in range(2)];phi=mul(mul(mul(J,BB),J),A);assert not phi[0][0]+phi[1][1];dphi=phi[0][0]*phi[1][1]-phi[0][1]*phi[1][0];square=mul(phi,phi);assert all(square[i][j]==-dphi*int(i==j)for i,j in itertools.product(range(2),repeat=2));norms=[]
    for M in[A,BB]:
        d=M[0][0]*M[1][1]-M[0][1]*M[1][0];n,replay=primitive_norm(F,d);assert n;norms.append({'actual_det':enc(d),'scalar_norm':encode_field(n),'primitive_replay':replay})
    report={'status':'HI_S_CHART_TWO_PERFECT_PAIRINGS_GENERIC_EXACT','plane_cycle':plane_report,'plus_q':[enc(c)for c in qp],'minus_q':[enc(c)for c in qm],'pairing_matrices':[[[enc(c)for c in row]for row in M]for M in[A,BB]],'division_metadata':[qpm,qmm],'determinant_norms':norms,'tracezero_and_square_scalar_exact':True,'limits':['No closed AS assertion before all source ranks and scalar poles are covered.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report,(B,F,Q,up,um,R,W,planes,qs,A,BB,pool,evalB,evalF,evalQ)


if __name__=='__main__':
    r,data=run();p=ROOT/'work/first_I_hi_S_chart_two_pairings.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')

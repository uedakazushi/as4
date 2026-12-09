#!/usr/bin/env python3
"""Different projective chart for the two intrinsic bilinear pairings.

600s/2GiB;bounded division degree12/16primes and all old native gates.
Only original product equalities accept reconstructed normalizations.
"""
import itertools,json,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_hi_fixed_Koszul_data import load
from bounded_modular_quartic_division import divide
from first_I_hi_native_quotient import encode_field
from primitive_quartic_norm import norm
from flint import fmpq_poly


def compute():
    start=time.monotonic();B,F,Q,R,W,planes,qs,source=load();signal.alarm(600);z=Q.zero;total=lambda v:sum(v,z)
    def pair(q,x,y):return total(q[k]*total(R[k][4*a+b]*x[a]*y[b]for a,b in itertools.product(range(4),repeat=2))for k in range(6))
    denominator=pair(qs['P+'],planes['P+'][0],planes['P-'][0]);assert denominator;new=[];metadata=[]
    for j in range(0,6,3):
        out,meta=divide(Q,denominator,qs['P+'][j:j+3]);new.extend(out);metadata.append(meta)
    assert pair(new,planes['P+'][0],planes['P-'][0])==Q.one
    flip=lambda c:type(c)(Q,c.a,-c.b);minus=[flip(c)for c in new]
    for side,q in [('P+',new),('P-',minus)]:
        for g in planes[side]:assert all(not total(q[k]*total(R[k][4*a+b]*g[b]for b in range(4))for k in range(6))for a in range(4))
    A=[[pair(new,x,y)for y in planes['P-']]for x in planes['P+']];BB=[[pair(minus,x,y)for y in planes['P+']]for x in planes['P-']];assert A[0][0]==Q.one and BB[0][0]==Q.one
    J=[[z,-Q.one],[Q.one,z]];mul=lambda X,Y:[[total(X[i][k]*Y[k][j]for k in range(2))for j in range(2)]for i in range(2)];phi=mul(mul(mul(J,BB),J),A);assert not phi[0][0]+phi[1][1]
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    def poly(p):
        raw=p.to_dict();return fmpq_poly([raw.get((j,),0)for j in range(max((int(m[0])for m in raw),default=-1)+1)])
    norms=[]
    for M in[A,BB]:
        d=M[0][0]*M[1][1]-M[0][1]*M[1][0];n,replay=norm(F,d);assert n;num=poly(n.real)**2+poly(n.imag)**2;den=poly(n.den)**2;g=num.gcd(den);num//=g;den//=g;norms.append({'actual_det':enc(d),'scalar_norm':encode_field(n),'primitive_replay':replay,'QQ_numerator_factors':[[str(c)for c in f.coeffs()]for f,e in num.factor()[1]],'QQ_denominator_factors':[[str(c)for c in f.coeffs()]for f,e in den.factor()[1]]})
    signal.alarm(0);print('HI_PAIRING_ENTRY_NORMALIZATION_EXACT','seconds',time.monotonic()-start,flush=True);return {'status':'HI_PAIRING_ENTRY_NORMALIZATION_EXACT_NOT_YET_AS_LOCALIZATION','plus_q':[enc(c)for c in new],'minus_q':[enc(c)for c in minus],'pairing_matrices':[[[enc(c)for c in row]for row in M]for M in[A,BB]],'division_metadata':metadata,'determinant_norms':norms,'limits':['New final hyperplane construction,rank localization and pole atlas still required.']}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_pairing_entry_normalization.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')

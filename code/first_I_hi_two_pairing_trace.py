#!/usr/bin/env python3
"""Two intrinsic2x2 pairings governing every hi hyperplane colon orbit.

120s/2GiB;old coordinate/product and scalar norm bounds unchanged.
This probes a smaller localization without changing the proved degree89 one.
"""
import itertools,json,resource,signal,time
from flint import fmpq_poly
from first_I_reflected_regular_points import ROOT
from first_I_hi_fixed_Koszul_data import load
from first_I_hi_native_quotient import encode_field


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,F,Q,R,W,planes,qs,source=load();zero,one=Q.zero,Q.one;total=lambda values:sum(values,zero);Ls=[]
    for name,opposite in[('P+','P-'),('P-','P+')]:
        q=qs[name];L=[[total(q[k]*R[k][4*a+b]for k in range(6))for b in range(4)]for a in range(4)];assert all(not total(row[j]*v[j]for j in range(4))for row in L for v in planes[name]);assert all(not total(v[i]*L[i][j]for i in range(4))for v in planes[opposite]for j in range(4));Ls.append(L)
    A=[[total(planes['P+'][i][a]*Ls[0][a][b]*planes['P-'][j][b]for a,b in itertools.product(range(4),repeat=2))for j in range(2)]for i in range(2)];BB=[[total(planes['P-'][i][a]*Ls[1][a][b]*planes['P+'][j][b]for a,b in itertools.product(range(4),repeat=2))for j in range(2)]for i in range(2)];J=[[zero,-one],[one,zero]]
    def mul(A,B):return[[total(A[i][k]*B[k][j]for k in range(2))for j in range(2)]for i in range(2)]
    phi=mul(mul(mul(J,BB),J),A);trace=phi[0][0]+phi[1][1];assert not trace,'The intrinsic two-step projective map is not involutive'
    det=lambda M:M[0][0]*M[1][1]-M[0][1]*M[1][0];dphi=det(phi);square=mul(phi,phi);assert all(square[i][j]==-dphi*int(i==j)for i,j in itertools.product(range(2),repeat=2))
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]];norms=[]
    def poly(p):
        raw=p.to_dict();return fmpq_poly([raw.get((j,),0)for j in range(max((int(m[0])for m in raw),default=-1)+1)])
    for side,M in[('plus',A),('minus',BB)]:
        d=det(M);assert d;n=F.norm(d.norm());assert n;num=poly(n.real)**2+poly(n.imag)**2;fac=num.factor();den=poly(n.den);norms.append({'side':side,'actual_det':enc(d),'scalar_norm':encode_field(n),'QQ_norm_numerator_factor_degrees':[(f.degree(),e)for f,e in fac[1]],'QQ_norm_numerator_factors':[[str(c)for c in f.coeffs()]for f,e in fac[1]],'denominator_factor_degrees':[(f.degree(),e)for f,e in den.factor()[1]]});print('HI_INTRINSIC_PAIRING_DETERMINANT',side,norms[-1]['QQ_norm_numerator_factor_degrees'],norms[-1]['denominator_factor_degrees'],flush=True)
    signal.alarm(0);print('HI_INTRINSIC_TWO_PAIRING_PROJECTIVE_INVOLUTION_EXACT','seconds',time.monotonic()-start,flush=True);return {'status':'HI_INTRINSIC_TWO_PAIRING_PROJECTIVE_INVOLUTION_EXACT','actual_pairing_matrices':[[[enc(c)for c in row]for row in M]for M in[A,BB]],'actual_projective_two_step_matrix':[[enc(c)for c in row]for row in phi],'trace_zero_and_square_scalar_exact':True,'both_pairing_determinant_norms':norms,'limits':['A smaller allclosedAS localization requires updated regularity/line/plane rank certificates.']}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_two_pairing_trace.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')

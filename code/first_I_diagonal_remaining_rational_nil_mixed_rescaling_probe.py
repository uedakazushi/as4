"""Actual-coordinate check of common quartic rescalings, not an AS claim.

Scalar4-Cramer formulas1600/250000bits; returned coordinates100/40000bits;
120s stages/600s/2GiB. Rescalings require the recorded multiplier unit.
"""
import json,signal,time,resource
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_remaining_rational_nil_mixed_norm_probe import determinant
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run(mode='lambda'):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(x)for x in c.values]);aa=list(map(cv,a));assert mode in['lambda','a0'];lam=cv(ann[0][3])if mode=='lambda'else aa[0];out,scale=primitive(dict(enumerate(lam.values)),K);lp=Element(G,[out[j]for j in range(4)]);M=list(map(list,zip(*[(lp*b).values for b in G.basis])));co=[(-1)**j*determinant([[M[i][k]for k in range(4)if k!=j]for i in range(1,4)],K)for j in range(4)];d=sum((M[0][j]*co[j]for j in range(4)),K.zero);inv=Element(G,[c/d/scale for c in co]);assert lam*inv==G.one;print('EXACT_MIXED_DIVISOR_INVERSE',mode,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage();raw=[inv*c for c in aa];assert all(lam*b==c for b,c in zip(raw,aa));assert mode!='a0'or raw[0]==G.one;print('EXACT_MIXED_A_OVER_DIVISOR',mode,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage()
    def leaf(c):return B(GaussianMultivariateFraction(B.native,c.real,c.imag,c.den))
    actual=[Element(E,[leaf(x)for x in c.values])for c in raw];enc=lambda c:[encode(x)for x in c.values];report={'status':'EXACT_ACTUAL_CANDIDATE_A_DIVIDED_BY_RECORDED_UNIT_RESCALING_ONLY_NO_AS_CLAIM','divisor':mode,'requires':'recorded divisor unit, actual native coefficient poles retained','a_scaled':[enc(c)for c in actual],'actual_divisor':enc(ann[0][3]if mode=='lambda'else a[0]),'accepted_degrees':B.max_degrees,'scalar_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_{mode}_rescaling_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],mode,'seconds',time.monotonic()-start,'actual',B.max_degrees,flush=True);return actual,report


if __name__=='__main__':
    import sys
    run(sys.argv[1]if len(sys.argv)>1 else 'lambda')

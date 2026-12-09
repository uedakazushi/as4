"""Actual mainPf norm in the mixed quartic, for homogeneous norm ratios.

Scalar formulas only,1600degree/250000bits,120s/600s/2GiB. No AS claim.
"""
import functools,json,signal,time,resource
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_remaining_rational_nil_mixed_norm_probe import determinant
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(x)for x in c.values]);CC=[[cv(C[i][j])for j in range(6)]for i in range(6)]
    @functools.cache
    def pf(ix):
        if not ix:return G.one
        return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),G.zero)
    P=pf(tuple(range(6)));assert all(not c.imag for c in P.values);co,scale=primitive(dict(enumerate(P.values)),K);PP=Element(G,[co[j]for j in range(4)]);assert PP*G(scale)==P;M=list(map(list,zip(*[(PP*b).values for b in G.basis])));v=determinant(M,K);assert v and not v.imag and not scale.imag;records=[]
    for name,c in[('primitive_P_norm4',v),('P_coordinate_scale',scale)]:
        for part,pol in[('num',c.real),('den',c.den)]:
            unit,ff=pol.factor();q=K.native.polynomial_one*unit
            for f,e in ff:q*=f**int(e)
            assert q==pol;records.append({'name':name,'part':part,'unit':str(unit),'factors':[[str(f),int(e)]for f,e in ff]})
    report={'status':'EXACT_MAIN_PFAFFIAN_QUARTIC_NORM_FOR_PROJECTIVE_RATIO_AUDIT_NO_AS_CLAIM','P':[encode(c)for c in P.values],'primitive_P':[encode(c)for c in PP.values],'coordinate_scale':encode(scale),'primitive_P_multiplication_matrix':[[encode(c)for c in row]for row in M],'primitive_P_norm4':encode(v),'norm_identity':'Norm4(P)=coordinate_scale^4 * primitive_P_norm4; both factors are real rational functions.','factorizations':records,'scalar_degrees':K.max_degrees,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_actual_P_norm.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);return report


if __name__=='__main__':run()

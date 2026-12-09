"""Actual Aline-zero tensors on its two complete quadratic coefficient covers.

120s stage/600s whole,2GiB,fielddegree100/40000bits/1m products.
The first quadratic generator is the actual nil square root t^2-4.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_diagonal_h1_polynomial_plane import frame
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


def construct(mode):
    assert mode in('infinity','finite');start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));ts=sp.Symbol('t');B=Field(ts);t=B(ts);T=t*t;F=NativeQuadraticFunctionField(B,T-4);E=NativeQuadraticFunctionField(F,F(-2 if mode=='infinity'else T-8));lift=lambda c:NativeQuadraticFraction(E,F(c),F.zero);eb=lambda c:lift(F(B(c)));tt=eb(t);nn=7-tt*tt;xi=NativeQuadraticFraction(E,F.generator,F.zero);rho=E.generator;one,zero=E.one,E.zero
    if mode=='infinity':S=one;Fc=zero;W=-2*(tt*tt-5)+(tt*tt-8)*xi*rho
    else:S=(-tt*tt+xi*rho)/(2*tt);Fc=one;W=-2*(tt*tt-5)*S-(tt*tt-4)*(3*tt*tt-16)/tt
    values=[nn,tt,S,Fc,W]
    def ev(literal):
        out=zero
        for m,c in literal:
            term=eb(sp.Rational(c))
            for v,p in zip(values,m):
                if p:term*=v**p
            out+=term
        return out
    data=frame();den=ev(data['common_denominator']);v=[ev(q)/den for q in data['top_coordinate_numerators']];assert v[4]==S and v[5]==Fc and v[11]==W;old=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz')
    for literal in old['source_conics']:
        q=zero
        for m,cs in literal:q+=sum((eb(sp.Rational(c))*nn**a*tt**b for(a,b),c in cs),zero)*S**m[0]*Fc**m[1]*W**m[2]
        assert not q
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(s):return sum((eb(sp.Rational(str(c)))*nn**int(m[0]+m[1])*tt**int(m[2])for m,c in fmpq_mpoly(s,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(s)*a for s,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];ii=eb(sp.I);specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,nn),(2,nn/2),(8,nn/2),(6,tt/2),(9,tt/2)]]
    for i,row in enumerate(specs):
        for j,c in row:ff[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[i][4*a+b]=ii;ff[i][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];tensor=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)];co=lambda w:tensor[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));assert P and P.norm().norm();report={'status':'EXACT_ALINE_ZERO_ORIGINAL_QUADRATIC_COVER_TENSOR_NO_AS_CLAIM','mode':mode,'n':'7-t^2','model':('S1,F0,W=-2(T-5)+(T-8)*xi*c,c^2=-2,xi^2=T-4'if mode=='infinity'else'F1,S=(-T+xi*zeta)/(2t),W=-2(T-5)S-(T-4)(3T-16)/t,zeta^2=T-8,xi^2=T-4'),'all_original_conics_and_cyclic_coefficients_exact':True,'base_max_degree':B.max_degrees,'base_products':B.multiplications,'P':encode(P)};(ROOT/f'work/first_I_diagonal_h1_Aline_zero_{mode}_tensor_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],mode,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);return B,F,E,t,tt,nn,xi,rho,v,C,tensor,R,P,report


if __name__=='__main__':
    import sys
    mode=sys.argv[1];start=time.monotonic()
    try:construct(mode)
    except Exception as e:(ROOT/f'work/first_I_diagonal_h1_Aline_zero_{mode}_tensor_STOP.json').write_text(json.dumps({'status':'ALINE_ZERO_TENSOR_BOUNDED_STOP','mode':mode,'seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise

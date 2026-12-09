"""Actual h1 diagonal tensor over a new exact two-quadratic coefficient tower.

120s construction,2GiB,both n/t degree100,40000bits,one million products.
No uniform AS conclusion is inferred merely from this tensor.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_bounded_gaussian import Field,Element
from first_I_diagonal_h1_polynomial_plane import frame as polynomial_frame
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));ns,ts=sp.symbols('n t');B=Field(ns,ts);n,t=B(ns),B(ts);T=t*t;A=n+T-7;D1=(T-4)*(n*n-6*n+4*T-7);F=NativeQuadraticFunctionField(B,D1);k=F.generator;a=-(T-4)*(n*n*T-3*n*n-8*n*T+26*n+T*T+7*T-35)/(A*A);b=t*(n-3)*(T-4)/(A*A);D2=F(a)+F(b)*k;G=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;assert D2.norm()==-(T-4)**2*G/(A*A);E=NativeQuadraticFunctionField(F,D2);lift=lambda c:NativeQuadraticFraction(E,F(c),F.zero);eb=lambda c:lift(F(B(c)));nn,tt,ii=eb(n),eb(t),eb(sp.I);S=(E.generator-tt)/2;d=-F(-t*(n-3)*(-n*n+4*n+2*T-11)/(2*A))+F((n-3)*(n+1)/(2*A))*k;W=2*(nn-2)*S+lift(d);zero,one=E.zero,E.one;values=[nn,tt,S,one,W]
    def eval_poly(literal):
        out=zero
        for m,c in literal:
            term=eb(sp.Rational(c))
            for value,e in zip(values,m):
                if e:term*=value**e
            out+=term
        return out
    report=polynomial_frame();den=eval_poly(report['common_denominator']);v=[eval_poly(q)/den for q in report['top_coordinate_numerators']];assert v[4]==S and v[5]==one and v[11]==W
    data=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz')
    for literal in data['source_conics']:
        out=zero
        for m,cs in literal:
            c=sum((eb(sp.Rational(value))*nn**a*tt**b for(a,b),value in cs),zero);out+=c*S**m[0]*W**m[2]
        assert not out,'new coefficient tower must satisfy both original conics'
    source=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for j in range(12)]
    def parameter(text):return sum((eb(sp.Rational(str(c)))*nn**int(m[0]+m[1])*tt**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),source['global_kernel_numerator']):C[i][j]=sum((parameter(text)*x for text,x in zip(row,v)),zero);C[j][i]=-C[i][j]
    frame=[[zero]*16 for j in range(12)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,nn),(2,nn/2),(8,nn/2),(6,tt/2),(9,tt/2)]]
    for i,row in enumerate(specs):
        for j,c in row:frame[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):frame[i][4*a+b]=ii;frame[i][4*b+a]=-ii
    FC=[[sum((frame[r][word]*C[r][j]for r in range(12)if frame[r][word]),zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];tensor=[[sum((FC[a][r]*frame[r][b]for r in range(12)if frame[r][b]),zero)for b in range(16)]for a in range(16)]
    coeff=lambda w:tensor[4*w[0]+w[1]][4*w[2]+w[3]]
    assert all(coeff(w)==ii*coeff(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));assert P and P.norm().norm();print('EXACT_DIAGONAL_H1_TOWER_ORIGINAL_TENSOR_READY','seconds',time.monotonic()-start,'fieldproducts',B.multiplications,'maxparameterdegrees',B.max_degrees,flush=True);return B,F,E,nn,tt,ii,v,C,tensor,R


if __name__=='__main__':
    start=time.monotonic()
    try:
        data=construct();B,F,E,*_=data;(ROOT/'work/first_I_diagonal_h1_tower_tensor_report.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_TOWER_TENSOR_CONSTRUCTED_NO_UNIFORM_AS_CLAIM','seconds':time.monotonic()-start,'base_max_parameter_degrees':B.max_degrees,'base_products':B.multiplications},indent=2)+'\n')
    except Exception as e:
        (ROOT/'work/first_I_diagonal_h1_tower_tensor_STOP.json').write_text(json.dumps({'status':'BOUNDED_DIAGONAL_TOWER_CONSTRUCTION_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise

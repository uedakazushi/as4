"""Actual remaining-branch tensor over the new two-variable quartic algebra.

600s/2GiB,120s stages,unchanged degree100/40000bit/1m products.
"""
import functools,itertools,json,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_quadratic_monogenic_algebra import make
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


def construct():
    start=time.monotonic();B,E,h,t,S,U,source=make();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));one,zero=E.one,E.zero;hb,tb=E(h),E(t);n=hb+1+one/hb;ii=E(B(sp.I));old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');frame=old['pole_free_original_marker_plane'];values=[hb,tb,S,one,U]
    def ev(literal):
        out=zero
        for m,c in literal:
            term=E(B(sp.Rational(c)))
            for v,e in zip(values,m):
                if e:term*=v**e
            out+=term
        return out
    den=ev(frame['common_denominator']);v=[ev(p)/den for p in frame['top_coordinate_numerators']];assert v[4]==S and v[5]==one and tb*v[5]-v[6]==U
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*n**int(m[0]+m[1])*tb**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(text)*a for text,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,n),(2,n/2),(8,n/2),(6,tb/2),(9,tb/2)]]
    for i,row in enumerate(specs):
        for j,c in row:ff[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[i][4*a+b]=ii;ff[i][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];W=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)]
    coef=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(coef(w)==ii*coef(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));assert P
    report={'status':'EXACT_REMAINING_DIAGONAL_MONOGENIC_ORIGINAL_TENSOR_ONLY_NO_AS_CLAIM','coefficient_algebra':source,'original_top_coordinates':[[encode(c)for c in q.values]for q in v],'P': [encode(c)for c in P.values],'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.multiplications};(ROOT/'work/first_I_diagonal_quadratic_monogenic_tensor_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True);return B,E,h,t,S,U,n,ii,v,C,W,R,P,report


if __name__=='__main__':
    start=time.monotonic()
    try:construct()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_monogenic_tensor_STOP.json').write_text(json.dumps({'status':'MONOGENIC_TENSOR_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise

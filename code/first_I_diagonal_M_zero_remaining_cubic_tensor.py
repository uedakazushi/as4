"""Positive M0 remaining cubic in a global P-linear chart; no AS claim.

120s per stage/600s whole,2GiB; inherited field degree100/40000bits.
The original conics and original tensor are reconstructed, not sampled.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element,det


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));us=sp.Symbol('u');B=Field(us);u=B(us);h=u;t=u+1/u;T=t*t;n=t+1
    # ell=(h-1)^2/u,F=y/(h+1),with the cubic generator y.
    qraw=[t**4+2*t**3+t*t+8*t+24,4*t*(t*t+3*t+6),4*(2*t*t-1),-4*t*(t+1)]
    E=Algebra(B,[x/qraw[-1]for x in qraw]);y=E.generator;z=y/(h+1);one,zero=E.one,E.zero;ell0=(h-1)**2/u;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz')
    # Two original conics evaluated at S=(ell0-h^2*t*z+2*h^2*U)/((h-1)^2*(h+1)).
    # Keep U polynomial and perform a single exact linear elimination over E.
    def mul(a,b):
        c=[zero]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):c[i+j]+=x*y
        return c
    sc=[(E(ell0)-E(h*h*t)*z)/((h-1)**2*(h+1)),E(2*h*h/((h-1)**2*(h+1)))];polys=[]
    for co in old['source_conics_after_exact_content_divisions']:
        out=[zero]*3
        for (a,b,c),terms in co:
            scalar=sum((B(sp.Rational(x))*h**i*t**j for(i,j),x in terms),B.zero);poly=[one]
            for k in range(a):poly=mul(poly,sc)
            poly=[zero]*c+[x*z**b*scalar for x in poly]
            for j,x in enumerate(poly):out[j]+=x
        polys.append(out)
    a,b=polys;L=[b[2]*a[j]-a[2]*b[j]for j in range(2)];U=-L[0]/L[1];S=sc[0]+sc[1]*U
    assert all(not sum((c*U**j for j,c in enumerate(q)),zero)for q in polys)
    assert E((h-1)**2*(h+1))*S+E(h*h*t)*z-E(2*h*h)*U==E(ell0)
    print('M0_CUBIC_ORIGINAL_CONICS',time.monotonic()-start,'degrees',B.max_degrees,flush=True);signal.alarm(120)
    frame=old['pole_free_original_marker_plane'];values=[E(h),E(t),S,z,U]
    def ev(lit):
        out=zero
        for m,c in lit:
            term=E(B(sp.Rational(c)))
            for v,e in zip(values,m):
                if e:term*=v**e
            out+=term
        return out
    den=ev(frame['common_denominator']);v=[ev(c)/den for c in frame['top_coordinate_numerators']];assert v[4]==S and v[5]==z and E(t)*v[5]-v[6]==U
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*E(n)**int(m[0]+m[1])*E(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(text)*a for text,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];ii=E(B(sp.I));specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for i,row in enumerate(specs):
        for j,c in row:ff[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[i][4*a+b]=ii;ff[i][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];W=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)];co=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));Pi=one/P;assert P*Pi==one
    report={'status':'EXACT_M_ZERO_REMAINING_GLOBAL_PUNIT_CUBIC_ORIGINAL_TENSOR_NO_AS_CLAIM','normalization':'h=u,t=u+1/u,T=t^2,n=t+1,ell=(h-1)^2/u,F=y/(u+1);qraw is the cubic in y','cubic_raw_coefficients':[encode(c)for c in qraw],'q':[encode(c)for c in E.q],'linear_U_eliminant':[[encode(c)for c in x.values]for x in L],'linear_U_coefficient_inverse':[encode(c)for c in (one/L[1]).values],'S':[encode(c)for c in S.values],'F':[encode(c)for c in z.values],'U':[encode(c)for c in U.values],'top':[[encode(c)for c in a.values]for a in v],'P':[encode(c)for c in P.values],'P_inverse':[encode(c)for c in Pi.values],'both_original_conics_and_all256_cyclic_coefficients_exact':True,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.products}
    (ROOT/'work/first_I_diagonal_M_zero_remaining_cubic_tensor.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-start,'degrees',B.max_degrees,flush=True);return B,E,u,h,t,T,n,S,z,U,v,C,R,W,P,report


if __name__=='__main__':construct()

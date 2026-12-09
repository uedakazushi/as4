"""Global h1 top map before solving the quadratic:linear in(s,v11).

Only T andT-2 may occur in denominators.No root coefficient a is inverted.
The original auxiliary numerators are proved affine in(s,u),not sampled
for that fact.The two evaluations only extract the resulting linear map.
"""
import itertools
import sympy as sp
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_reflected_regular_points import archive


def coordinates(B,S):
    variable=B.parameters[0];T=B(variable);I=B(sp.I);u=-2*S+I*(S+B.one/2)
    G=NativeQuadraticFunctionField(B,T);t=G.generator
    data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')
    ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
    assert all(all(int(m[1])+int(m[2])<=1 for m in fmpq_mpoly(q,ac).to_dict())for q in data['auxiliary_numerators'])
    assert all(not m[1]and not m[2]for m in fmpq_mpoly(data['auxiliary_denominator'],ac).to_dict())
    def evaluate(text,context,values):
        out=G.zero
        for m,c in fmpq_mpoly(text,context).to_dict().items():
            term=G(sp.Rational(str(c)))
            for value,e in zip(values,m):
                if e:term*=value**int(e)
            out+=term
        return out
    values=[G.one,G(S),G(u)/t,G.one,G.one,t];den=evaluate(data['auxiliary_denominator'],ac,values)
    aux,g,j=[evaluate(q,ac,values)/den for q in data['auxiliary_numerators']]
    v=[G.zero for _ in range(12)];v[4],v[5],v[7],v[9],v[11]=G(S),G(u)/t,g,j,G.one
    v[1]=2*(-G(S)-G(u)+aux);v[3],v[6],v[8]=-G(S)-2*aux,G(u)-aux,aux
    coefficients=[[evaluate(q,pc,[G.one,G.one,t])for q in row]for row in data['linear_rows']]
    for pivot,row in zip(data['linear_solved_coordinates'],coefficients):v[pivot]=-sum((row[k]*v[k]for k in range(12)if k!=pivot),G.zero)/row[pivot]
    assert all(not sum((c*x for c,x in zip(row,v)),G.zero)for row in coefficients)
    b=[0,1,0,1,1,0,1,0,1,0,0,1];z=[t**(1-e)*x for e,x in zip(b,v)];assert all(not x.b for x in z)
    return[x.a for x in z]


def linear_frame(B):
    p=coordinates(B,B.zero);one=coordinates(B,B.one);q=[v-u for u,v in zip(p,one)]
    assert p[4]==0 and q[4]==1 and p[11]==1 and q[11]==0
    assert p[5]==B(sp.I)/2 and q[5]==-2+B(sp.I)
    for c in p+q:
        values=c.den.to_dict();den=fmpq_poly([values.get((j,),0)for j in range(max((m[0]for m in values),default=-1)+1)])
        for f in[fmpq_poly([0,1]),fmpq_poly([-2,1])]:
            while den.degree()>0 and not den%f:den=den//f
        assert den.degree()==0,'global top has a denominator outside T(T-2)'
    return p,q


def tensor(B,z):
    T=B(B.parameters[0]);I=B(sp.I);zero=B.zero
    data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1]
    C=[[zero for _ in range(12)]for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),data['global_kernel_numerator']):
        out=zero
        for k,text in enumerate(row):
            for m,c in fmpq_mpoly(text,pc).to_dict().items():
                exponent=int(m[2])+b[k]+fw[i]+fw[j];assert exponent%2==0
                out+=B(sp.Rational(str(c)))*T**(exponent//2)*z[k]
        C[i][j],C[j][i]=out,-out
    frame=[[zero for _ in range(16)]for _ in range(12)]
    specs=[[(1,B.one/2),(4,B.one/2)],[(3,B.one/2),(12,B.one/2)],[(7,T/2),(13,T/2),(0,-B.one)],[(11,B.one/2),(14,B.one/2)],[(15,T),(2,-B.one/2),(8,-B.one/2)],[(5,T),(10,B.one),(0,B.one),(2,B.one/2),(8,B.one/2),(6,T/2),(9,T/2)]]
    for i,row in enumerate(specs):
        for j,c in row:frame[i][j]=c
    gw=[0,1,0,1]
    for i,(a,bb)in enumerate(itertools.combinations(range(4),2),6):frame[i][4*a+bb]=T**((gw[a]+gw[bb]-fw[i])//2)*I;frame[i][4*bb+a]=-frame[i][4*a+bb]
    FC=[[sum((frame[i][a]*C[i][j]for i in range(12)if frame[i][a]),zero)for j in range(12)]for a in range(16)]
    W=[[sum((FC[a][j]*frame[j][bb]for j in range(12)if frame[j][bb]),zero)for bb in range(16)]for a in range(16)]
    return C,W,[[FC[a][j]for a in range(16)]for j in range(6)]


if __name__=='__main__':
    import signal,resource,time
    from first_I_tau_line_h1_quadratic_tensor import construct
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic()
    B,F,T,I,s,u,z,C,W,R=construct();p,q=linear_frame(B);assert all(F(a)+F(b)*s==v for a,b,v in zip(p,q,z))
    C0,W0,R0=tensor(B,p);C1,W1,R1=tensor(B,[a+b for a,b in zip(p,q)])
    for actual,low,high in[(C,C0,C1),(W,W0,W1),(R,R0,R1)]:assert all(F(a)+F(b-a)*s==v for ar,br,vr in zip(low,high,actual)for a,b,v in zip(ar,br,vr))
    print('GLOBAL_H1_HOMOGENEOUS_TOP_AND_ORIGINAL_TENSOR_FRAME_PASS',time.monotonic()-start,flush=True)

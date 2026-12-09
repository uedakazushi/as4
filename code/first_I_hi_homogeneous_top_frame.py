"""Original h=i top plane before solving either conic;no AS assertion."""
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_reflected_regular_points import archive


def coordinates(B,S,U):
    variable=B.parameters[0];T=B(variable);I=B(sp.I);u=U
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
    h=G(I)
    values=[h,G(S),G(u)/t,G.one,G.one,t];den=evaluate(data['auxiliary_denominator'],ac,values)
    aux,g,j=[evaluate(q,ac,values)/den for q in data['auxiliary_numerators']]
    v=[G.zero for _ in range(12)];v[4],v[5],v[7],v[9],v[11]=G(S),G(u)/t,g,j,G.one
    v[1]=2*h*((1-2*h)*G(S)-G(u)+aux);v[3],v[6],v[8]=(1-2*h)*G(S)-2*aux,G(u)-aux,h*aux
    coefficients=[[evaluate(q,pc,[G.one,G.one,t])for q in row]for row in data['linear_rows']]
    for pivot,row in zip(data['linear_solved_coordinates'],coefficients):v[pivot]=-sum((row[k]*v[k]for k in range(12)if k!=pivot),G.zero)/row[pivot]
    assert all(not sum((c*x for c,x in zip(row,v)),G.zero)for row in coefficients)
    b=[0,1,0,1,1,0,1,0,1,0,0,1];z=[t**(1-e)*x for e,x in zip(b,v)];assert all(not x.b for x in z)
    return[x.a for x in z]


def linear_frame(B):
    p=coordinates(B,B.zero,B.zero)
    s=[b-a for a,b in zip(p,coordinates(B,B.one,B.zero))]
    u=[b-a for a,b in zip(p,coordinates(B,B.zero,B.one))]
    assert p[4]==p[5]==0 and p[11]==1
    assert s[4]==1 and s[5]==s[11]==0
    assert u[5]==1 and u[4]==u[11]==0
    return p,s,u


if __name__=='__main__':
    import resource,signal,time
    from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic()
    B=GaussianMultivariateFunctionField(sp.Symbol('T'));p,s,u=linear_frame(B)
    print('HI_GLOBAL_ORIGINAL_TOP_PLANE_READY',time.monotonic()-start,flush=True)

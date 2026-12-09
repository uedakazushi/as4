"""Original homogeneous top plane for a declared cubic root h.

This uses the original auxiliary numerators before either conic is solved.
It does not change any adopted h=1 or h=i helper.
"""
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_reflected_regular_points import archive


def linear_frame(B,h):
    T=B(B.parameters[0]);h=B(h);assert (h-1)*(h*h+1)==0
    G=NativeQuadraticFunctionField(B,T);t=G.generator
    raw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
    assert all(all(m[1]+m[2]<=1 for m in fmpq_mpoly(q,ac).to_dict())for q in raw['auxiliary_numerators'])
    assert all(not m[1]and not m[2]for m in fmpq_mpoly(raw['auxiliary_denominator'],ac).to_dict())
    def evaluate(text,context,values):
        out=G.zero
        for m,c in fmpq_mpoly(text,context).to_dict().items():
            term=G(sp.Rational(str(c)))
            for value,e in zip(values,m):
                if e:term*=value**int(e)
            out+=term
        return out
    def point(S,U):
        hh=G(h);values=[hh,G(S),G(U)/t,G.one,G.one,t];den=evaluate(raw['auxiliary_denominator'],ac,values)
        aux,g,j=[evaluate(q,ac,values)/den for q in raw['auxiliary_numerators']];v=[G.zero]*12
        v[4],v[5],v[7],v[9],v[11]=G(S),G(U)/t,g,j,G.one
        v[1]=2*hh*((1-2*hh)*G(S)-G(U)+aux);v[3],v[6],v[8]=(1-2*hh)*G(S)-2*aux,G(U)-aux,hh*aux
        rows=[[evaluate(q,pc,[G.one,G.one,t])for q in row]for row in raw['linear_rows']]
        for pivot,row in zip(raw['linear_solved_coordinates'],rows):v[pivot]=-sum((row[k]*v[k]for k in range(12)if k!=pivot),G.zero)/row[pivot]
        assert all(not sum((c*x for c,x in zip(row,v)),G.zero)for row in rows)
        b=[0,1,0,1,1,0,1,0,1,0,0,1];z=[t**(1-e)*x for e,x in zip(b,v)];assert all(not x.b for x in z)
        return[x.a for x in z]
    p=point(B.zero,B.zero);s=[b-a for a,b in zip(p,point(B.one,B.zero))];u=[b-a for a,b in zip(p,point(B.zero,B.one))]
    for j,(a,b,c)in enumerate(zip(p,s,u)):
        assert (a,b,c)==({4:(B.zero,B.one,B.zero),5:(B.zero,B.zero,B.one),11:(B.one,B.zero,B.zero)}.get(j,(a,b,c)))
    # The original parameter h is recovered whenever the marked S is nonzero.
    for row,k in[(p,0),(s,1),(u,0)]:assert -(row[3]-row[4]+2*row[5]-2*row[6])==2*h*k
    return p,s,u

"""Original h=1 branch over QQ(i)(T)[k]/(k^2=T(T-4)(T-3)).

No completeness or AS conclusion is made by this construction helper.
All t-powers are removed by the actual original generator/top changes.
"""
import itertools
import sympy as sp
from flint import fmpq_mpoly_ctx, fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField, NativeQuadraticFunctionField, NativeQuadraticFraction
from first_I_reflected_regular_points import archive


def construct():
    variable = sp.Symbol('T')
    B = GaussianMultivariateFunctionField(variable)
    T0 = B(variable)
    F = NativeQuadraticFunctionField(B, T0*(T0-4)*(T0-3))
    T, ii, k = F(T0), F(B(sp.I)), F.generator
    a = -2*ii*(T*T+T*(-8-4*ii)+16+12*ii)
    b = -2*(T*T+T*(-4-2*ii)+4+8*ii)
    c = ii*(T*T-4*T+4*ii)/2
    assert b*b-4*a*c == 16*T*(T-4)*(T-3)
    s = (-b+4*k)/(2*a)
    u = -2*s+ii*(s+F.one/2)
    assert not (a*s*s+b*s+c)
    assert not (20*s*s+16*s*u+4*s+4*u*u+1)
    assert not (-4*s*s*T*T+24*s*s*T-2*s*u*T*T+16*s*u*T+8*u*u+u*T*T-4*u*T)
    G = NativeQuadraticFunctionField(F, T)
    t = G.generator
    lift = lambda value: NativeQuadraticFraction(G,F(value),F.zero)
    data = archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')
    def evaluate(text, context, values, field):
        out = field.zero
        for m, coefficient in fmpq_mpoly(text, context).to_dict().items():
            term = field(sp.Rational(str(coefficient)))
            for v, exponent in zip(values, m):
                if exponent: term *= v**int(exponent)
            out += term
        return out
    qc = fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
    assert all(not evaluate(q,qc,[lift(s),lift(u)/t,G.one,G.one,t],G) for q in data['quadrics'])
    ac = fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'))
    values = [G.one,lift(s),lift(u)/t,G.one,G.one,t]
    denominator = evaluate(data['auxiliary_denominator'],ac,values,G)
    aux,g,j = [evaluate(q,ac,values,G)/denominator for q in data['auxiliary_numerators']]
    v = [G.zero for _ in range(12)]
    v[4],v[5],v[7],v[9],v[11] = lift(s),lift(u)/t,g,j,G.one
    v[1] = 2*(-lift(s)-lift(u)+aux)
    v[3],v[6],v[8] = -lift(s)-2*aux,lift(u)-aux,aux
    pc = fmpq_mpoly_ctx.get(('x','y','t'))
    for pivot,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
        coefficients = [evaluate(q,pc,[G.one,G.one,t],G) for q in row]
        v[pivot] = -sum((coefficients[j]*v[j] for j in range(12) if j != pivot),G.zero)/coefficients[pivot]
    weights = [0,1,0,1,1,0,1,0,1,0,0,1]
    z = [t**(1-e)*entry for e,entry in zip(weights,v)]
    assert all(not entry.b for entry in z)
    z = [entry.a for entry in z]
    assert z[4] == s and z[5] == u and z[11] == 1
    fw = [1,1,0,1,0,0,1,0,1,1,0,1]
    C = [[F.zero for _ in range(12)] for _ in range(12)]
    for (i,j),row in zip(itertools.combinations(range(12),2),data['global_kernel_numerator']):
        out = F.zero
        for index,text in enumerate(row):
            for m,coefficient in fmpq_mpoly(text,pc).to_dict().items():
                power = int(m[2])+weights[index]+fw[i]+fw[j]
                assert power%2 == 0
                out += F(sp.Rational(str(coefficient)))*T**(power//2)*z[index]
        C[i][j],C[j][i] = out,-out
    frame = [[F.zero for _ in range(16)] for _ in range(12)]
    specs = [[(1,F.one/2),(4,F.one/2)],[(3,F.one/2),(12,F.one/2)],[(7,T/2),(13,T/2),(0,-F.one)],[(11,F.one/2),(14,F.one/2)],[(15,T),(2,-F.one/2),(8,-F.one/2)],[(5,T),(10,F.one),(0,F.one),(2,F.one/2),(8,F.one/2),(6,T/2),(9,T/2)]]
    for i,row in enumerate(specs):
        for j,coefficient in row: frame[i][j] = coefficient
    gw = [0,1,0,1]
    for i,(a,b) in enumerate(itertools.combinations(range(4),2),6):
        frame[i][4*a+b] = T**((gw[a]+gw[b]-fw[i])//2)*ii
        frame[i][4*b+a] = -frame[i][4*a+b]
    FC = [[sum((frame[i][a]*C[i][j] for i in range(12) if frame[i][a]),F.zero) for j in range(12)] for a in range(16)]
    W = [[sum((FC[a][j]*frame[j][b] for j in range(12) if frame[j][b]),F.zero) for b in range(16)] for a in range(16)]
    R = [[FC[a][j] for a in range(16)] for j in range(6)]
    return B,F,T,ii,s,u,z,C,W,R


if __name__ == '__main__':
    import resource,signal,time
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    start=time.monotonic()
    B,F,T,ii,s,u,z,C,W,R=construct()
    print('ORIGINAL_H1_QUADRATIC_TENSOR_READY',time.monotonic()-start,flush=True)
    for n,entry in enumerate(z):
        print('z',n,'a',entry.a,'b',entry.b,flush=True)

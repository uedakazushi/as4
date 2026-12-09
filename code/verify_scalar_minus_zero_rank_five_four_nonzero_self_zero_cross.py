"""Necessary mixed and square coefficients at nonzero self and zero cross pairing."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0
from verify_scalar_minus_zero_rank_five_complement_rank_one import R,beta,gamma,f,k,o,r,t,u
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot
from verify_scalar_minus_zero_rank_five_three_generic_regular import determinant

support = {f:1,o:1,r:1,t:0}
ep = E
cp = C.subs(support,simultaneous=True)
last = h.col_join(sp.Matrix([s0])).subs(support,simultaneous=True)
shift = ep.inv()*ep.T
step = ep.inv()*cp


def factor_moment():
    seq = [sp.eye(5)[:,4],ep.inv()*last]
    for _ in range(3):
        seq.append((shift*seq[-2]+step*seq[-1]).applyfunc(sp.factor))
    moment = (seq[0].T*ep*seq[4]-seq[3].T*ep*seq[1])[0]
    expected = 4*(gamma-R**2*beta)*(gamma-R**2*k**2*beta)/(R**3*(R-1))
    relation = (gamma*u**2+2*(R-1)*k)*beta-(R-1)**2-2*(R-1)*gamma/R
    quotient = sp.factor((moment-expected)/relation)
    # No mixed coefficient, square coefficient or parameter difference is inverted.
    den = sp.denom(quotient)
    for factor,power in sp.factor_list(den)[1]:
        assert factor in (u,R,R-1)
    assert sp.cancel(moment-expected-quotient*relation)==0


def trace_obstruction():
    lam = sp.Symbol("lam")
    F = GaussianMultivariateFunctionField(R,u,lam)
    ratio,self_value,L = [F.from_sympy(v) for v in (R,u,lam)]
    one,zero = F.one,F.zero
    mixed = ratio-ratio*self_value*(L-one/L)/2
    bp = L*(ratio-1)/(ratio*self_value)
    gp = ratio**2*bp
    mixed_vector = [one,mixed,one,one]
    params = (ratio,mixed,bp,gp,self_value)
    def evaluate(expr):
        def poly(part):
            value = zero
            for powers,c in sp.Poly(part,R,k,beta,gamma,u).terms():
                term = F.from_sympy(c)
                for symbol,power in zip(params,powers):
                    term = term*symbol**power
                value = value+term
            return value
        num,den = sp.fraction(sp.factor(expr))
        return poly(num)/poly(den)
    def matrix(M):
        return [[evaluate(e) for e in row] for row in M.tolist()]
    def apply(M,x):
        return [dot(row,x) for row in M]
    E0,K,N = matrix(ep),matrix(shift),matrix(step)
    col = [row[0] for row in matrix(last)]
    seq = [[zero]*4+[one],[row[0] for row in matrix(ep.inv()*last)]]
    for _ in range(3):
        seq.append([a+b for a,b in zip(apply(K,seq[-2]),apply(N,seq[-1]))])
    X = [row[:4] for row in seq[1:4]]
    Y = []
    for j in range(1,4):
        target = apply(E0,seq[j+1])
        common = dot(mixed_vector,seq[j][:4])/self_value
        Y.append([target[i]+mixed_vector[i]*common-col[i]*seq[j][4] for i in range(4)])
    assert all(not (row[0]/ratio+row[1]) for row in X)
    first,_,third,fourth = zip(*X)
    target0,target1,_,_ = zip(*Y)
    def detcols(*cols):
        return determinant(list(map(list,zip(*cols))),F)
    pivot = detcols(first,third,fourth)
    target = -2*L**5*(ratio-1)**4*(mixed-1)*(mixed+1)**2/(ratio**2*self_value**4)
    assert pivot==target
    assert detcols(first,third,target0)-detcols(first,target1,fourth)==pivot*(mixed-1)/self_value


if __name__=="__main__":
    factor_moment()
    trace_obstruction()
    print("PASS: zero cross forces mixed invariant plus or minus one and gamma = R^2 beta")

"""Complete the remaining second-net charts of the square-containing pencil flag."""
from functools import lru_cache
from itertools import combinations

import sympy as S
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring

from scalar_quarter_fixed_projection_kernel import PAIRS,RIGHT,LEFT,REVLEFT
from scalar_quarter_nonuniform_square_flag import (Y,fixed_pfaffians,parameter_pfaffians,
                                                   unit_rank_check,ring_input,singular_reduction)
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES


def plane_at_infinity(t,eta):
    a,b,c,d=Y
    return [a**2,a*d,a*(c-t*b),b*c,d*(b-c),d**2+eta*a*b]


def graph_kernel(t):
    quadrics=plane_at_infinity(t,1)
    frame=S.Matrix.hstack(*[tensor_quad(q) for q in quadrics],*[S.I*q for q in WEDGES])
    tensor=S.Matrix.hstack(*[S.kronecker_product(frame[:,j],frame[:,k])
                             -S.kronecker_product(frame[:,k],frame[:,j]) for j,k in PAIRS])
    twisted=tensor[RIGHT,:]+S.I*tensor
    rational=twisted.applyfunc(S.re)
    assert (twisted-rational+S.I*rational[REVLEFT,:]).applyfunc(S.expand)==S.zeros(256,66)
    base=S.QQ.poly_ring(t)
    matrix=DomainMatrix.from_Matrix(rational).convert_to(base).to_sparse()
    rows=[40,105,125,190,123,111,126,8,12,20,22,26,37,25,38,41,43,58,
          46,60,63,91,107,109,103,110,122,127,191,31,36,14,16,44,53,61,
          62,9,77,71,30,45,54,57,39,78,18,47,50,52,59,55,49,7]
    free=[6,7,16,17,26,45,49,52,56,59,61,62]
    pivots=[j for j in range(66) if j not in free]
    square=matrix.extract(rows,pivots)
    assert S.factor(base.to_sympy(square.det()))==3*t**3*(t-1)/67108864
    numerator,denominator=square.solve_den(-matrix.extract(rows,free))
    K=S.zeros(66,12)
    solved=numerator.to_Matrix().applyfunc(lambda c:S.cancel(c/base.to_sympy(denominator)))
    for j,row in enumerate(pivots):
        K[row,:]=solved[j,:]
    for j,row in enumerate(free):
        K[row,j]=1
    for j in range(12):
        denom=S.lcm_list([S.denom(c) for c in K[:,j]])
        div=S.Poly(denom,t,domain=S.QQ)
        assert (S.Poly(t*(t-1),t,domain=S.QQ)**max(1,div.degree())).rem(div).is_zero
        K[:,j]=K[:,j].applyfunc(lambda c:S.cancel(c*denom))
    assert (rational*K).applyfunc(S.expand)==S.zeros(256,12)
    assert ((tensor+S.I*tensor[LEFT,:])*K).applyfunc(S.expand)==S.zeros(256,12)
    return K


def mixed_graph():
    t=S.Symbol("t",real=True)
    K=graph_kernel(t)
    symbols=S.symbols("v:12")
    ctx,T,*v=ring([t,*symbols],S.QQ)
    C=[[ctx.zero for _ in range(12)] for _ in range(12)]
    for n,(j,k) in enumerate(PAIRS):
        C[j][k]=sum((ctx.from_expr(K[n,h])*v[h] for h in range(12)),ctx.zero)
        C[k][j]=-C[j][k]

    @lru_cache(None)
    def pf(idx):
        if not idx:
            return ctx.one
        return sum(((-1)**(j-1)*C[idx[0]][idx[j]]*pf(idx[1:j]+idx[j+1:])
                    for j in range(1,len(idx))),ctx.zero)
    one=pf((1,2,3,4,5,7,10,11))
    two=pf((1,2,3,5,8,9,10,11))
    assert one==-128*T*v[6]**2*v[9]**2*(T-1)**2
    assert two==-64*T*v[6]**3*(T-1)*(T*v[6]+T*v[9]-v[9])
    linear=v[10]+v[11]+v[5]
    three=pf((0,1,2,3,4,6,9,11)).compose(v[6],ctx.zero)
    assert three==-64*v[9]**3*(T-1)**2*linear
    P=pf(tuple(range(6))).compose(v[6],ctx.zero)
    assert not P.rem(linear)
    P=P.compose(v[9],ctx.zero)
    equations=[pf(tuple(range(6))+e).compose([(v[6],ctx.zero),(v[9],ctx.zero)])
               for e in combinations(range(6,12),2)]
    payload=[ring_input(q) for q in equations if q]
    payload.append("sat*t*(t-1)*("+ring_input(P)+")-1")
    singular_reduction(["ring R=0,("+",".join(map(str,symbols))+",t,sat),dp;",
                        "ideal Q="+",".join(payload)+";","ideal G=slimgb(Q);",
                        'if(reduce(1,G)==0){print("UNIT");}'],"UNIT")


def check():
    a,b,c,d=Y
    t=S.Symbol("t",real=True)
    _,pf,_=parameter_pfaffians(plane_at_infinity(t,0),t)
    assert not pf
    mixed_graph()
    fixed=[[a**2,a*(b-d),a*(c-d),b*c,d*(b-c),d**2]]
    for eta in (0,1):
        fixed.append(plane_at_infinity(0,eta))
    for u,v in ((0,0),(1,0),(0,1)):
        fixed.append([a**2,a*d,a*(c-b),b*c,d*(b-c)+u*a*b,d**2+v*a*b])
    for qs in fixed:
        unit_rank_check(*fixed_pfaffians(qs))
    print("PASS: every other second-net square flag is empty; the only square-flag objects are A_L")


if __name__=="__main__":
    check()

#!/usr/bin/env python3
"""Actual hi tensor over the proved genus2 coefficient field.

This changes the mathematical input field,not any stopped driver's gates.
600s/2GiB,one million products,all stored coordinates degree100/40000bits.
"""
import itertools,resource,signal,time
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_reflected_regular_points import archive
from first_I_hi_quartic_coefficient_algebra import decode_field
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor
from bounded_quadratic_function_tower import Budget,Field,Fraction


def construct():
    signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();r,Tvar=sp.symbols('r T');B=GaussianMultivariateFunctionField(r);data=archive('certificates/first_I_hi_genus2_coefficient_curve.json.gz')['fresh_original_node_projection_and_both_native_pullbacks'];Delta=sp.sympify(data['hyperelliptic_square_Delta'],locals={'r':r});budget=Budget();F=Field(B,B(Delta),budget)
    dec=lambda c:Fraction(F,decode_field(B,c[0]),decode_field(B,c[1]));T,S,U=[dec(data['original_T_S_U_in_quadratic_field'][k])for k in['T','S','U']];ii=F(B(sp.I));BT=GaussianMultivariateFunctionField(Tvar);p,ps,pu=linear_frame(BT);C0,W0,R0=tensor(BT,p);Cs,Ws,Rs=tensor(BT,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(BT,[a+b for a,b in zip(p,pu)]);cache={};powers={0:F.one}
    def tp(n):
        if n not in powers:powers[n]=T**n
        return powers[n]
    def ev(c):
        key=(str(c.real),str(c.imag),str(c.den))
        if key in cache:return cache[key]
        def poly(p):return sum((F(B(sp.Rational(str(a))))*tp(int(m[0]))for m,a in p.to_dict().items()),F.zero)
        value=(poly(c.real)+ii*poly(c.imag))/poly(c.den);cache[key]=value;return value
    special=lambda A,D,E:[[ev(a)+ev(b-a)*S+ev(c-a)*U for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)]
    WP,RP=special(W0,Ws,Wu),special(R0,Rs,Ru)
    # Same opposite hand as the retained37-adic hi seed and stopped quartic
    # geometry;the new input field is the independently proved node model.
    R=[[row[4*j+i]for i in range(4)for j in range(4)]for row in RP];W=[[F.zero for _ in range(16)]for _ in range(16)]
    for word in itertools.product(range(4),repeat=4):rev=word[::-1];W[4*word[0]+word[1]][4*word[2]+word[3]]=-WP[4*rev[0]+rev[1]][4*rev[2]+rev[3]]
    print('HI_HYPERELLIPTIC_ACTUAL_TENSOR_POSITIVE','products',budget.products,'maxdegree',budget.maxdegree,'seconds',time.monotonic()-start,flush=True)
    return B,F,T,S,U,W,R,budget


if __name__=='__main__':construct()

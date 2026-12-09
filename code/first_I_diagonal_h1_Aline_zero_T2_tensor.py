"""Actual two infinity T2 algebras over QQ(i,sqrt2),not a finite reduction."""
import sympy as sp
from first_I_diagonal_h1_Aline_zero_quadratic_tensors import construct as family
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField


def construct(Wvalue):
    assert Wvalue in(-6,18);B,F,E,t,tt,n,xi,rho,v,C,W,R,P,old=family('infinity');KB=Field(sp.Symbol('dummy'));K=NativeQuadraticFunctionField(KB,KB(2));s=K.generator;im=K(KB(sp.I));cr=im*s;xr=(1 if Wvalue==18 else-1)*im*s
    def leaf(c):
        def poly(p):return sum((K(KB(str(a)))*s**int(m[0])for m,a in p.to_dict().items()),K.zero)
        return(poly(c.real)+im*poly(c.imag))/poly(c.den)
    def evF(c):return leaf(c.a)+xr*leaf(c.b)
    def ev(c):return evF(c.a)+cr*evF(c.b)
    RR=[[ev(c)for c in row]for row in R];WW=[[ev(c)for c in row]for row in W];PP=ev(P);assert PP and PP.norm();return KB,K,s,im,RR,WW,PP

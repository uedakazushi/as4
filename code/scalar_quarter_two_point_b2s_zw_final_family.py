"""Homogeneous coefficients of the surviving B2s zw cyclic tensors."""
import sympy as sp

from scalar_quarter_two_point_b2s_word_model import A, B, phases


def family(p, b):
    p,b = map(sp.sympify,(p,b))
    i = sp.I
    values = [
        -(b-p)**2/2,p,0,1,
        -i*p*(b-i*p)*(b+(-2+i)*p)/2,
        p*(b+i*p)*(b+(-2-i)*p)/2,
        -(1+i)*(b*b+b*p-(1+i)*p*p)/2,
        -i*(b+2*p)*(b*b+p*p)/2,
        -(1+i)*(b+2*p)*(i*b+p)/2,
        -i*(b+2*p),
        i*(b+p)*(5*b**4+b**3*p-9*b*b*p*p+13*b*p**3-6*p**4)/4,
        -i*(2*b**4+2*b**3*p-5*b*b*p*p+4*b*p**3+3*p**4)/2,
    ]
    return dict(zip(phases,values)) | {A:-p*(b+p),B:b}

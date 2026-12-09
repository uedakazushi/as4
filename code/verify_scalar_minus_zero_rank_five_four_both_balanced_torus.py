"""Laurent coordinates and all exchanges on the ordinary balanced conics."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import (
    A,B,J,Jp,K,R,a,b,c,d,eta,g,general,h,i,k,l,m,p,q,time_squared,
)

slope,Z = sp.symbols("w Z",nonzero=True)
slope2 = A/(2*B)
height = (R-1)**2/(4*time_squared)
center = 2*K*(R**2+1)*height/(B*(R**2-1))
product = -J*Jp/(4*B**2*(R+1)**2*time_squared)
half = sp.Rational(1,2)


def identities():
    assert sp.factor(center**2+slope2*height-product)==0
    conic,graph = general()
    n = d-half
    v = i-eta/2-center
    assert sp.factor(conic+2*B*(v**2-slope2*n**2-product))==0
    assert sp.factor(graph[c]-q/2-(i-eta/2)/slope2)==0
    # Inverses before specialization work over a Laurent ring with a free
    # invertible slope. No parameter of the base is divided out here.
    n0 = (Z-product/Z)/(2*slope)
    v0 = (Z+product/Z)/2
    assert sp.cancel(v0+slope*n0-Z)==0
    assert sp.cancel(v0-slope*n0-product/Z)==0
    assert sp.cancel(v0**2-slope**2*n0**2-product)==0

    coords = (a,b,c,d,g,i,l,m,p)
    row = {k:1/k,q:k*q}
    column = {R:1/R,k:1/k,q:eta}
    row_coeff = (k*l,m,k*c,d,p/k,i/k,k*a,b,g/k)
    col_coeff = (g/k,b/k,i,d,a/k,c,k*p,k*m,k*l)
    graph = {key:sp.factor(w) for key,w in graph.items()}
    for action,square,scale,coeff in [
        (row,slope2/k**2,1/k,row_coeff),(column,1/slope2,1/slope2,col_coeff),
    ]:
        assert sp.factor(slope2.xreplace(action)-square)==0
        assert sp.factor(product.xreplace(action)-product*scale**2)==0
        assert sp.factor(center.xreplace(action)-center*scale)==0
        direct = {key:sp.factor(expr.xreplace(graph)) for key,expr in zip(coords,coeff)}
        replace = {**action,i:direct[i],d:direct[d]}
        for key,w in graph.items():
            assert sp.factor(w.xreplace(replace)-direct[key])==0
        assert sp.factor(v.xreplace(replace)-scale*v)==0


def equal_mixed():
    S,U = sp.symbols("S U",nonzero=True)
    inputs = {k:1,q:1+S}
    assert sp.factor(time_squared.xreplace(inputs)+(R-1)**2/(R*S)**2)==0
    for w,target in [(slope2,R**2),(product,R**6*S**2/(R**2-1)**2)]:
        assert sp.factor(w.xreplace(inputs)-target)==0
    factor = R**3*S/(R**2-1)
    n = sp.factor((factor*U-product.xreplace(inputs)/(factor*U))/(2*R))
    iv = sp.factor((eta/2+center).xreplace(inputs)+factor*(U+1/U)/2)
    assert sp.cancel(n-R**2*S*(U-1/U)/(2*(R**2-1)))==0
    assert sp.cancel(iv-half+R**4*S/(R**2-1)-factor*(U+1/U)/2)==0


if __name__=="__main__":
    identities()
    equal_mixed()
    print("PASS: Laurent chart, full graph covariance, three torus exchanges and both equal-mixed sheets")

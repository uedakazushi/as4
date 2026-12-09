"""Quantum degeneration of a binary quadratic derivation with a shear Ore letter."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


def relations():
    a, b, h, j, k = sp.symbols("a b h j k")
    words = sp.eye(16)
    def w(x, y):
        return words[:, 4*x+y]
    x, y, z, t = range(4)
    r = sp.Matrix.hstack(
        w(y,z)-w(z,y), w(x,y)-w(y,x)-a*w(y,y)-w(z,z),
        w(x,z)-w(z,x)+b*w(y,y)+(2*a-1)*w(y,z),
        w(t,y)-h*w(y,t), w(t,z)-h*w(z,t),
        w(t,x)-h*(w(x,t)+j*w(y,t)+k*w(z,t)))
    return r, {a:2, b:3, h:5, j:7, k:11}


def quantum_limit():
    s,c,d,f,h,j,k = sp.symbols("s c d f h j k")
    u,v,x,t = sp.eye(4).columnspace()
    w = u+v+s*x
    def pair(a,b):
        return sp.kronecker_product(a,b)
    def skew(a,b,q):
        return pair(a,b)-q*pair(b,a)
    r = skew(v,u,1+s*c)
    first = (skew(w,u,1+s*d)-r)/s
    second = (skew(w,v,1+s*f)+(1+s*f)*r)/s
    tu, tv = skew(t,u,h*(1-s*j)), skew(t,v,h*(1-s*k))
    tx = (skew(t,w,h)-tu-tv)/s
    rows = [v.applyfunc(sp.cancel).subs(s,0) for v in (r,first,second,tu,tv,tx)]
    assert rows == [skew(v,u,1),skew(x,u,1)-d*pair(u,u)-(d-c)*pair(u,v),
                    skew(x,v,1)-f*pair(v,v)-(f+c)*pair(u,v),
                    skew(t,u,h),skew(t,v,h),skew(t,x,h)-h*(j*pair(u,t)+k*pair(v,t))]
    assert sp.Matrix.hstack(*rows).rank() == 6


if __name__ == "__main__":
    quantum_limit()
    r, point = relations()
    check_tangent("binary derivation and Ore shear", r, point, (44,42,12,5,17), field=sp.QQ)

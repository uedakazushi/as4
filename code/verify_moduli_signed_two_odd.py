'''Two odd relations for the true sign involution: tangent ranks and three pencil limits.'''
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_moduli_nil22_retwists import theta_ranks


PRIME = 97
IMAGINARY_UNIT = 22
assert (IMAGINARY_UNIT**2+1) % PRIME == 0


def word(i,j):
    return s.eye(16)[:,4*i+j]


def symmetric(i,j):
    return word(i,j)+word(j,i)


def commutator(i,j):
    return word(i,j)-word(j,i)


x,y,z,w = range(4)
X,Y,Z,W = (word(i,i) for i in range(4))


def ss(C,D,E):
    plane_form = X+C*symmetric(x,y)+Y
    return [commutator(x,y),2*plane_form+Z+W,Z-W,
            symmetric(x,y)+D*(Z+W)+E*symmetric(z,w),
            word(x,z)+word(w,x),word(y,w)+word(z,y)]


def ds1(t):
    return [X-Y,2*commutator(x,y)-commutator(z,w),symmetric(z,w),
            X+Y-2*(Z+t*W),word(x,z)-word(z,y),word(y,w)+word(w,x)]


def ds2(t):
    return [X-word(w,z),Y-word(z,w),IMAGINARY_UNIT*word(x,y)-word(y,x),
            Z+t*symmetric(z,w)+(1+t*t)*W,word(x,z)-word(z,y),word(y,w)+word(w,x)]


def td(b,A,d):
    return [commutator(x,y),A*X+Y-b*Z,symmetric(z,w),d*Z+W-b*X,
            word(x,z)-b*word(z,x),word(x,w)+word(y,z)+b*(word(w,x)-word(z,y))]


def sep():
    F = pure(1,s.Rational(1,2),0)
    G = -s.kronecker_product(s.diag(1,-1),s.eye(2))*s.eye(4)[:,[0,2,1,3]]
    U = s.Matrix.hstack(*(word(i,j) for i in (x,y) for j in (x,y)))
    V = s.Matrix.hstack(*(word(i,j) for i in (z,w) for j in (z,w)))
    even = U*F+V*G.T
    return [2*even[:,i] for i in range(4)]+[word(x,z)+word(y,w),word(z,x)-word(w,y)]


def adjacent(h):
    eye=s.eye(4)
    cross=eye[:,[0,3]]*h*eye[:,[1,2]].T
    return s.Matrix(4,4,lambda m,n:-cross[2*(m%2)+n//2,2*(m//2)+n%2])


def pure(a,b,c):
    return s.Matrix([[0,a,-a,1],[a,c,-1,b],[-a,-1,-c,-b],[1,b,-b,0]])


def square_mod(poly,c,c2):
    return s.cancel(s.rem(poly,c**2-c2,c))


def invertible_limits():
    t,a,c=s.symbols("s a c")
    # The rank-three diagonal secant.
    g=adjacent(s.Matrix([[1,t],[t,1+t*t]]))
    f=pure(a*t,a*t*(1+t*t),c)
    c2=(1+2*t*t)*(2*a*a*t*t-1/(1+t*t))
    det=square_mod(f.det(),c,c2)
    def limit(value):
        reduced=s.cancel(square_mod(value,c,c2)/det)
        assert s.denom(reduced).subs(t,0)!=0
        return s.factor(reduced.subs({t:0,c:s.I}))
    v=(g.T*f.adjugate()*g).applyfunc(limit)
    correction=s.zeros(4)
    correction[1,2]=correction[2,1]=1
    q=(v-correction).applyfunc(s.factor)
    assert q.rank()==1 and q[:,1]==q[:,2]
    assert s.factor(q[1,1]+2*a*a/(1+2*a*a))==0
    assert s.factor(q[0,3]-1/(1+2*a*a))==0
    # The separated full-rank pair.
    b=-s.Rational(3,4)
    c2=(2+t*t)*(2*b*b-1/(1+t*t))
    assert c2.subs(t,0)==s.Rational(1,4)
    f0=pure(b,b,-s.Rational(1,2))
    two=s.Matrix([[1,1],[1,-1]])
    four=s.kronecker_product(two,two)
    assert four*f0*four.T/4==pure(1,s.Rational(1,2),0)
    g0=adjacent(s.ones(2))
    expected=-s.kronecker_product(s.diag(1,-1),s.eye(2))*s.eye(4)[:,[0,2,1,3]]
    assert four*g0*four.T/4==expected and expected.det()!=0


def tangent_limit():
    t,a,d=s.symbols('s A d',nonzero=True)
    for b in (1,-1):
        r2=-4*b*t*t
        C=-1+2*a*t*t
        first=s.Matrix([2*(1+C),2*t*t*(1-C),r2,r2*t*t])/(4*t*t)
        second=s.Matrix([1,-t*t,-b*d,-b])
        assert first.applyfunc(lambda v:s.cancel(v).subs(t,0))==s.Matrix([a,1,-b,0])
        assert second.subs(t,0)==s.Matrix([1,0,-b*d,-b])


def main():
    tests=((sep,(),43),(ss,(2,3,5),42),(ds1,(2,),44),(ds2,(3,),43),
           (td,(1,2,3),42),(td,(-1,2,3),42))
    for fn,params,rank in tests:
        m=s.Matrix.hstack(*fn(*params))
        assert theta_ranks(DomainMatrix.from_Matrix(m).convert_to(s.GF(PRIME)))==(44,rank)
    invertible_limits()
    tangent_limit()
    print('PASS six sign-involution tangent ranks and all three pencil limits.')


if __name__=="__main__":
    main()

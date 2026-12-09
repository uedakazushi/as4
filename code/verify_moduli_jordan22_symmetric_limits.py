"""Ordinary S1 relations as an exchange and a shear of two equal Jordan planes."""
import sympy as sp
from moduli_tangent import relation_matrix
from verify_quadruple31_quarter import coordinate_basis


def comm(i,j,tail=None):
    return {(i,j):1,(j,i):-1,**(tail or {})}


def first():
    z = sp.symbols("z", nonzero=True)
    t = -z**2
    quarter = sp.Rational(1,4)
    basis, _ = coordinate_basis((2,2), 1)
    coords = {0:1,7:t*t,13:1,15:t,16:1,24:t*t}
    top = basis*sp.Matrix([coords.get(i,0) for i in range(basis.cols)])
    unipotent = sp.eye(4)
    unipotent[0,1] = unipotent[2,3] = -quarter
    sign = sp.diag(1,1,-1,-1)
    flat = sp.kronecker_product(sp.eye(4),unipotent*sign)*top.reshape(16,16)

    # Columns give X,U,Y,V in the coordinates a,u,b,c, with swap induced by sign.
    frame = sp.Matrix([[1,0,1,0],[0,1,0,1],[z,0,-z,0],[0,z,0,-z]])
    assert sign*frame == frame[:,[2,3,0,1]]
    # Take the inverse shear on slot two. Its inverse is the desired marking.
    p, q = t-quarter, -t-quarter
    shift = sp.eye(4)
    shift[0,1] = shift[2,3] = -q
    fixed = sp.kronecker_product(frame.inv(),shift*frame.inv())*flat
    rel = relation_matrix([
        comm(1,0,{(0,0):q-p}), comm(3,2,{(2,2):q-p}),
        comm(0,2), comm(0,3), comm(1,2), comm(1,3),
    ])
    rows = [4,14,2,3,6,7]
    assert rel[rows,:] == sp.eye(6)
    assert (fixed-rel*fixed[rows,:]).applyfunc(sp.expand).is_zero_matrix
    assert fixed[rows,:].subs(z,1).rank() == 6

    # Finite difference version of the equal shears of the two Jordan planes.
    e,h,s,a,u = sp.symbols("e h s a u")
    eigen = u+s*a/e
    moved = (1-e*h/s)*u-h*a
    assert sp.expand(moved+s*a/e-(1-e*h/s)*eigen) == 0
    # The four mixed relations after exchange have equal coefficients on each parity.
    # Before the twist the mixed scalars are r,1,1,r, with r the plane parameter.
    r,m = sp.symbols("r m", nonzero=True)
    quantum = relation_matrix([
        comm(0,2), comm(1,3),
        {(1,0):1,(0,1):-r}, comm(1,2),
        comm(3,0), {(3,2):1,(2,3):-r},
    ])
    swap = sp.eye(4)[:,[2,3,0,1]]
    second = swap*sp.diag(1,1/m,1,1/m)
    twisted = sp.kronecker_product(sp.eye(4),second)*quantum
    for col,(l,k) in enumerate(((0,0),(0,1),(1,0),(1,1)), start=2):
        upper,lower=(1,3)[l],(0,2)[k]
        assert twisted[4*upper+(2,0)[k],col] == 1
        assert twisted[4*lower+(3,1)[l],col] == -(r if k==l else 1)/m



def second():
    t,e = sp.symbols("t e")
    A,q = 1-e/4,-1+e*t
    D,H = 2*e*t*A,e
    a,u,b,c = sp.eye(4).columnspace()
    z,w = a+e*u,b+e*c
    prod = sp.kronecker_product
    rows = [8,4,6,12,14,13]
    family = sp.Matrix.hstack(
        prod(b,a)+prod(a,b), prod(z,a)-A*prod(a,z),
        prod(z,b)-A*q*prod(b,z)-D*prod(a,w),
        prod(w,a)+A*prod(a,w), prod(w,b)+A/q*prod(b,w)-H*prod(a,z),
        prod(w,z)-q*prod(z,w))
    coeff = family[rows,:]
    assert sp.factor(coeff.det()/e**6) in (1,-1)
    lifted = (family*coeff.inv()).applyfunc(sp.cancel)
    limit = lifted.subs(e,0)
    assert limit[rows,:] == sp.eye(6)
    basis,_ = coordinate_basis((2,2),1)
    coords = {0:1,12:t,13:1,15:t,16:1}
    top = basis*sp.Matrix([coords.get(i,0) for i in range(basis.cols)])
    shift = sp.eye(4)
    shift[0,1] = shift[2,3] = -sp.Rational(1,4)
    gram = sp.kronecker_product(sp.eye(4),shift)*top.reshape(16,16)
    assert (gram-limit*gram[rows,:]).applyfunc(sp.expand).is_zero_matrix

    # Normalized (BM) matrices; multiply the mixed graph by 1/A with a plane twist.
    A,d,D,H=sp.symbols("A d D H", nonzero=True)
    q=-d**2
    Q=sp.Matrix([[0,1],[1,0]])
    P=sp.Matrix([[0,-q],[1,0]])
    J=sp.Matrix([[0,1],[-1,0]])
    T=sp.Matrix([[A,0,0,H],[0,-A,D,0],[0,0,A*q,0],[0,0,0,-A/q]])
    M=T*prod(Q,P.T)*prod(J,J)/(A*d)
    L=prod(Q.T*J.inv(),P*J.inv())/d
    expected=sp.diag(1/d,d,d,1/d)
    expected[0,3],expected[1,2] = -H*q/(A*d),-D/(A*d)
    assert M==expected and L==sp.diag(d,-1/d,-d,1/d)
    # The sigma-derivation on the quantum three-space annihilates its three relations.
    # Normal order a,z,w.  Images sigma and delta are recorded by coefficient and word.
    A,q,D,H = sp.symbols("A q D H",nonzero=True)
    mult = {"za":A,"wa":-A,"wz":q}
    sig = {"a":-1,"z":1/(A*q),"w":-q/A}
    delta = {"a":(0,""),"z":(-D/(A*q),"aw"),"w":(q*H/A,"az")}
    def norm(word):
        factor=1
        word=list(word)
        for i in range(1,len(word)):
            for j in range(i,0,-1):
                pair="".join(word[j-1:j+1])
                if pair not in mult:
                    break
                factor*=mult[pair]
                word[j-1],word[j]=word[j],word[j-1]
        return "".join(word),factor
    for xy,alpha in mult.items():
        acc={}
        for direction,scalar in [(xy,1),(xy[::-1],-alpha)]:
            x,y=direction
            dx,wx=delta[x]
            dy,wy=delta[y]
            for coeff,word in ((dx,wx+y),(sig[x]*dy,x+wy)):
                if coeff:
                    w,s=norm(word)
                    acc[w]=acc.get(w,0)+scalar*coeff*s
        assert all(sp.cancel(z)==0 for z in acc.values())


if __name__ == "__main__":
    first()
    second()
    print("PASS both complete symmetric rows, exchange, polarized Ore relations, characteristic-zero collisions")

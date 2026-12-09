"""All closed squarefree positive-positive first-form quartics, Koszul crossing pencils.

Characteristic-zero source. Both Gaussian components are carried expressly. The norm
identity excludes a zero of either complex crossing determinant at a complex point.
"""
from flint import fmpq_mpoly_ctx
from first_I_ex310_positive_words import add,mul,word_data,h,p

R=fmpq_mpoly_ctx.get(('h','g','u','X','z','d'))
H,G,U,X,Z,D=R.gens()
ZERO,ONE=R.constant(0),R.constant(1)
BASE=(H,G,U,U-1,U+1,H-G,H*H*G-1,H*G*G-1)


def normalize(f,units=BASE):
    for v in units:
        while f and not f%v:
            f//=v
    return f/f.leading_coefficient() if f else f


def root_pull(f):
    # Other roots g and (hg)^-1; same Laurent denominator for every component.
    total=ZERO
    for (hh,pp,uu,aa,bb,cc,dd),value in f.to_dict().items():
        assert not bb and pp<=7
        total+=value*(H*G)**(7-pp)*(-H*G*G-1)**pp*H**hh*U**uu*X**aa*Z**cc*D**dd
    return total


def coefficients(f):
    groups={}
    for mon,value in f.to_dict().items():
        groups.setdefault(mon[3:],{})[(*mon[:3],0,0,0)]=value
    return {m:R.from_dict(co) for m,co in groups.items()}


def verification():
    (q0,q2,P,K,B2),xx,phi=word_data()
    source_K=normalize(root_pull(K))
    cc=source_K.derivative(4); ca=source_K.derivative(3); cd=source_K.derivative(5)
    assert normalize(cc)==ONE
    denom=2*(U**2-1); anum=X-H*D
    cnum=(Z-cd*D)*denom-ca*anum; cdenom=cc*denom
    def phase_change(f):
        # X=B2, Z=unit times K, d unchanged (homogeneous coordinates).
        return sum((w*(anum*cc)**i*cnum**j*(D*cdenom)**k
                    for (i,j,k),w in coefficients(f).items()),ZERO)
    assert normalize(phase_change(root_pull(K)))==Z
    assert normalize(phase_change(root_pull(B2)))==X
    def coordinate_change(f):
        return phase_change(root_pull(f))
    q=normalize(coordinate_change(q0)); other=normalize(coordinate_change(q2))
    reduced_K_plane=(U**2-1)**2*Z**2/2+H*U**2*(H-G)**2*(H*H*G-1)**2*X*D
    assert other==normalize(reduced_K_plane)
    # P nonzero forces K nonzero, then d,B2 are also units by this conic.
    # Set d=1 and Z=h u(h−g)(h²g−1) z/(u²−1), obtaining X=−h z²/2.
    alpha=-H*(U*U-1); gamma=2*H*U*(H-G)*(H*H*G-1)
    def parametrize(f):
        return sum((w*(alpha*Z**2)**i*(gamma*Z)**j*denom**k
                    for (i,j,k),w in coefficients(f).items()),ZERO)
    def on_curve(f):
        return parametrize(coordinate_change(f))
    quartic=normalize(parametrize(q)); assert not parametrize(other)
    physical=normalize(on_curve(P/K),BASE+(Z,))
    assert not any(add(mul(phi[0,3],xx[3]),mul(phi[0,2],xx[2])))
    for (i,j),pair in phi.items():
        if i>=2 or j<2:
            assert all(not on_curve(w)%quartic for w in pair)
    for k in range(2):
        assert not on_curve(phi[1,3][k]-h*phi[0,2][k])%quartic
        assert not on_curve(phi[1,2][k]+phi[0,3][k]+h*p*phi[0,2][k])%quartic
    # Crossing singular iff x_z+h g x_f=0 (or the analogous other root).
    forms=[parametrize(phase_change(root_pull(xx[2][k])+H*G*root_pull(xx[3][k]))) for k in range(2)]
    gcd=forms[0].gcd(forms[1]); assert normalize(gcd,BASE+(Z,))==ONE
    real,imag=[f/gcd for f in forms]
    scalar=real.leading_coefficient(); real/=scalar; imag/=scalar
    # Divide by g and use the two independent root ratios M=h/g,N=h²g.
    support={(0,1):(0,0),(1,0):(1,0),(2,2):(0,1),(3,1):(1,1)}
    def invariants(f):
        return R.from_dict({(*support[m[:2]],*m[2:]):w for m,w in f.to_dict().items()})
    Q,phys,A,B=map(invariants,(quartic,physical,real,imag)); M,N=H,G
    assert Q==Q.compose(N,M,U,X,Z,D)
    e=lambda m:m*U*Z-m+U**2-U*Z
    f=lambda m:m*U**2*Z-2*m*U+2*U-Z
    for j,v in enumerate((N,M)):
        der=Q.derivative(j)
        detp=der*phys-phys.derivative(j)*Q
        assert normalize(detp,BASE[2:5]+(Z,e(v),f(v)))==ONE
        # Both e and f really divide the P eliminant, including on a zero leading-coefficient fibre.
        assert not detp%e(v) and not detp%f(v)
        rea=der*A-A.derivative(j)*Q; ima=der*B-B.derivative(j)*Q
        diagonal=Q.compose(v,v,U,X,Z,D)
        quotient,rem=divmod(rea**2+ima**2,diagonal*(e(v) if j==0 else f(v))**2)
        assert not rem and normalize(quotient,(Z,U-1,U+1))==ONE
    low=Q.subs({0:0,1:0}); mid=Q.derivative(0).subs({1:0}); high=Q.derivative(0).derivative(1)
    assert Q==low+(M+N)*mid+M*N*high
    gcd=low.resultant(mid,4).gcd(low.resultant(high,4))
    assert gcd==(U*U-1)**8
    print('PASS all squarefree first-form (+,+) P-unit quartic points: original contractions, physical gates, four plane colons, both perfect cross pairings, and Koszul AS sufficiency')


if __name__=='__main__':
    verification()

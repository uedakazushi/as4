"""Check all special markings on T16--T18, the Clifford identification and tangents."""
import sympy as sp
from moduli_tangent import relation_matrix
from verify_moduli_nil22_retwists import theta_ranks

def relations(row, a, s, p, h):
    if row==16:
        base=[{(0,2):1,(2,0):-1}, {(1,2):1,(2,1):1}, {(0,0):1,(1,1):1,(2,2):1}]
    else:
        base=[{(0,2):1,(2,0):-1}, {(1,2):1,(2,1):1,(0,0):1,(2,2):a}, {(1,1):1,(2,2):1}]
    graph=[{(3,j):1,(j,3):-h*v} for j,v in enumerate((s,p,1))]
    return relation_matrix(base+graph)

def main():
    s,p,q,h,a,v,y,z=sp.symbols("s p q h a v y z")
    F=y**3+3*y*z**2+a*z**3
    def coeffs(F):
        f=sp.Poly(F.subs(y,p*y+q*z)-s**2*F,y,z)
        return [sp.factor(f.coeff_monomial(y**(3-k)*z**k)) for k in range(4)]
    def same(A,B):
        return all(sp.expand(x-y)==0 for x,y in zip(A,B,strict=True))
    assert same(coeffs(F),[p**3-s**2,3*p**2*q,3*(p*q**2+p-s**2),-a*s**2+a+q**3+3*q])
    assert same(coeffs(3*y**2*z+z**3),[0,3*(p-s)*(p+s),6*p*q,3*q**2-s**2+1])
    assert sp.expand((v*y**3+3*y*y*z+z**3).subs(y,y-z/v)
                     -v*y**3+3*y*z**2/v-(1+2/v**2)*z**3)==0
    for m in (1,-1):
        for row,a0,p0,expected in [(18,1,1,(44,44)),(16,0,-1,(44,45))]:
            R=relations(row,a0,m,p0,2).to_DM().convert_to(sp.GF(97))
            assert theta_ranks(R)==expected
        k=m*sp.I
        # (CO) order in the basis x,y,z,t is a=t,b=y,c=x,d=z.
        co=relation_matrix([
            {(1,1):1,(2,2):1}, {(1,2):1,(2,1):1,(0,0):1}, {(0,2):1,(2,0):-1},
            {(3,1):1,(1,3):h}, {(3,2):1,(2,3):-h}, {(3,0):1,(0,3):-k*h}])
        assert co==relations(18,0,k,-1,h)[:,[2,1,0,4,5,3]]
    print("PASS binary stabilizers, full degeneration, two CO identities and four tangent ranks")

if __name__=="__main__":
    main()

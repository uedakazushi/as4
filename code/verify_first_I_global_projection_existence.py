"""Lost length on the positive quartic for a simple mark with nontrivial cube."""
from flint import fmpq_mpoly_ctx

R = fmpq_mpoly_ctx.get(('m','n','u','z'))
m,n,u,z = R.gens()
s = u**2
one = R.constant(1)
s0 = s-1
low = (2*s-2*u*z+z*z)**2
mid = u*(2*u*z-z*z-2)*(u*z*z+2*u-2*z)
high = (s*z*z-2*u*z+2)**2
Q = low+(m+n)*mid+m*n*high


def coefficient(poly,index,k):
    return R.from_dict({exp[:index]+(0,)+exp[index+1:]:c for exp,c in poly.to_dict().items() if exp[index]==k})


def ratios(poly):
    # Express the two marked ratios at e(m)=f(n)=0; each denominator is a unit there.
    powers = poly.degrees()
    a,b = u*z-s,u*z-1
    c,d = z-2*u,s*z-2*u
    return sum((t*a**i*b**(powers[0]-i)*c**j*d**(powers[1]-j)*u**k*z**l
                for (i,j,k,l),t in poly.to_dict().items()),R.constant(0))


def associates(f,g):
    return f and g and f*g.leading_coefficient()==g*f.leading_coefficient()


def main():
    e = lambda x:(x-1)*u*z+s-x
    f = lambda x:(s*x-1)*z+2*u*(1-x)
    assert not ratios(e(m)) and not ratios(f(n))
    assert associates(e(m).resultant(e(n),3),(m-n)*u*s0)
    assert associates(f(m).resultant(f(n),3),(m-n)*u*s0)
    cross = e(m).resultant(f(n),3)
    reverse = cross.compose(n,m,u,z)
    assert associates(cross-reverse,(m-n)*(s*s-1))
    assert not ratios(Q)
    distinct = ratios(m-n)
    assert associates(ratios(Q.derivative(3)),u*s0*(z*z-2)*distinct)
    assert not ratios(m*n-1)%(z*z-2)
    # A zero or a pole of the binary coordinate is a simple quartic point when the roots differ.
    assert coefficient(Q,3,0)==4*(m-s)*(n-s)
    assert coefficient(Q,3,4)==(s*m-1)*(s*n-1)
    assert associates(coefficient(Q,3,1).compose(s,n,u,z),u*s0*(n-s))
    high3 = coefficient(Q,3,3)
    at_reciprocal = sum((t*s**(1-i)*n**j*u**k*z**l for (i,j,k,l),t in high3.to_dict().items()),R.constant(0))
    assert associates(at_reciprocal,u*s0*(s*n-1))
    # At t=0 both endpoints occur together, precisely when one ratio is -1.
    zero_t = s + 1
    endpoint = (m + 1) * (n + 1)
    assert (coefficient(Q, 3, 0) - 4 * endpoint) % zero_t == 0
    assert (coefficient(Q, 3, 4) - endpoint) % zero_t == 0
    # For that ratio the interior Pfaffian obstruction e*f cannot vanish.
    assert (e(-one) + 2 * u * z) % zero_t == 0
    assert (f(-one) - 4 * u) % zero_t == 0
    for degree in (1, 3):
        value = coefficient(Q, 3, degree).compose(-one, n, u, z) % zero_t
        assert associates(value, u * (n + 1))
    # For x=y=0 the marked ratios are the two primitive cube roots.
    numerator = (u*z - s)*(z - 2*u) - (u*z - 1)*(s*z - 2*u)
    assert numerator == u*(1 - s)*(z*z - 2)
    A = s*s + s + 1
    B = -6*u*(s + 1)
    C = 24*s - 4*A
    assert low - mid + high == A*(z*z + 2)**2 + B*z*(z*z + 2) + C*z*z
    # Infinity is allowed in the quartic; one finite good V is sufficient.
    assert (C*C - 16*B*B) % A == 0
    assert (B % (s + 1)) == 0 and (C + 28*A) % (s + 1) == 0
    assert C - 8*A == -12*(A - 2*s)
    assert (B*B - 32*A*A + 20*s*s) % (A - 2*s) == 0
    print('PASS: squarefree first-form existence, P-unit length at least two for nontrivial-cube marks, and two distinct good points for each origin mark.')




if __name__=='__main__':
    main()

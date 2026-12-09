"""Polynomial kernel certificate on the irreducible zero-self growth divisor."""
from functools import reduce
from itertools import combinations,product
import sympy as sp
from flint import fmpq,fmpq_mpoly_ctx

from verify_scalar_minus_zero_rank_five_four_zero_generic import polynomial_columns,q,r,v

ring = fmpq_mpoly_ctx.get(("r","v"),ordering="lex")
R,V = ring.gens()
base_zero,base_one = ring.constant(0),ring.constant(1)
den_h = 1+R**2*V**2
radicand = den_h*(R**2+V**2)
# Pairs are a+b*K, with K^2 = radicand. No division in this extension is needed.
zero,one = (base_zero,base_zero),(base_one,base_zero)


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def subtract(a,b):
    return a[0]-b[0],a[1]-b[1]


def multiply(a,b):
    return a[0]*b[0]+radicand*a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def nonzero(a):
    return bool(a[0] or a[1])


def primitive(vector):
    content = reduce(lambda a,b:a.gcd(b),[p for entry in vector for p in entry if p])
    return [(a//content,b//content) for a,b in vector]


def dot(first,second):
    return reduce(add,[multiply(a,b) for a,b in zip(first,second)],zero)


def det2(a,b,c,d):
    return subtract(multiply(a,d),multiply(b,c))


def det3(rows):
    first,second,third = rows
    cofactors = [det2(second[1],second[2],third[1],third[2]),
                 det2(second[2],second[0],third[2],third[0]),
                 det2(second[0],second[1],third[0],third[1])]
    return dot(first,cofactors)


def bad_columns():
    den = V*(V**2-1)*(R-1)**2
    center = R*(V**2-1)**2+2*(R**2+1)*V**2
    numerator = (-center,1+V**2)
    assert (1+V**2)**2*radicand-center**2==den**2
    columns = [sp.Poly(e,q,r,v,domain=sp.QQ) for e in polynomial_columns()]
    degree = max(p.degree(q) for p in columns)
    powers = [one]
    for _ in range(degree):
        powers.append(multiply(powers[-1],numerator))
    def evaluate(poly):
        value = zero
        for (i,j,k),coeff in poly.terms():
            factor = fmpq(int(coeff.p),int(coeff.q))*R**j*V**k*den**(degree-i)
            a,b = powers[i]
            value = add(value,(factor*a,factor*b))
        return value
    entries = [evaluate(p) for p in columns]
    return [entries[i:i+6] for i in range(0,96,6)]


def kernel_of_rank_two(rows):
    for (i,j),(a,b) in product(combinations(range(6),2),combinations(range(4),2)):
        pivot = det2(rows[i][a],rows[i][b],rows[j][a],rows[j][b])
        if nonzero(pivot):
            break
    else:
        raise AssertionError("point multiplication has rank below two")
    basis = []
    for c in range(4):
        if c in (a,b):
            continue
        w = [zero]*4
        w[c] = pivot
        w[a] = det2(rows[i][b],rows[i][c],rows[j][b],rows[j][c])
        w[b] = det2(rows[i][c],rows[i][a],rows[j][c],rows[j][a])
        w = primitive(w)
        assert all(not nonzero(dot(row,w)) for row in rows)
        basis.append(w)
    return basis


def verify():
    C = bad_columns()
    direction = [zero,zero,(base_zero,base_one),(den_h,base_zero)]
    def annihilator(left):
        products = [[dot(direction,[C[4*j+i if left else 4*i+j][k] for j in range(4)])
                     for k in range(6)] for i in range(4)]
        return kernel_of_rank_two(list(zip(*products)))
    outgoing,incoming = annihilator(True),annihilator(False)
    products = [[dot([multiply(a[i],b[j]) for i in range(4) for j in range(4)],col)
                 for a in outgoing for b in incoming] for col in zip(*C)]
    for indices in combinations(range(6),3):
        kernel_vector = []
        for c in range(4):
            minor = det3([[products[i][j] for j in range(4) if j!=c] for i in indices])
            kernel_vector.append(subtract(zero,minor) if c%2 else minor)
        if any(nonzero(entry) for entry in kernel_vector):
            break
    else:
        raise AssertionError("block equations have rank below three")
    block = primitive(kernel_vector)
    assert nonzero(det2(*block))
    assert all(not nonzero(dot(row,block)) for row in products)


if __name__=="__main__":
    verify()
    print("PASS: generically independent length-six blocks on the quadratic growth divisor")

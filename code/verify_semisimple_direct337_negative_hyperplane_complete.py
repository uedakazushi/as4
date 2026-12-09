"""Universal PBW-coordinate checks for the five binary hyperplane Ore amalgams."""

import sympy as sp


aa, dd, ll, mm = sp.symbols("a d l m", nonzero=True)


class Plane:
    def __init__(self, vu, gu, gv):
        self.vu, self.gu, self.gv = vu, gu, gv

    def scalar(self, value):
        return Element(self, {(0, 0, 0): sp.sympify(value)})

    def generators(self):
        return tuple(Element(self, {exp: sp.S.One}) for exp in [(1,0,0),(0,1,0),(0,0,1)])


class Element:
    def __init__(self, plane, terms):
        self.plane = plane
        self.terms = {e: sp.expand(c) for e, c in terms.items() if sp.expand(c) != 0}

    def __add__(self, other):
        if not isinstance(other, Element):
            other = self.plane.scalar(other)
        keys = self.terms.keys() | other.terms.keys()
        return Element(self.plane, {e: self.terms.get(e, 0)+other.terms.get(e, 0) for e in keys})

    __radd__ = __add__

    def __neg__(self):
        return Element(self.plane, {e: -c for e, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Element):
            other = self.plane.scalar(other)
        out = {}
        for (i,j,k), a in self.terms.items():
            for (r,s,t), b in other.terms.items():
                exp = i+r,j+s,k+t
                factor = self.plane.vu**(j*r)*self.plane.gu**(k*r)*self.plane.gv**(k*s)
                out[exp] = out.get(exp, 0) + a*b*factor
        return Element(self.plane, out)

    __rmul__ = __mul__  # left scalar multiplication

    def __truediv__(self, scalar):
        return self*(1/sp.sympify(scalar))


def equal(a, b):
    assert not (a-b).terms, (a-b).terms


def apply(value, images, derivs=None):
    plane = value.plane
    source = plane.generators()
    result = plane.scalar(0)
    for exp, coeff in value.terms.items():
        mapped, derivative = plane.scalar(1), plane.scalar(0)
        for idx, power in enumerate(exp):
            for _ in range(power):
                if derivs is not None:
                    derivative = mapped*derivs[idx] + derivative*source[idx]
                mapped = mapped*images[idx]
        result += coeff*(mapped if derivs is None else derivative)
    return result


def check_row(row, p, h):
    plane = {1: Plane(-1,1,1), 2: Plane(-1,1,1), 3: Plane(-1,1,1),
             4: Plane(1,-1,-1), 5: Plane(-p,-p,p)}[row]
    U, V, G = plane.generators()
    zero = plane.scalar(0)
    if row in (1,2):
        x, y = (U+V)/2, (U-V)/(2*sp.I)
    else:
        x, y = U, V
    e, f, sym = x*x, y*y, x*y+y*x
    if row in (1,3):
        w = sym if row == 1 else f
        d = dd*e + ll*w
        sig = (-x,-y,G)
        der = (-aa*e-mm*w,-(G+d)/mm,zero)
        rho = (-h*y,h*x,G) if row == 1 else (-h*x,h*y,G)
        zsquare, tsquare = -e, G
    elif row == 2:
        sig, der, rho = (x,-y,G), (zero,G,zero), (-h*y,h*x,G)
        zsquare = (1+mm**2)*e-mm*G
        tsquare = -(dd*e+ll*sym)-mm*G+2*mm**2*e
    elif row == 4:
        sig, der, rho = (-x,y,-G), (-aa*e-mm*f,G/mm,zero), (h*x,h*y,G)
        zsquare, tsquare = -e, G
    else:
        sig, der = (x,-p*y,p*G), (mm*f,p*G/mm,zero)
        rho, zsquare, tsquare = (p*h*x,h*y,G-2*dd*x*y), e, G-dd*x*y

    def basis(data):
        if row in (1,2):
            return data[0]+sp.I*data[1], data[0]-sp.I*data[1], data[2]
        return data

    sig, der, rho = map(basis, (sig, der, rho))
    gen = (U,V,G)
    for left, right, scalar in [(1,0,plane.vu),(2,0,plane.gu),(2,1,plane.gv)]:
        for transform in (sig,rho):
            equal(transform[left]*transform[right], scalar*transform[right]*transform[left])
        equal(sig[left]*der[right]+der[left]*gen[right],
              scalar*(sig[right]*der[left]+der[right]*gen[left]))
    for i, b in enumerate(gen):
        equal(apply(der[i], sig) + apply(sig[i], sig, der), zero)
        equal(apply(der[i], sig, der), zero)
        equal(zsquare*b, apply(sig[i], sig)*zsquare)
        equal(tsquare*b, apply(rho[i], rho)*tsquare)
    equal(apply(zsquare, sig), zsquare)
    equal(apply(zsquare, sig, der), zero)
    equal(apply(tsquare, rho), tsquare)


def main():
    for row, roots in [(1,(sp.I,-sp.I)),(2,(sp.I,-sp.I)),(3,(1,-1)),(4,(sp.I,-sp.I))]:
        for h in roots:
            check_row(row, sp.I, h)
    for p in (sp.I,-sp.I):
        for h in (sp.sqrt(p),-sp.sqrt(p)):
            check_row(5, p, h)
    print("PASS complete negative hyperplane: all five Ore amalgams, both sign choices and both exceptional embeddings over the full parameter ring")


if __name__ == "__main__":
    main()

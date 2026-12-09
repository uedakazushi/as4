"""A global extra cyclic tangent for the second central-binary source."""
from itertools import product

import sympy as sp

from verify_moduli_central_binary_component import central_relation, IDENTITY_ROWS


def cyclic(word):
    return min(word[i:]+word[:i] for i in range(4))


def main():
    xi, f, g = sp.symbols("xi f g")
    r, lam = (xi + 1/xi)/2, (xi - 1/xi)/2
    v = {
        "aaab":-r**2, "abbb":r**2,
        "aacc":-f*r**2, "bbcc":f*r**2, "aadd":-g*r**2, "bbdd":g*r**2,
        "abcd":-(f+g)*lam*r, "abdc":-(f+g)*lam*r,
        "acac":-2*f*lam, "adad":2*f*lam, "acbd":-(f-g)*r,
    }
    words = ["".join(w) for w in product("abcd",repeat=2)]
    delta = sp.Matrix([[v.get(cyclic(a+b),0) for b in words] for a in words])
    relation = central_relation(xi,f,g)
    pivots = list(IDENTITY_ROWS)
    free = [i for i in range(16) if i not in pivots]
    assert relation[pivots,:]==sp.eye(6)
    K = sp.eye(16)[:,free] - sp.eye(16)[:,pivots]*relation[free,:].T
    assert relation.T*K==sp.zeros(6,10)
    assert all(sp.cancel(value)==0 for value in K.T*delta*K)
    assert delta[0,1] == -r**2
    print("PASS global cyclic tangent, all K-by-K contractions vanish; aaab=-r^2.")


if __name__=="__main__":
    main()

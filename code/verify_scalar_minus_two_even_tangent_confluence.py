"""Coefficient at t^3 of the binary moment identity for a tangent Klein pencil."""
import sympy as sp


def main():
    a, b, c, t, k, l = sp.symbols("a b c t k l")
    half = sp.Rational(1, 2)
    # In the basis (alpha,beta) the Gram matrix is ((l,k),(k,0)).
    gram = sp.Matrix([[l, k], [k, 0]])
    eps = sp.Matrix([[0, 1], [-1, 0]])
    pp, qq, pq = sp.Matrix([t*t, 2*t]), sp.Matrix([t*t, -2*t]), sp.Matrix([-t*t, 0])

    def coefficient(left, right):
        return (left.T*gram*right)[0].expand().coeff(t, 3)/k

    assert coefficient(pp, pp) == 4
    assert ((pq.T*gram*pq)[0]).expand().coeff(t, 3) == 0
    # Y[i,1,m]-Y[i,0,m+1] = C(Q1,Q0;Qm,Pi).
    dy = sp.zeros(4, 3)
    for i in range(2):
        for m in range(2):
            dy[2*i+1, m] = coefficient(-qq, -eps[i, m]*pq)
    # r[i,j] = C(P0,P1;Pi,Qj).
    real = sp.Matrix(2, 2, lambda i, j: coefficient(pp, eps[i, j]*pq))
    x = sp.Matrix([[1, 0, 0], [a, half+b, c], [-a, half-b, -c], [0, 0, 1]])
    f = x.T*dy
    h = sp.Matrix(4, 4, lambda i, j: f[i//2+j//2, i % 2+j % 2])
    m = h*x
    r = sp.Matrix(2, 2, lambda i, j: m[j, i+1]-m[j+2, i])
    rem = real-r
    predicted = sum(-(x[j, 1]+x[j+2, 2])*rem[0, j]
                    +(x[j, 0]+x[j+2, 1])*rem[1, j] for j in range(2))
    correction = x.T*m
    assert sp.expand(predicted+correction[0, 2]-correction[1, 1]) == 4
    print("PASS: tangent coefficient from the integral moment identity is +4, from curvature -4")


if __name__ == "__main__":
    main()

"""Universal integral binary Hankel identity for the full mixed product."""
import sympy as sp


def main():
    x = sp.Matrix(4, 3, sp.symbols("x:12"))
    q = sp.symbols("q:8")
    y = sp.Matrix(4, 3, lambda i, m: q[4*(i//2)+i % 2+m])
    f = x.T*y
    h = sp.Matrix(4, 4, lambda i, j: f[i//2+j//2, i % 2+j % 2])
    a = h*x
    r = [[a[j, i+1]-a[j+2, i] for j in range(2)] for i in range(2)]
    rhs = sum(-(x[j, 1]+x[j+2, 2])*r[0][j]
              +(x[j, 0]+x[j+2, 1])*r[1][j] for j in range(2))
    d = x.T*a
    lhs = d[0, 2]-d[1, 1]
    assert (lhs-rhs).expand() == 0
    print("PASS: integral full mixed binary moment identity in twenty independent variables")


if __name__ == "__main__":
    main()

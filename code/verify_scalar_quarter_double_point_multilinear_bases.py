"""All quarter-root local double points over a ternary multilinear cubic, including its pure cube extension."""
from sympy import I,Matrix,eye,expand,kronecker_product,linear_eq_to_matrix,simplify,symbols,zeros

from verify_scalar_quarter_double_point_degenerate_cubic import quartic


def check(q,pure):
    G={(0,1,2):1,(0,2,1):-q,(1,0,2):-q,(1,2,0):-I,(2,1,0):I*q,(2,0,1):-I,(1,1,1):pure}
    L=Matrix(3,9,lambda j,k:G.get((j,k//3,k%3),0))
    R=Matrix(3,9,lambda j,k:G.get((k//3,k%3,j),0))
    assert L==Matrix.diag(I,1,-I)*R
    F,free=quartic()
    null=Matrix.hstack(*L.nullspace())
    matrix=linear_eq_to_matrix(list(null.T*F*null),free)[0]
    words={}
    for word,coef in G.items():
        u=(3,)+word
        for _ in range(4):
            assert words.setdefault(u,coef)==coef
            u=u[1:]+u[:1]
            coef*=I
    shifts=[]
    for l in range(3):
        vec=[]
        for f in free:
            word=tuple(map(int,str(f)[1:]))
            val=sum(words.get(word[:j]+(3,)+word[j+1:],0) for j in range(4) if word[j]==l)
            vec.append(val)
        shifts.append(Matrix(vec))
    if not pure:
        reps=[{"0012":I,"0021":1},{"0102":1},{"0111":1},{"1222":1}]
        required=[(0,[0]),(1,[2]),(2,[3])]
        assert not any(shifts[0])
    elif q==I:
        reps=[{"0012":I,"0021":1,"0102":1},{"1222":1}]
        required=[(0,[0]),(2,[1])]
    else:
        reps=[{"0222":1,"1122":1}]
        required=[(0,[]),(2,[0])]
    columns=[Matrix([rep.get(str(f)[1:],0) for f in free]) for rep in reps]
    sh=Matrix.hstack(*shifts)
    assert sh.rank()==(3 if pure else 2)
    S=Matrix.hstack(*sh.columnspace(),*columns)
    assert S.rank()==S.cols==18-matrix.rank()
    assert (matrix*S).applyfunc(expand)==zeros(matrix.rows,S.cols)
    C=L-I*R
    for index,expected in required:
        axis=eye(3).row(index)
        selector=C if index==0 else axis*C
        annihilator=Matrix.hstack(*selector.nullspace())
        def obstruction(col):
            return (kronecker_product(axis,axis)*F.xreplace(dict(zip(free,col)))*annihilator).applyfunc(expand)
        assert all(not any(obstruction(s)) for s in shifts)
        assert [j for j,col in enumerate(columns) if any(obstruction(col))]==expected


if __name__=="__main__":
    check(I,0)
    check(I,1)
    check(-1,1)
    print("PASS the affine-line and isolated-point families, all 18-dimensional correction spaces, omitted tangent chart, stabilizers' translation kernels")

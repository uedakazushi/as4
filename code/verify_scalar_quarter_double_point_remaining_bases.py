"""The remaining two simple balanced spectra and the chain cubic at a local double point."""
from sympy import I,Matrix,Rational,diag,expand,kronecker_product,linear_eq_to_matrix,simplify,sqrt,symbols,zeros

from verify_scalar_quarter_double_point_degenerate_cubic import quartic


def inputs(kind):
    h,x,y=0,1,2
    if kind=="chain":
        return {(h,h,x):1,(h,x,h):-I,(x,h,h):-1,(x,x,y):1,
                (x,y,x):-1,(y,x,x):1,(y,y,y):1}, diag(I,-1,1)
    gamma,lam=(-1,I) if kind=="middle" else (I,(1-I)/sqrt(2))
    G={}
    for j,value in ((x,lam),(y,-lam)):
        G[h,j,j]=1
        G[j,h,j]=value
        G[j,j,h]=lam**2
    return G,diag(gamma,lam,-lam)


def components(M,columns):
    return M.xreplace(dict(zip(quartic()[1],columns)))


def check(kind):
    G,theta=inputs(kind)
    L=Matrix(3,9,lambda a,b:G.get((a,b//3,b%3),0))
    R=Matrix(3,9,lambda a,b:G.get((b//3,b%3,a),0))
    assert (L-theta*R).applyfunc(simplify)==zeros(3,9)
    C=L-I*R
    P=Matrix.hstack(*L.nullspace())
    W,free=quartic()
    mat=linear_eq_to_matrix(list(P.T*W*P),free)[0]
    core={}
    for w,coef in G.items():
        word=(3,)+w
        for _ in range(4):
            assert simplify(core.setdefault(word,coef)-coef)==0
            word=word[1:]+word[:1]
            coef*=I
    shifts=[]
    for v in range(3):
        vals=[]
        for name in free:
            word=tuple(map(int,str(name)[1:]))
            vals.append(expand(sum(core.get(word[:j]+(3,)+word[j+1:],0)
                                   for j in range(4) if word[j]==v)))
        shifts.append(Matrix(vals))
    if kind=="chain":
        specs=[{"0111":1},{"0001":-Rational(1,2),"0121":1},{"0002":-1,"0122":1,"0212":-1,"0221":1}]
    elif kind=="middle":
        specs=[{"0001":1},{"0112":1,"0121":-1,"0211":1}]
    else:
        specs=[{"0011":1,"0022":1}]
    reps=[Matrix([row.get(str(f)[1:],0) for f in free]) for row in specs]
    sh=Matrix.hstack(*shifts)
    S=Matrix.hstack(*sh.columnspace(),*reps)
    assert S.rank()==S.cols==18-mat.rank()
    assert (mat*S).applyfunc(simplify)==zeros(mat.rows,S.cols)
    for sign in (1,-1):
        pt=Matrix([[0,1,sign*I]])
        square=kronecker_product(pt,pt)
        assert (L*square.T).applyfunc(simplify)==zeros(3,1)
        direction=pt*C
        assert any(direction)
        null=Matrix.hstack(*direction.nullspace())
        def obstruction(col):
            return (square*components(W,col)*null).applyfunc(simplify)
        assert all(not any(obstruction(col)) for col in shifts)
        f=symbols("f:"+str(len(reps)))
        total=obstruction(sum((a*q for a,q in zip(f,reps)),zeros(18,1)))
        if kind=="chain":
            expr=f[0]+sign*I*f[1]-f[2]
            assert any(total) and all(not simplify(v/expr).free_symbols for v in total if v)
        else:
            assert not any(total)
    if kind=="chain":
        # The x tangent cannot lift to order three, already detected by a pure x^2.
        assert any(L.col(0))
        # The mixed relation for the commuting x direction is obtained from the
        # xy column.  Its lower symmetric term completes the three pure relations.
        q=symbols("q:3")
        Z=components(W,sum((a*col for a,col in zip(q,reps)),zeros(18,1)))
        lower=Matrix(3,3,list(Z.row(1)))
        sym=lower+lower.T
        # Pure symmetric forms span xy, x^2 and y^2+z^2.
        obs=Matrix([sym[0,2],sym[1,2],sym[1,1]-sym[2,2]])
        assert linear_eq_to_matrix(list(obs),q)[0].nullspace()==[Matrix([1,0,1])]
        # Actual upper tensor characters for the residual fourth roots of unity.
        for rho in (1,-1,I,-I):
            scale=[rho,rho**2,1]
            for j,row in enumerate(specs):
                for word in row:
                    mul=1
                    for l in word:
                        mul*=scale[int(l)]
                    assert mul==(rho if j==1 else rho**3)


if __name__=="__main__":
    for case in ("chain","middle","single"):
        check(case)
    print("PASS both excluded diagonal binary spectra, the closed chain cubic, its exact two deleted lines and all torus characters")

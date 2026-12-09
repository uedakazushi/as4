"""Exact characteristic-zero generic Hilbert obstructions on all four boundary charts."""
import sympy as sp
from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_one_odd_star_horizontal_complete import x,y,z,m,n,o,native


def check_chart(q1,w,parameters,expected):
    q0 = x*y.T+y*x.T
    cur,_ = native(q0,q1,sp.zeros(3,2),sp.zeros(3),vertical_square=1)
    H = cur[:3,:3].subs(parameters,simultaneous=True)
    A0 = H.inv().applyfunc(sp.factor)
    G = (A0-(n*q0+o*q1).subs(parameters,simultaneous=True)).applyfunc(sp.factor)
    pivot = next(i for i in range(3) if w[i])
    assert G[pivot,pivot] != 0 and (
        G-G[pivot,pivot]*w*w.T/w[pivot]**2).applyfunc(sp.cancel).is_zero_matrix
    _,source = native(q0,q1,sp.zeros(3,2),A0,vertical_square=1)
    columns = [source[:,i] for i in range(3)]
    comm,first,second = (sp.zeros(16,1) for _ in range(3))
    for i in range(3):
        comm[4*i+3],comm[12+i] = w[i],-w[i]
        for j in range(3):
            first[4*i+j],second[4*i+j] = q0[i,j],q1[i,j]
    second[15] = 1
    columns.extend([comm,first,second])
    field = FractionField([m,n])
    rows = [[(i//4,i%4,field.from_sympy(e)) for i,e in enumerate(col) if e] for col in columns]
    dimensions,_ = hilbert(rows,field,len(expected)-1)
    assert dimensions == expected


def transverse_change_of_basis():
    k,g=sp.symbols('k g',nonzero=True)
    alpha,beta=(k+1/k)/2,(k-1/k)/2
    nn,oo=alpha**2+beta**2,2*alpha*beta
    q0=x*y.T+y*x.T
    q1=sp.eye(3)
    A0=sp.Matrix([[oo,nn,0],[nn,oo,0],[0,0,g]])
    cur,source=native(q0,q1,sp.zeros(3,2),A0,vertical_square=1)
    values={m:oo+1/g,n:nn,o:oo}
    assert (cur[:3,:3].subs(values)*A0-sp.eye(3)).applyfunc(sp.cancel).is_zero_matrix
    assert (cur[3:,3:].subs(values)-(g-oo)*z*z.T).applyfunc(sp.cancel).is_zero_matrix
    half=sp.Rational(1,2)
    # Original x,y,z,t as columns in the new p,q,u,v basis.
    T=sp.Matrix([[0,0,half,-half],[0,0,half,half],[alpha,-beta,0,0],[-beta,alpha,0,0]])
    image=sp.kronecker_product(T,T)*source.subs(values)
    aa,bb,hh=(-oo-g)/4,(-oo+g)/4,-nn/2
    rows=[{'qp':1,'pq':-1},{'uq':1,'pu':-1},{'qv':1,'vp':-1},
          {'vv':1,'uu':1,'pp':-hh,'qq':-hh},{'uv':1,'pp':-aa,'qq':-bb},
          {'vu':1,'pp':-bb,'qq':-aa}]
    words=[i+j for i in 'pquv' for j in 'pquv']
    matrix=sp.Matrix([[row.get(w,0) for row in rows] for w in words])
    pivots=[words.index(next(iter(row))) for row in rows]
    assert matrix[pivots,:]==sp.eye(6)
    assert (image-matrix*image[pivots,:]).applyfunc(sp.cancel).is_zero_matrix


if __name__ == '__main__':
    transverse_change_of_basis()
    check_chart((x+y)*z.T+z*(x+y).T,x+y,{o:-1/(2*n)},[1,4,10,20,36])
    for sign in (1,-1):
        check_chart(x*z.T+z*x.T+y*y.T,x,{o:sign},[1,4,10,21])
        for a,expected in [(0,[1,4,10,22]),(1,[1,4,10,20,35,59])]:
            check_chart(sp.diag(a,0,1),z,{n:sign,o:n},expected)
    print('PASS generic ranks on the inner and transverse uncoupled boundary charts, both signs')

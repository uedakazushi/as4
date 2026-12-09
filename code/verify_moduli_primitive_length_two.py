"""Primitive scalar top tensors on a marked pair, including its double-point fibre."""
from itertools import product

import sympy as sp

from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_scalar_sections import cyclic_basis


def flat(entries):
    return sp.SparseMatrix(16, 16, {(4*a+b, 4*c+d): v for (a,b,c,d),v in entries.items()})


def orbit(word, coefficient=1):
    word = tuple(int(x) for x in word)
    return flat({word[j:]+word[:j]: coefficient*sp.I**j for j in range(4)})


def top(chart, u, v, w):
    if chart == 'W':
        cubics = dict(zip(('012','021','102','120','201','210','111'),
                           (1,-sp.I,-sp.I,-sp.I,-sp.I,-1,1)))
        quartics = {'0012':sp.I,'0021':1,'0102':1,'1222':1}
    else:
        cubics = dict(zip(('001','010','100','112','121','211','222'),
                           (1,-sp.I,-1,1,-1,1,1)))
        quartics = {'0111':u, '0001':-v/2, '0121':v, '0002':-w,
                    '0122':w, '0212':-w, '0221':w}
    return sum((orbit('3'+key,val) for key,val in cubics.items()), sp.zeros(16))+sum(
        (orbit(key,val) for key,val in quartics.items()), sp.zeros(16))


def marked_pairs():
    e = sp.eye(16)
    for eta in (sp.I,-sp.I):
        forms = [flat(word) for word in cyclic_basis(eta)]
        for pair in (e[:,0].row_join(e[:,5]), e[:,0].row_join(e[:,1]+e[:,4])):
            matrix = sp.Matrix.hstack(*[(form*pair).reshape(32,1) for form in forms])
            assert len(forms) == 60 and matrix.to_DM().convert_to(sp.QQ_I).rank() == 23


def tangent_and_w_curve():
    t = sp.Symbol('t')
    for name, theta in [('W',44),('C',42)]:
        m = top(name,1,sp.Integer(3),2)
        piv = m.rref()[1]
        assert len(piv) == 6 and theta_ranks(m[:,piv].to_DM().convert_to(sp.QQ_I)) == (44,theta)
        d = sp.Matrix(64,4,lambda j,a: m[4*a+j//16,j%16]-m[4*a+(j//4)%4,4*(j%4)+j//16])
        assert d.rank() == 4
    m = top('W',0,0,0)+sp.I*t*(orbit('1233')-orbit('1323')+orbit('1332'))
    e = sp.eye(16)
    assert m*(e[:,15]+t*e[:,0]) == sp.zeros(16,1)
    assert m*(e[:,12]+e[:,3]) == sp.zeros(16,1)
    h = (0,1,2,0)
    rows = [[k for k in range(16) if (h[k//4]+h[k%4])%4 == j] for j in range(4)]
    assert [m[rows[j],rows[3-j]].rank() for j in (0,1)] == [1,2]
    assert m.rank() == 6


def compression(forms, rows, columns, null, q):
    ann = sp.Matrix.hstack(*sp.Matrix([q]).nullspace()).T
    return sp.Matrix.hstack(*[(ann*f[rows,columns]*null).reshape(18,1) for f in forms])


def c_curve():
    # Split ordered pair in U, normalizing the two alternating triples with values in T.
    u0,u1,ty,tz = range(4)
    cols = [4*j+k for j in (u0,u1) for k in (ty,tz)]+[4*k+j for j in (u0,u1) for k in (ty,tz)]
    rows = [4*j+k for j,k in product((ty,tz),repeat=2)]
    p = orbit((u0,u1,u0,ty))+orbit((u1,u0,u1,tz))
    null = sp.Matrix.hstack(*p[[1,4],cols].nullspace())
    words = [(j,)+w for j in (u0,u1) for w in product((ty,tz),repeat=3)]
    forms = [orbit(word) for word in words]
    # Compute the nine independent equations on a rank-one residual matrix.
    vectors = sp.Matrix.hstack(*[(f[rows,cols]*null).reshape(24,1) for f in forms])
    ann = sp.Matrix.hstack(*vectors.T.nullspace()).T
    assert ann.shape == (9,24)
    w,x,y,z = sp.symbols('w x y z')
    a,b,c,d,e,f = sp.symbols('a b c d e f')
    coeff = sp.Matrix([a,b,c,d,e,f])
    residual = sp.Matrix([w,x,y,z])*coeff.T
    eq = sp.Matrix([w*(b-sp.I*e),b*y-sp.I*e*x,sp.I*a*x+d*y,
                    sp.I*b*x-w*c+e*y+w*f,-c*x+f*y,b*z+sp.I*d*w-sp.I*f*x,
                    z*(a-sp.I*d),-sp.I*a*w-c*y+e*z,-sp.I*a*y-c*z-d*x+f*z])
    result = (ann*residual.reshape(24,1)).applyfunc(sp.expand)
    for first,second in zip(result,eq):
        assert sp.simplify(first/second) in (1,-1,sp.I,-sp.I)
    # We may normalize the first entry of the symmetric q to 1.
    b,c = sp.symbols('b c')
    matrix = compression(forms,rows,cols,null,(1,b,b,c))
    field = sp.QQ_I.frac_field(b,c)
    assert matrix.to_DM().convert_to(field).rank() == 13
    matrix = matrix.subs({b:2,c:1})
    kernel = sp.Matrix.hstack(*matrix.nullspace())
    swap = {u0:u1,u1:u0,ty:tz,tz:ty}
    perm = [words.index(tuple(swap[x] for x in word)) for word in words]
    assert kernel.cols == 3 and kernel[perm,:] != kernel and kernel[perm,:] != -kernel
    # At the collision, U=(x,a), T=(y,z) in the original table.
    u,v,w = sp.symbols('u v w')
    m = top('C',u,v,w)
    cols = [1,2,4,7,8,11,13,14]
    rows = [5,6,9,10]
    null = sp.Matrix.hstack(*m[[0,3],cols].nullspace())
    res = (m[rows,cols]*null).applyfunc(sp.factor)
    assert res.rank() == 1 and res[:,3] == sp.Matrix([sp.I,0,0,sp.I])
    forms = [orbit((j,)+word) for j in (0,3) for word in product((1,2),repeat=3)]
    matrix = compression(forms,rows,cols,null,(1,0,0,1))
    assert matrix.to_DM().convert_to(sp.QQ_I.frac_field(u,v,w)).rank() == 13
    assert matrix.subs({u:1,v:3,w:2}).rank() == 13


def b1_tables():
    from scalar_quarter_fixed_projection_kernel import Y
    from verify_cy_three_commutators_reduction import tensor_quad
    from verify_scalar_large_commutators import K as wedges

    t,p,q,beta = sp.symbols('t p q beta', nonzero=True)
    a,b,c,d = Y
    frame = sp.Matrix.hstack(*[tensor_quad(term) for term in
                               (a*a,b*b,a*c-a*d,a*c-b*c,t*a*c-b*d,c*d)],
                             *[sp.I*term for term in wedges])
    # The last three rows of (QDM3)--(QDM4) determine the two UU rows.
    lblock = sp.Matrix([
        [t,-beta,-1,-beta/2,-t/2,beta/2,sp.S.Half],
        [t,-beta,-1,-beta/2,-t/2,beta/2,sp.S.Half],
        [t/2,beta/2,-sp.S.Half,-beta/4,t/4,beta/4,-sp.Rational(1,4)]])
    uu = frame[[11,14],[5,6,11]]*lblock*frame[:,[2,3,4,7,8,9,10]].T
    pair = uu[[0],[8,9]].col_join(uu[[1],[12,13]])
    assert sp.factor(pair.det()) == -sp.I*beta*(t-1)/2

    i = sp.I
    tables = [
        ([{'ad':1,'da':i,'ac':-1,'ca':-i}, {'bd':1,'ac':-t,'da':i*t,'cb':-i*t},
          {'db':1,'ac':-i*t,'da':-t,'bc':i*t}], t*(t-1)),
        ([{'ca':1,'bd':i/q},{'db':1,'ac':i*q},
          {'ad':1,'bc':-1,'da':i,'cb':-i,'ac':1,'bd':1/q}], q),
        ([{'bd':1,'ca':i*p/q,'cb':-i*p/q}, {'db':1,'ac':-i*p/q,'bc':i*p/q},
          {'ad':1,'da':i,'ac':-(p+1),'ca':-i*(p+1),'bc':p,'cb':i*p}], -p/q),
        ([{'ad':1,'cb':i},{'da':1,'bc':-i},{'ac':1,'ca':i,'bd':-1,'db':-i}], 1)]
    def column(data):
        return sp.SparseMatrix(16,1,{(4*'abcd'.index(x)+'abcd'.index(y),0):v
                                     for (x,y),v in data.items()})
    A,B,C,D = sp.symbols('A B C D')
    left = column({'ca':A,'cb':B,'ad':i*C,'bd':i*D})
    right = column({'da':C,'db':D,'ac':i*A,'bc':i*B})
    for relations, expected in tables:
        odd = sp.Matrix.hstack(*[column(data) for data in relations])
        ann = sp.Matrix.hstack(*odd.T.nullspace()).T
        system = (ann*left).col_join(ann*right).jacobian((A,B,C,D))
        kernel = system.nullspace()
        assert len(kernel) == 1 and sp.factor(kernel[0].reshape(2,2).det()) == expected


if __name__ == '__main__':
    marked_pairs()
    tangent_and_w_curve()
    c_curve()
    b1_tables()
    print('PASS both pair fibres, W curve, C compression and involution, full ambient tangents, all five B1 tables')

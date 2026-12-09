"""The nonuniform two-point sources in the primitive scalar W and C components."""
from itertools import combinations, product

import sympy as sp

import verify_scalar_quarter_rank_drop_n2_surface_regular as surface
from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_primitive_length_two import compression, orbit, top

a,b,c,d = sp.eye(4).columnspace()
i = sp.I
tensor = sp.kronecker_product


def comm(u,v):
    return tensor(u,v)-tensor(v,u)


def primitive_top(relations, field):
    """Use the unique left-i cyclic line in wedge squared relations."""
    wedge = sp.Matrix.hstack(*[(relations[:,j]*relations[:,k].T
                                -relations[:,k]*relations[:,j].T).reshape(256,1)
                               for j,k in combinations(range(6),2)])
    right = [64*l+16*j+4*k+n for j,k,n,l in product(range(4),repeat=4)]
    equations = (wedge[right,:]+i*wedge).applyfunc(sp.expand).to_DM().convert_to(field)
    line = equations.nullspace().to_Matrix()
    assert line.rows == 1
    return (wedge*line.T).reshape(16,16)


def w_projection():
    t = sp.Symbol("t", nonzero=True)
    w = top("W",0,0,0)+i*t*(orbit('1233')-orbit('1323')+orbit('1332'))
    x,y,z,A = letters = sp.symbols('x y z A')
    polynomial = sp.Matrix([letters[j]*letters[k] for j,k in product(range(4),repeat=2)]).T
    projection = polynomial*w
    basis = [y*x,y*A,y*z,A*z,2*x*z+i*y*y,x*x-t*A*A+i*z*z]
    polynomials = list(projection)+basis
    monomials = list(combinations(range(5),2))
    powers = [letters[j]*letters[k-1] for j,k in monomials]
    coefficients = sp.Matrix([[sp.expand(f).coeff(p) for f in polynomials] for p in powers])
    field = sp.QQ_I.frac_field(t)
    for matrix in [coefficients[:,:16],coefficients[:,16:],coefficients]:
        assert matrix.to_DM().convert_to(field).rank() == 6


def ore_rank():
    r=sp.Symbol("r")
    relations=sp.Matrix.hstack(tensor(b,a)-i*tensor(a,b),tensor(c,a)-i*tensor(a,c),
        tensor(d,a)+i*tensor(a,d),
        2*r*tensor(a,a)+(r+2*i)*tensor(b,d)+(r-2*i)*tensor(d,b),
        (r-2*i)*tensor(c,d)+(r+2*i)*tensor(d,c),
        i*(r-2*i)*tensor(b,c)-i*(r+2*i)*tensor(c,b)+4*tensor(d,d))
    w=primitive_top(relations,sp.QQ_I.frac_field(r))
    w=w.applyfunc(lambda v:sp.cancel(v/w[3,15]))
    assert all(sp.denom(x).is_number for x in w)
    defect=sp.Matrix([[sp.expand(w[4*j+h,4*k+l]-w[4*j+l,4*h+k]) for j in range(4)]
                      for h,k,l in product(range(4),repeat=3)])
    supports=[{h for h,value in enumerate(defect[:,j]) if value} for j in range(4)]
    assert all(u.isdisjoint(v) for u,v in combinations(supports,2))
    for j,factor in enumerate((1,r-2,r+2,1)):
        entries=[sp.Poly(x,r,extension=i).monic().as_expr() for x in defect[:,j] if x]
        assert sp.gcd_list(entries,r,extension=i)==factor


def c_witnesses():
    square=sp.Matrix.hstack(tensor(a,b)-i*tensor(b,a),tensor(a,c)+i*tensor(c,a),
        tensor(d,b)+i*tensor(b,d),comm(b,c)+4*i*tensor(a,a),
        comm(a,d)+i*(tensor(b,b)-tensor(c,c))/4,tensor(d,d)-2*tensor(a,a))
    parameters={surface.t:2,surface.s:3,surface.k:1}
    net=sp.Matrix.hstack(*[x.subs(parameters).reshape(16,1) for x in surface.forms()])
    u,t=(1,2),(0,3)
    uu=[4*j+k for j,k in product(u,repeat=2)]
    tt=[4*j+k for j,k in product(t,repeat=2)]
    ut=[4*j+k for j in u for k in t]+[4*j+k for j in t for k in u]
    odd=[orbit((j,)+word) for j in u for word in product(t,repeat=3)]
    involution=tensor(sp.diag(1,-1,-1,1),sp.diag(1,-1,-1,1))
    change=sp.Matrix.hstack(a,b+c,b-c,d)
    for relations,frame,q in [(square,change,(-2,0,0,1)),(net,sp.eye(4),(1,3,3,1))]:
        assert theta_ranks(relations.to_DM().convert_to(sp.QQ_I)) == (44,42)
        w=primitive_top(relations,sp.QQ_I)
        g=tensor(frame,frame)
        w=(g.T*w*g).applyfunc(sp.expand)
        assert involution*w*involution == -w
        assert w[:,5]==w[:,10]==sp.zeros(16,1)
        null=sp.Matrix.hstack(*w[uu,ut].nullspace())
        assert null.shape == (8,6)
        image=(w[tt,ut]*null).applyfunc(sp.expand)
        assert image.rank()==1 and image.row_join(sp.Matrix(q)).rank()==1
        assert compression(odd,tt,ut,null,q).to_DM().convert_to(sp.QQ_I).rank()==13


if __name__=='__main__':
    w_projection()
    ore_rank()
    c_witnesses()
    print('PASS split W net, all Ore cyclic ranks, both odd C witnesses and ambient tangents')

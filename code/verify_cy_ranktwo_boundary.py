"""Exact mixed CY rank-two presentation and exponential boundary quotient."""
from pathlib import Path
import json
import sympy as sp
from verify_scalar_large_commutators import S,K,cyclic,certificate
from verify_cy_three_commutators_reduction import Y,tensor_quad

H=sp.symbols('h:15')


def path_quadrics(h=H):
    a,b,c,d=Y
    return [h[0]*a*a+2*h[1]*a*b+2*h[4]*a*c-2*h[9]*a*d+h[2]*b*b+2*h[6]*b*c-2*h[10]*b*d+h[7]*c*c-h[11]*d*d,
            h[3]*a*a+2*h[4]*a*b+2*h[5]*a*c+h[6]*b*b+2*h[7]*b*c+h[8]*c*c,
            h[9]*a*a+2*h[10]*a*b+2*h[11]*a*d+h[12]*b*b+2*h[13]*b*d+h[14]*d*d]


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;h=H
    omega=[K[0],K[1],K[4]];q=path_quadrics();qt=[tensor_quad(f) for f in q]
    basis=sp.Matrix.hstack(*[sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for o in omega for f in S])
    equations=sp.Matrix.hstack(*[cyclic(basis[:,j],1) for j in range(30)])
    rank_certificate=certificate(equations);assert rank_certificate['rank']==15
    top=sum((sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for f,o in zip(qt,omega)),sp.zeros(256,1))
    assert cyclic(top,1)==sp.zeros(256,1)
    parametrization=sp.Matrix.vstack(*qt).jacobian(h)
    assert parametrization.rank()==15
    # The original rank-two representative and the commuting path are equivalent.
    P=sp.Matrix([[1,1,0,0],[1,-1,0,0],[0,0,1,1],[0,0,1,-1]])
    old=[K[0],K[1]+K[4],K[2]+K[3]]
    image=sp.kronecker_product(P,P)*sp.Matrix.hstack(*omega)
    assert image==sp.Matrix.hstack(-2*old[0],old[1]+old[2],old[1]-old[2]) and P.det()!=0
    # Flattening is the nondegenerate mixed pairing of the six independent relations.
    R=sp.Matrix.hstack(*omega,*qt);J=sp.zeros(6)
    for i in range(3):J[i,3+i]=J[3+i,i]=1
    assert sp.Matrix(16,16,list(top))==R*J*R.T
    # Boundary chart h8 != 0, h6=h7^2/h8: a=0, c=C-(h7/h8)b.
    C=sp.Symbol('C');sub={a:0,c:C-h[7]*b/h[8],h[6]:h[7]**2/h[8]}
    images=[sp.cancel(f.subs(sub,simultaneous=True)) for f in q]
    expected=[h[7]*C*C+(h[2]-h[7]**3/h[8]**2)*b*b-2*h[10]*b*d-h[11]*d*d,
              h[8]*C*C,h[12]*b*b+2*h[13]*b*d+h[14]*d*d]
    assert all(sp.cancel(x-y)==0 for x,y in zip(images,expected))
    # All tensor relations vanish in the actual monomial quotient, not just after abelianization.
    map_vectors=[sp.zeros(3,1),sp.Matrix([1,0,0]),sp.Matrix([-h[7]/h[8],1,0]),sp.Matrix([0,0,1])]
    M=sp.Matrix.hstack(*map_vectors);forbidden={(0,0),(0,2),(2,0),(2,2),(1,1)}
    for relation in list(omega)+qt:
        im=sp.kronecker_product(M,M)*relation.subs(h[6],h[7]**2/h[8])
        assert all(sp.cancel(im[3*i+j])==0 for i in range(3) for j in range(3) if (i,j) not in forbidden)
    # Reflection interchanges the two discriminant divisors, preserving all cyclic data.
    hp=[-h[2],-h[1],-h[0],h[12],h[10],h[13],h[9],h[11],h[14],h[6],h[4],h[7],h[3],h[5],h[8]]
    moved=[sp.expand(f.subs({a:b,b:a,c:d,d:c},simultaneous=True)) for f in q]
    assert all(sp.expand(x-y)==0 for x,y in zip(path_quadrics(hp),[-moved[0],moved[2],moved[1]]))
    left=h[6]*h[8]-h[7]**2;right=h[9]*h[14]-h[11]**2
    assert sp.expand(left.subs(dict(zip(h,hp)),simultaneous=True)-right)==0
    # Monomial basis: alternate C with one of b,d. Count without enumerating 3^n words.
    dimensions=[1];ends=[1,1,1];dimensions.append(sum(ends))
    for degree in range(2,31):
        ends=[sum(ends[i] for i in range(3) if (i,j) not in forbidden) for j in range(3)]
        dimensions.append(sum(ends))
    t=sp.Symbol('t');series=(1+2*t)*(1+t)/(1-2*t*t)
    assert dimensions==[int(sp.expand(sp.series(series,t,0,31).removeO()).coeff(t,n)) for n in range(31)]
    assert dimensions[20]==2048 and sp.binomial(23,3)==1771
    assert all(dimensions[n]<=sp.binomial(n+3,3) for n in range(20))
    report={'status':'PASS','scope':'All zero-volume mixed CY wedge-rank-two candidates on either discriminant divisor have exponential growth; necessary nondegeneracy, not sufficiency.',
            'path_commutators':['[a,b]','[a,c]','[b,d]'],'quadrics':[str(f) for f in q],
            'cyclic_rank_certificate':rank_certificate,'parameter_dimension':15,
            'path_change_of_basis':[[int(v) for v in row] for row in P.tolist()],
            'discriminants':[str(left),str(right)],'dense_left_boundary_chart':'h8 != 0, h6=h7^2/h8; a -> 0, b -> b, c -> C-(h7/h8)b, d -> d',
            'quotient_relations':['b^2','bd','db','d^2','C^2'],'quotient_series':str(series),
            'quotient_dimensions_0_to_30':dimensions,'degree20_obstruction':{'lower_bound':2048,'required':1771},
            'reflection_parameters':[str(f) for f in hp],
            'closed_boundary_argument':'For each n, the full original word-relation matrix has polynomial entries on the irreducible discriminant divisor. The generic quotient gives a closed determinantal rank bound, which holds at every point.',
            'limitations':['Nondegeneracy of both discriminants has not been proved sufficient.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_ranktwo_boundary_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all15 cyclic parameters, path equivalence, tensor quotient, discriminant reflection and exponential dimensions (A20 >= 2048 > 1771)')


if __name__=='__main__':main()

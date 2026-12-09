"""A rank-three Frobenius candidate with its first Hilbert discrepancy in degree nine."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_biform import quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_rankthree_quadratic_center import quotient,prolongation,commutator_coordinates
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_frobenius_nonkoszul_q212 import full_relations
from verify_x_full22 import exact_hilbert_from_coefficients


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y
    f=[1,0,0,0,0];h=[1,2,3,5,7];g=[2,1,5,3,11]
    matrices=[sp.Matrix([[x,y],[y,z]]) for x,y,z in zip(f,h,g)];q=quadrics(matrices)
    omega=[K[0],K[5],K[2]-K[3]];qt=[tensor_quad(x) for x in q];A=sp.Matrix.hstack(*omega,*qt)
    assert sp.Matrix([f,h,g]).rank()==3 and A.rank()==6
    T=third_catalecticant(matrices);assert T.rank()==4
    # The exponential quotient is exact, independently of any finite Hilbert computation.
    assert [x.subs({b:0,d:0}) for x in q]==[a*a,0,0]
    fib=[1,2]
    for n in range(2,14):fib.append(fib[-1]+fib[-2])
    assert fib[13]==610 and fib[13]>sp.binomial(16,3)
    top=sum((sp.kronecker_product(x,o)+sp.kronecker_product(o,x) for x,o in zip(qt,omega)),sp.zeros(256,1))
    assert cyclic(top,1)==sp.zeros(256,1)
    assert [sp.Matrix(4**i,4**(4-i),list(top)).rank() for i in [1,2,3]]==[4,6,4]
    E=sp.Matrix.hstack(*A.T.nullspace());edims=[1,4];bases={1:[(i,) for i in range(4)]};coords={};ereports=[]
    for n in range(2,6):
        C,free,words=quotient(E,n);edims.append(len(free));bases[n]=[words[j] for j in free];coords[n]={w:C[i,:] for i,w in enumerate(words)}
        ereports.append({'degree':n,'rank':4**n-len(free),'free_words':[list(w) for w in bases[n]]})
    assert edims==[1,4,6,4,1,0]
    pairs=[]
    for n in range(1,4):
        B=sp.Matrix([[coords[4][x+y][0] for y in bases[4-n]] for x in bases[n]])
        rev=sp.Matrix([[coords[4][y+x][0] for x in bases[n]] for y in bases[4-n]])
        assert B.det()!=0 and B==(-1)**n*rev.T
        pairs.append({'degrees':[n,4-n],'matrix':[[str(x) for x in row] for row in B.tolist()],'determinant':str(B.det())})
    # Two quadratic central elements, with no linear relation between their eight products.
    z=sp.symbols('z:9');left=sp.Matrix.vstack(*[v.T for v in T.T.nullspace()]);eq=sp.Matrix(list(left*prolongation(z))).jacobian(z)
    polys=[a*a,2*a*c,c*c,2*a*b,2*(a*d+b*c),2*c*d,b*b,2*b*d,d*d];centers=[];center_polys=[];added=A
    for v in eq.nullspace():
        poly=sp.expand(sum(x*y for x,y in zip(v,polys)));zz=tensor_quad(poly)
        if added.row_join(zz).rank()>added.cols:
            added=added.row_join(zz);centers.append(zz);center_polys.append(str(poly))
    assert len(centers)==2
    C3,_,_=quotient(A,3)
    for zz in centers:assert all(commutator_coordinates(C3,zz,i)==sp.zeros(20,1) for i in range(4))
    products=C3.T*sp.Matrix.hstack(*[sp.kronecker_product(zz,sp.eye(4)[:,i]) for zz in centers for i in range(4)])
    assert products.rank()==8
    # Exact induction A_n=(A_(n-1) tensor V)/im(A_(n-2) tensor R), over Q.
    relations=[[(i//4,i%4,sp.QQ.from_sympy(A[i,j])) for i in range(16) if A[i,j]] for j in range(6)]
    dimensions,reports=exact_hilbert_from_coefficients(relations,sp.QQ,9)
    assert dimensions==[1,4,10,20,35,56,84,120,165,230]
    matrix,_=full_relations(A,5);assert matrix.rank()==968
    assert reports[-1]['shape']==(720,660) and reports[-1]['rank']==430
    report={'status':'PASS','scope':'All low-degree tests through degree8, Frobenius dual14641, and independence of central cubic products can hold while the algebra has exponential growth and is non-Koszul.',
            'quartic_coefficients':{'f':f,'h':h,'g':g},'quadrics':[str(x) for x in q],
            'column_rank':3,'catalecticant_rank':4,'flattening_ranks':[4,6,4],
            'exponential_quotient':'Set b=d=0: k<a,c>/(a²). Its Hilbert series is(1+t)/(1-t-t²).',
            'quotient_dimensions_through13':fib,'independent_growth_bound':'dim A13>=610>560.',
            'E_relations_columns':[[str(x) for x in E[:,j]] for j in range(10)],'E_dimensions':edims,'E_quotient_reports':ereports,'Frobenius_pairings':pairs,
            'central_quadrics':center_polys,'central_cubic_product_rank':8,
            'A_dimensions':dimensions,'A_exact_incremental_reports':reports,'independent_full_degree5_rank':968,
            'first_Hilbert_discrepancy':'Degree9:230 instead of220. This does not assert a first nonzero off-diagonal Tor degree.',
            'general_boundary':'If some column evaluation of Phi is zero or a fourth power of a linear row form, the algebra has an exponential free or square-relation quotient.',
            'limitations':['No general finite sufficient regularity test is claimed.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_late_obstruction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: exponential quotient, Frobenius dual14641, independent central cubic products, exact agreement through8 and A9=230')


if __name__=='__main__':main()

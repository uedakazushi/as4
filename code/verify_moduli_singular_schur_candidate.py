#!/usr/bin/env python3
"""Two exact singular-Schur points and the scope of the finite AS test.

This certifies a cyclic 14641 quadratic Frobenius dual with c(R)=0 and
singular six-input Gram block.  Its three-generator core has dimensions
B3=10 and B4=17, but its cubic overlap has contraction ranks 1,1.  Therefore
the manuscript's full-contraction finite AS criterion is inapplicable.
The rank-three example also agrees with the required primal Hilbert function
through degree six, but has B3=12 and two extra cubic derivation relations.
The rank-five point fails the required Hilbert function in degree five.
The rank-three point is Koszul AS4 by the separate twelve-ideal proof in
verify_moduli_rank3_koszul.py. The point also equals the all-parameter three-square family at (i,i,i).
This script verifies the finite data and
the rank-three degeneration; it does not replace that all-degree proof.

Dependencies: Python 3, SymPy, repository moduli_tangent.py.
"""
from itertools import combinations_with_replacement, product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import relation_matrix, build_tangent_data, rank_minor


def rank(M):
    return DomainMatrix.from_Matrix(M.applyfunc(sp.expand)).convert_to(sp.QQ).rank()


def null(M):
    return DomainMatrix.from_Matrix(M.applyfunc(sp.expand)).convert_to(sp.QQ).nullspace().to_Matrix()


def word_multiples(R, n, degree):
    columns = []
    for position in range(degree-1):
        for left in product(range(n), repeat=position):
            for right in product(range(n), repeat=degree-position-2):
                for j in range(R.cols):
                    column = sp.zeros(n**degree, 1)
                    for a, b in product(range(n), repeat=2):
                        index = 0
                        for letter in left+(a,b)+right:
                            index = n*index+letter
                        column[index] = R[n*a+b, j]
                    columns.append(column)
    return sp.Matrix.hstack(*columns)


def candidate():
    triples = list(combinations_with_replacement(range(3), 3))
    F = {triple: sp.Integer(2 if triple == (0,0,1) else 0) for triple in triples}
    f = lambda i,j: sp.Matrix([F[tuple(sorted((r,i,j)))] for r in range(3)])
    J = sp.diag(sp.Rational(1,2), sp.Rational(1,2), 0)
    def A(i,j,k,l):
        return (f(i,j).T*J*f(k,l))[0]+int(i==j)*int(k==l)
    def phi(word):
        number_zero = word.count(0)
        w = [x-1 for x in word if x]
        if number_zero == 4: return sp.S.One
        if number_zero == 3: return sp.S.Zero
        if number_zero == 2: return sp.Integer(w[0] == w[1])
        if number_zero == 1:
            p = word.index(0)
            w = [x-1 for x in word[p+1:]+word[:p]]
            return F[tuple(sorted(w))]+sp.LeviCivita(*w)
        i,j,k,l = w
        return A(i,j,k,l)+A(i,l,j,k)-A(i,k,j,l)
    M = sp.Matrix(16,16,lambda a,b:phi([a//4,a%4,b//4,b%4]))
    assert M == M.T
    assert all(M[4*a+b,4*c+d] == M[4*d+a,4*b+c]
               for a,b,c,d in product(range(4),repeat=4))
    assert all(M[i,:] == M[4*i,:] for i in range(1,4))
    assert rank(M) == 6
    assert rank(sp.Matrix(4,64,list(M))) == 4
    symmetric = sp.Matrix.hstack(*[M[:,4*a+b]+M[:,4*b+a]
                                  for a in range(4) for b in range(a,4)])
    assert rank(symmetric) == 6  # c(R)=0
    basis = sp.zeros(16,6)
    for i in range(3): basis[i+1,i] = 1
    for j,(a,b) in enumerate([(2,3),(3,1),(1,2)]):
        basis[4*a+b,j+3] = sp.Rational(1,2)
        basis[4*b+a,j+3] = -sp.Rational(1,2)
    K = sp.diag(-1,-1,1)
    D = basis.T*M*basis
    assert D == sp.eye(3).row_join(sp.eye(3)).col_join(sp.eye(3).row_join(K))
    assert rank(D) == 5
    pivots = (0,1,2,3,5,6)
    R = M[:,pivots]
    assert rank(R) == 6
    return M,R


def quadratic_dual(M,R):
    dual = null(R.T).T
    assert dual.shape == (16,10)
    q3 = null(word_multiples(dual,4,3).T)
    assert q3.shape == (4,64)
    rel4 = sp.zeros(16,160)
    for prefix,j,pair in product(range(16),range(10),range(16)):
        coefficient = dual[pair,j]
        if coefficient == 0: continue
        word = 16*prefix+pair
        for a in range(4):
            rel4[4*a+word%4,10*prefix+j] += q3[a,word//4]*coefficient
    q4_basis = null(rel4.T)
    assert q4_basis.shape == (1,16)
    q4 = q4_basis*sp.kronecker_product(q3,sp.eye(4))
    assert all(sp.cancel(q4[0,i]/q4[0,0]-list(M)[i]/M[0,0]) == 0 for i in range(256))
    rel5 = sp.zeros(4,640)
    for prefix,j,pair in product(range(64),range(10),range(16)):
        coefficient = dual[pair,j]
        if coefficient == 0: continue
        word = 16*prefix+pair
        rel5[word%4,10*prefix+j] += q4[0,word//4]*coefficient
    assert rank(rel5) == 4
    return {'E3':4,'E4':1,'E5':0,'quadratic_top_equals_apolar_top':True}


def three_generator_core(R):
    wedges = [(2,3),(3,1),(1,2)]
    quaternion = sp.diag(1,1,-1)
    theta = quaternion.adjugate()
    MR = sp.zeros(16,3)
    for j,(a,b) in enumerate(wedges):
        MR[j+1,j] = MR[4*(j+1),j] = 1
        MR[4*a+b,j] -= quaternion[j,j]
        MR[4*b+a,j] += quaternion[j,j]
    assert rank(R.row_join(MR)) == 6
    Z = sp.zeros(16,1)
    Z[0] = 1
    for a,b in product(range(3),repeat=2):
        Z[4*(a+1)+(b+1)] -= theta[a,b]
    # Z=v^2+x^2+y^2-z^2 is central already modulo the MR relations.
    cubic_MR = word_multiples(MR,4,3)
    cubic_rank = rank(cubic_MR)
    for letter in range(4):
        commutator = sp.zeros(64,1)
        for word in range(16):
            commutator[4*word+letter] += Z[word]
            commutator[16*letter+word] -= Z[word]
        assert rank(cubic_MR.row_join(commutator)) == cubic_rank
    horizontal = R-MR*R[1:4,:]
    horizontal -= Z*horizontal[0,:]
    assert all(horizontal[row,j] == 0
               for row in [0,1,2,3,4,8,12] for j in range(6))
    horizontal = horizontal.extract([4*(a+1)+(b+1)
                                     for a,b in product(range(3),repeat=2)],range(6))
    core = sp.zeros(9,3)
    core[8,0] = 1
    for row,value in [(1,1),(3,1),(5,1),(7,-1)]: core[row,1] = value
    for row,value in [(0,1),(2,-1),(6,1)]: core[row,2] = value
    assert rank(core) == rank(horizontal) == rank(core.row_join(horizontal)) == 3
    assert 27-rank(word_multiples(core,3,3)) == 10
    assert 81-rank(word_multiples(core,3,4)) == 17
    left = sp.kronecker_product(sp.eye(3),core)
    right = sp.kronecker_product(core,sp.eye(3))
    overlap = null(left.row_join(-right))
    assert overlap.rows == 1
    cubic = left*overlap[0,:9].T
    assert cubic[26] != 0
    cubic /= cubic[26]
    assert cubic == sp.eye(27)[:,26]  # exactly z tensor z tensor z
    lc = sp.Matrix(9,3,lambda pair,a:cubic[9*a+pair])
    rc = sp.Matrix(9,3,lambda pair,a:cubic[3*pair+a])
    assert rank(lc) == rank(rc) == 1
    return {'quaternion_matrix':'diag(1,1,-1)',
            'central_quadratic':'v^2+x^2+y^2-z^2',
            'relations':['z^2','xy+yx+yz-zy','x^2-xz+zx'],
            'B3':10,'B4':17,'cubic_overlap':'z tensor z tensor z',
            'left_right_contraction_ranks':[1,1],
            'full_contraction_finite_AS_criterion_applies':False}


def check_rank_five():
    M,R = candidate()
    dual = quadratic_dual(M,R)
    core = three_generator_core(R)
    dims = hilbert_dimensions(R,4,5)
    assert dims == {0:1,1:4,2:10,3:20,4:35,5:59}
    data = build_tangent_data(R,coefficient_domain=sp.QQ)
    tangent = {name:rank_minor(data[name],coefficient_domain=sp.QQ)['rank']
               for name in ['mu','theta','orbit']}
    assert tangent == {'mu':44,'theta':39,'orbit':15}
    print(json.dumps({'status':'PASS','field':'Q','lambda':1,
        'cubic_nonzero_coefficients':{'F001':2},'g':[0,0,0],'P':'I3','d':1,
        'K':'diag(-1,-1,1)','apolar_contraction_ranks':[4,6,4],
        'symmetric_input_rank':6,'c_R':0,'D_rank':5,
        'actual_quadratic_dual':dual,'three_generator_core':core,
        'tangent_ranks':tangent,'primal_Hilbert_dimensions_through_degree_five':dims,
        'AS_regularity_in_target_class':False,'Koszulity':False,
        'all_degree_growth_proof':'code/verify_moduli_rank_five_boundary.py',
        'scope':'Degree-five dimension 59 excludes polynomial Hilbert series and Koszulity; independent full matrix certificate is in verify_moduli_rank_five_hilbert.py.'},
        indent=2,ensure_ascii=False))


def rank_three_candidate():
    A = sp.eye(3)-sp.ones(3)
    def pair(i,j,k,l):
        return A[i,k] if i==j and k==l else sp.S.Zero
    def phi(word):
        nz=word.count(0)
        if nz==4: return -sp.Rational(3,2)
        if nz==3: return sp.S.Zero
        if nz==2:
            w=[a-1 for a in word if a]
            return sp.Integer(w[0]==w[1])
        if nz==1:
            q=word.index(0)
            w=[a-1 for a in word[q+1:]+word[:q]]
            return sp.LeviCivita(*w)
        i,j,k,l=[a-1 for a in word]
        return pair(i,j,k,l)+pair(i,l,j,k)-pair(i,k,j,l)
    M=sp.Matrix(16,16,lambda a,b:phi([a//4,a%4,b//4,b%4]))
    assert M==M.T
    assert all(M[4*a+b,4*c+d]==M[4*d+a,4*b+c]
               for a,b,c,d in product(range(4),repeat=4))
    assert rank(M)==6
    assert rank(sp.Matrix(4,64,list(M)))==4
    sym=sp.Matrix.hstack(*[M[:,4*a+b]+M[:,4*b+a]
                          for a in range(4) for b in range(a,4)])
    assert rank(sym)==6
    basis=sp.zeros(16,6)
    for i in range(3): basis[i+1,i]=1
    for j,(a,b) in enumerate([(2,3),(3,1),(1,2)]):
        basis[4*a+b,j+3]=sp.Rational(1,2)
        basis[4*b+a,j+3]=-sp.Rational(1,2)
    D=basis.T*M*basis
    assert D==sp.eye(3).row_join(sp.eye(3)).col_join(sp.eye(3).row_join(sp.eye(3)))
    assert rank(D)==3
    relations=[]
    for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]:
        relations.append({(0,i):1,(i,0):1,(j,k):1,(k,j):-1})
    for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]:
        relations.append({(0,0):1,(j,j):-1,(k,k):-1})
    R=relation_matrix(relations)
    assert rank(R)==rank(R.row_join(M))==6
    return M,R


def hilbert_dimensions(R,n,max_degree):
    """Exact successive right quotients of the quadratic relation ideal."""
    q=sp.eye(n)
    dims={0:1,1:n}
    for degree in range(2,max_degree+1):
        rel=sp.zeros(q.rows*n,n**(degree-2)*R.cols)
        for prefix in range(n**(degree-2)):
            for j in range(R.cols):
                for a in range(n*n):
                    co=R[a,j]
                    if co==0: continue
                    word=n*n*prefix+a
                    for row in range(q.rows):
                        if q[row,word//n]:
                            rel[n*row+word%n,R.cols*prefix+j]+=q[row,word//n]*co
        nq=null(rel.T)
        q=nq*sp.kronecker_product(q,sp.eye(n))
        dims[degree]=q.rows
    return dims


def rank_three_core(R):
    Z=sp.zeros(16,1)
    Z[0]=1
    for a in range(1,4): Z[5*a]=-1
    residual=R[:,3:]-Z*sp.ones(1,3)
    squares=sp.zeros(16,3)
    for a in range(3): squares[5*(a+1),a]=1
    assert residual==squares
    MR=R[:,:3]
    cubic_MR=word_multiples(MR,4,3)
    cubic_rank=rank(cubic_MR)
    for a in range(4):
        comm=sp.zeros(64,1)
        for word in range(16):
            comm[4*word+a]+=Z[word]
            comm[16*a+word]-=Z[word]
        assert rank(cubic_MR.row_join(comm))==cubic_rank
    B=sp.zeros(9,3)
    for a in range(3): B[4*a,a]=1
    B3=word_multiples(B,3,3)
    assert 27-rank(B3)==12
    deltas=[]
    for x,y,z in [(0,1,2),(1,2,0),(2,0,1)]:
        col=sp.zeros(27,1)
        for word,co in [((x,y,z),1),((x,z,y),-1),((y,z,x),-1),((z,y,x),1)]:
            col[9*word[0]+3*word[1]+word[2]]+=co
        deltas.append(col)
    assert sum(deltas,sp.zeros(27,1))==sp.zeros(27,1)
    assert rank(B3.row_join(sp.Matrix.hstack(*deltas)))==rank(B3)+2
    return {'relations':['x^2','y^2','z^2'],'B3':12,
            'delta_relation_image_dimension_in_B3':2,
            'central_quadratic':'v^2-x^2-y^2-z^2',
            'full_contraction_finite_AS_criterion_applies':False}


def check_rank_three():
    M,R=rank_three_candidate()
    dual=quadratic_dual(M,R)
    data=build_tangent_data(R,coefficient_domain=sp.QQ)
    tangent={name:rank_minor(data[name],coefficient_domain=sp.QQ)['rank']
             for name in ['mu','theta','orbit']}
    assert tangent=={'mu':44,'theta':39,'orbit':15}
    dims=hilbert_dimensions(R,4,6)
    assert dims=={j:int(sp.binomial(j+3,3)) for j in range(7)}
    core=rank_three_core(R)
    print(json.dumps({'status':'PASS','field':'Q','F':0,'g':[0,0,0],
        'P':'I3','lambda':1,'d':'-3/2','K':'I3','D_rank':3,
        'apolar_contraction_ranks':[4,6,4],'symmetric_input_rank':6,'c_R':0,
        'actual_quadratic_dual':dual,'tangent_ranks':tangent,
        'primal_Hilbert_dimensions_through_degree_six':dims,
        'three_generator_core':core,
        'AS_regularity':'proved_by_separate_twelve_ideal_filtration',
        'Koszulity':'proved_by_separate_twelve_ideal_filtration',
        'proof_verifier':'code/verify_moduli_rank3_koszul.py',
        'alternative_all_parameter_proof':'code/verify_moduli_three_square_boundary.py',
        'scope':'This call checks finite data and Hilbert agreement only; the separate verifier and manuscript Tor proof establish AS regularity.'},
        ensure_ascii=False,indent=2))


def verify_rank_three_degeneration(endpoint=None):
    """Check an algebraic Schur-source curve to the rank-three candidate.

    The parameter lambda is on the etale branch lambda(0)=1 of the
    displayed equation lambda^2=L(t).  The conclusion is membership in
    the closure Y, not AS regularity at the special point.
    """
    t, lam = sp.symbols('t lam')
    one = sp.ones(3,1)
    C = sp.eye(3)-sp.ones(3)
    r = t**4-2*t**2+4
    L = (t**2-2)**2*(t**2+2)*(t**4+2)/(4*r)
    H = C/t**2
    h = 4*one/(t*r)
    g = -2*t*one/r
    P = sp.Matrix(3,3,lambda i,j:4/r if i==j else -2*t**2/r)
    d = -24/r**2
    def fhat(i,j):
        return sp.Matrix([sp.Integer(1) if i==j==a else
                          -t**2/2 if len({a,i,j})==3 else sp.S.Zero
                          for a in range(3)])
    f = lambda i,j:t*fhat(i,j)
    wedges = [(1,2),(2,0),(0,1)]
    K = sp.Matrix(3,3,lambda a,b:sp.expand((
        fhat(wedges[a][0],wedges[b][1]).T*C*fhat(wedges[a][1],wedges[b][0])
        - fhat(wedges[a][0],wedges[b][0]).T*C*fhat(wedges[a][1],wedges[b][1])
    )[0]))
    expected_K = sp.Matrix(3,3,lambda i,j:1 if i==j else t**4/4)
    assert K == expected_K
    z = lambda e:sp.cancel(sp.expand(e)) == 0
    assert all(z(e) for e in H*g-h)
    assert z((g.T*H*g)[0]-d)
    assert all(z(P[i,j]-(h.T*f(i,j))[0]) for i,j in product(range(3),repeat=2))
    assert all(z(e) for e in (L*sp.eye(3)-K*P)*H+K)
    assert all(z(e) for e in P-H.inv()-L*K.inv())
    # Also verify the inverse-curvature decomposition.  The denominator
    # is 1-t^2/2 for the chosen coefficient F012=-t^3/2.
    q = t**4/4
    den = (1-q)*(1+2*q)
    x, y = (1+q)/den, -q/den
    alpha = -(x+2*y/t**2)/(1-t**2/2)
    beta = (x-alpha*t**2/2)/t
    Fb = sp.Matrix(3,3,lambda i,j:beta*sum(f(i,j)))
    assert all(z(e) for e in K.inv()-alpha*H.inv()-Fb)
    assert z(L*alpha+1)
    pairs = [(0,0),(1,1),(2,2),(0,1)]
    columns = [sp.Matrix([f(i,j)[a] for i,j in pairs]) for a in range(3)]
    columns.append(sp.Matrix([H.inv()[i,j] for i,j in pairs]))
    source_minor = sp.Matrix.hstack(*columns).det()
    assert z(source_minor-t**5*(t**2-2)/4)
    assert all(z(e) for e in h-L*beta*one)
    det_D = -(L*sp.eye(3)-K*P).det()
    assert z(det_D+t**6*K.det()/2)
    assert sp.cancel(L).subs(t,0) == 1
    assert P.subs(t,0) == sp.eye(3)
    assert g.subs(t,0) == sp.zeros(3,1)
    assert d.subs(t,0) == -sp.Rational(3,2)
    def pair(i,j,k,l):
        return sp.expand((fhat(i,j).T*C*fhat(k,l))[0])
    def phi(word):
        nz = word.count(0)
        w = [a-1 for a in word if a]
        if nz == 4: return d
        if nz == 3: return g[w[0]]
        if nz == 2: return P[w[0],w[1]]
        if nz == 1:
            p = word.index(0)
            w = [a-1 for a in word[p+1:]+word[:p]]
            return t*fhat(w[1],w[2])[w[0]]+lam*sp.LeviCivita(*w)
        i,j,k,l = w
        return pair(i,j,k,l)+pair(i,l,j,k)-pair(i,k,j,l)
    tensor = sp.Matrix(16,16,lambda a,b:phi([a//4,a%4,b//4,b%4]))
    # Every tensor coefficient is regular at t=0 before choosing lambda.
    assert all(sp.cancel(e).as_numer_denom()[1].subs(t,0) != 0 for e in tensor)
    assert all(z(tensor[4*a+b,4*c+d]-tensor[4*d+a,4*b+c])
               for a,b,c,d in product(range(4),repeat=4))
    special = tensor.subs({t:0,lam:1})
    def expected_phi(word):
        nz = word.count(0)
        w = [a-1 for a in word if a]
        if nz == 4: return -sp.Rational(3,2)
        if nz == 3: return sp.S.Zero
        if nz == 2: return sp.Integer(w[0]==w[1])
        if nz == 1:
            p = word.index(0)
            w = [a-1 for a in word[p+1:]+word[:p]]
            return sp.LeviCivita(*w)
        def a(i,j,k,l): return C[i,k] if i==j and k==l else sp.S.Zero
        i,j,k,l=w
        return a(i,j,k,l)+a(i,l,j,k)-a(i,k,j,l)
    expected = sp.Matrix(16,16,lambda a,b:expected_phi([a//4,a%4,b//4,b%4]))
    assert special == expected
    if endpoint is not None: assert special == endpoint
    fixed_indices = [0, 1, 2, 3, 5, 10]
    assert special.extract(fixed_indices, fixed_indices).det() == -sp.Rational(1,2)
    assert rank(special) == 6
    assert rank(sp.Matrix(4,64,list(special))) == 4
    R = special[:,special.rref()[1]]
    data = build_tangent_data(R,coefficient_domain=sp.QQ)
    tangent = {name:rank_minor(data[name],coefficient_domain=sp.QQ)['rank']
               for name in ['mu','theta','orbit']}
    assert tangent == {'mu':44,'theta':39,'orbit':15}
    return {'field':'Q(t,lambda), lambda^2=L(t)',
            'lambda_squared':str(L),'lambda_at_zero':1,
            'schur_equations':True,'inverse_curvature_decomposition':True,
            'all_256_top_coefficients_regular':True,
            'special_top_matches_rank_three_candidate':True,
            'det_D':'-t^6*det(K)/2',
            'endpoint_fixed_Gram_minor':'-1/2',
            'source_four_column_minor':'t^5*(t^2-2)/4',
            'special_tangent_ranks':tangent,
            'special_point_in_Y':True,
            'special_point_regular_in_X3':True,
            'AS_regularity_at_special_point':'true_by_separate_three_square_and_twelve_ideal_proofs'}


if __name__ == '__main__':
    check_rank_five()
    check_rank_three()
    print(json.dumps(verify_rank_three_degeneration(rank_three_candidate()[0]), indent=2))


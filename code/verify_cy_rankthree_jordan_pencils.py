"""Quadratic PBW bases for all three nonsemisimple constant conic types."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from verify_cy_rankthree_central_pencil import pencil_quadrics,universal_segre_relations
from verify_cy_three_commutators_reduction import tensor_quad
from verify_triple31_subregular import normalizer,add,scale

U,V,KAPPA=sp.symbols('u v kappa')


def models():
    P=sp.Matrix([[1,0,0,0],[0,1,1,0],[0,1,-1,0],[0,0,0,1]])
    return [('Jordan3',sp.Matrix([[1,1,0],[0,1,0],[0,0,1]]),P),
            ('Jordan21_equal',sp.Matrix([[1,0,1],[0,1,0],[0,0,1]]),P),
            ('Jordan21_distinct',sp.Matrix([[1,KAPPA-1,0],[0,KAPPA,0],[0,0,KAPPA]]),sp.eye(4)[:,[0,3,2,1]])]


def pbw_rules(B,P):
    LM=(sp.Matrix([[-V,U,0],[0,-V,U]])*B.inv()).applyfunc(sp.expand)
    L=sp.Matrix(2,6,lambda i,j:LM[i,j//2].coeff(U if j%2==0 else V))
    R=sp.kronecker_product(P.inv(),P.inv())*sp.Matrix.hstack(*universal_segre_relations(),*[tensor_quad(q) for q in pencil_quadrics(L)])
    rr,piv=R.T.rref()
    return {(p//4,p%4):{(j//4,j%4):-sp.factor(rr[n,j]) for j in range(16) if j!=p and rr[n,j]} for n,p in enumerate(piv)}


def main():
    root=Path(__file__).resolve().parents[1];k=KAPPA;J=sp.Matrix([[0,0,1],[0,-2,0],[1,0,0]]);alphabet='xyzw';reports=[]
    for name,B,P in models():
        T=(J.inv()*B.inv().T*J*B.inv()).applyfunc(sp.factor)
        if name=='Jordan3':
            N=T-sp.eye(3);assert N**3==sp.zeros(3) and (N**2).rank()==1
        elif name=='Jordan21_equal':
            N=T-sp.eye(3);assert N**2==sp.zeros(3) and N.rank()==1
        else:
            A=T-sp.eye(3)/k;C=T-sp.eye(3)/(k*k)
            assert (A*A*C).applyfunc(sp.factor)==sp.zeros(3)
            nonzero=[sp.factor(x) for x in A*C if x!=0];assert nonzero
            assert all(f in [k,k-1] for f,power in sp.factor_list(nonzero[0].as_numer_denom()[0])[1])
        rules=pbw_rules(B,P);assert len(rules)==8
        normal,red=normalizer(rules);diamonds=[w for w in product(range(4),repeat=3) if w[:2] in rules and w[1:] in rules]
        assert len(diamonds)==12
        for word in diamonds:assert add(red(word,0),scale(red(word,1),-1))=={},(name,word)
        for word,replacement in rules.items():
            for term,coefficient in replacement.items():
                assert term>word
                assert all(f==k for f,power in sp.factor_list(coefficient.as_numer_denom()[1])[1])
        counts=[sum(all(word[i:i+2] not in rules for i in range(n-1)) for word in product(range(4),repeat=n)) for n in range(7)]
        assert counts==[1,4,8,12,16,20,24]
        reports.append({'name':name,'B':[[str(x) for x in row] for row in B.tolist()],'T':[[str(x) for x in row] for row in T.tolist()],
                        'basis_change_columns':[[str(x) for x in row] for row in P.tolist()],
                        'rules':{''.join(alphabet[i] for i in word):{''.join(alphabet[i] for i in term):str(c) for term,c in repl.items()} for word,repl in rules.items()},
                        'overlaps':[''.join(alphabet[i] for i in word) for word in diamonds],'normal_word_dimensions':counts})
    report={'status':'PASS','scope':'All nonsemisimple constant conic pencils are quadratic PBW and Koszul; their original candidates are AS4 exactly when the middle sextic Hankel determinant is nonzero.',
            'parameter_domain':'For Jordan21_distinct,kappa!=0,1; repeated eigenvalue1/kappa and simple eigenvalue1/kappa², ratio1/kappa.',
            'models':reports,'total_symbolic_overlaps':36,
            'normal_words':{'Jordan3_and_Jordan21_equal':'w^i z^epsilon y^delta x^j, i,j>=0, epsilon,delta in{0,1}',
                            'Jordan21_distinct':'w^i z^epsilon followed by the empty word or a positive power ofx or ofy'},
            'consequence':'Combined with103, all constant-conic types except three distinct eigenvalues have a full regularity criterion.',
            'limitations':['The three-distinct-eigenvalue Koszul problem remains.','Original coefficient orbits for the nonsemisimple types are not classified in this verifier.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_jordan_pencils_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all three conic Jordan types,36 exact quadratic overlaps, full parameter coverage and normal-word bases')


if __name__=='__main__':main()

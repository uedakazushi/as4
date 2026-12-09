#!/usr/bin/env python3
"""Exhaustive regularity reduction for quadruple scalar +/-1, Jordan22."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur, constant_eliminate
from verify_unipotent_untwist import WORDS, flatten
from verify_x_full22 import exact_hilbert_from_coefficients


def exact_zero(M):
    return all(s.expand(z)==0 for z in M)


def rank_one_substitution(B,variables,v):
    solved=s.solve(list(B-s.Matrix(v)*s.Matrix(v).T),variables)
    assert exact_zero(B.subs(solved)-s.Matrix(v)*s.Matrix(v).T)
    assert len(solved)==10
    return solved


def main():
    records={}; c=s.symbols('c0:26');v=s.symbols('v0:4')
    weights=[0,1,0,1];pw=[weights[j//4]+weights[j%4] for j in range(16)]
    idx={k:[j for j in range(16) if pw[j]==k] for k in range(3)}
    T=s.zeros(8)
    for a,b in itertools.product(range(2),repeat=2):
        j=2*a+b;i=idx[1].index(4*(2*a)+(2*b+1));k=idx[1].index(4*(2*a+1)+2*b)
        T[i,j]=T[k,j]=T[i,4+j]=1;T[k,4+j]=-1
    assert T.det()!=0
    for lam in [1,-1]:
        basis,markers=coordinate_basis((2,2),lam)
        assert basis.cols==26
        F=flatten(basis,c)
        assert F==F.T
        assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>2)
        top=s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==2 else 0)
        B=top[idx[0],idx[2]];C=top[idx[1],idx[1]]
        assert B==B.T
        variables=[c[j] for j in [3,5,9,11,13,16,20,21,23,25]]
        assert top.free_symbols==set(variables)
        assert s.Matrix(list(B)).jacobian(variables).rank()==10
        transformed=(T.T*C*T).applyfunc(s.expand);D=transformed[4:,4:]/2
        assert exact_zero(transformed[:4,:4]+2*B)
        assert transformed[:4,4:]==s.zeros(4) and transformed[4:,:4]==s.zeros(4)
        assert s.Matrix(list(D)).jacobian(variables).rank()==10
        sub=rank_one_substitution(B,variables,v);Dr=D.subs(sub).applyfunc(s.expand)
        det=s.factor(Dr.det())
        expected=(-8*(v[1]-v[2])**2*(v[0]*v[3]-v[1]*v[2])**2
                  *(4*v[0]*v[3]-(v[1]+v[2])**2)) if lam==1 else (
                  -8*(v[0]*v[3]-v[1]*v[2])**2*(2*v[0]*v[3]-v[1]**2-v[2]**2)**2)
        assert s.expand(det-expected)==0
        zerotop=F.subs({z:0 for z in variables})
        assert zerotop[:,idx[2]]==s.zeros(16,4)
        cases={'comm':(0,1,-1,0),'symmetric':(0,1,1,0),'jordan':(1,1,-1,0)} if lam==1 else {'quarter':(0,1,s.I,0)}
        regular={}
        for name,value in cases.items():
            top_sub={k:z.subs(dict(zip(v,value))) for k,z in sub.items()}
            leading=top.subs(top_sub)
            assert leading.rank()==6
            vec=leading.reshape(256,1)
            assert vec.reshape(4,64).rank()==4 and vec.reshape(64,4).rank()==4
            R,pivots=leading.rref();R=R[:6,:]
            descending=[4,8,12,9,13,14]
            assert R[:,descending].det()!=0
            R=(R[:,descending].inv()*R).applyfunc(s.expand)
            assert R[:,descending]==s.eye(6)
            for i,lhs in enumerate(descending):
                assert all(j<=lhs for j in range(16) if R[i,j]!=0)
                assert all(j//4<=j%4 for j in range(16) if R[i,j]!=0 and j!=lhs)
            # Actual relation in the kernel plane, not merely its leading term.
            actual=F.subs(top_sub)[idx[2],:]
            r=s.zeros(1,16)
            for j,z in zip(idx[0],value):r[j]=z
            assert s.Matrix.vstack(actual,r).rank()==1
            regular[name]={'v':list(map(str,value)),
                'top_substitution':{str(k):str(z) for k,z in top_sub.items()},
                'ordered_rewriting_relations':[[str(z) for z in R.row(i)] for i in range(6)],
                'flattening_ranks':[4,6,4]}
        # Rank-one product plane: retain every lower coordinate.
        prod={k:z.subs(dict(zip(v,(0,1,0,0)))) for k,z in sub.items()}
        G=F.subs(prod);ids=[2,3,6,7,9]
        E,rest,minor=schur(G,ids)
        assert minor==-lam and E==E.T
        zr=[i for i in range(E.rows) if E[i,i]==0]
        eq=[E[i,j] for i in zr for j in range(E.cols)]
        order=[c[0],c[4],c[12],c[2],c[10],c[8],c[19],c[22],c[24]] if lam==1 else [c[4],c[12],c[2],c[10],c[8],c[19],c[22]]
        sub1,res=constant_eliminate(eq,order)
        assert res==[]
        G=G.subs(sub1,simultaneous=True).applyfunc(s.expand)
        E=E.subs(sub1,simultaneous=True).applyfunc(s.expand)
        prod_record={'top_substitution':{str(k):str(z) for k,z in prod.items()},
                     'first_elimination':{str(k):str(z) for k,z in sub1.items()}}
        if lam==1:
            zr=[i for i in range(E.rows) if E[i,i]==0]
            eq=[E[i,j] for i in zr for j in range(E.cols)]
            sub2,res=constant_eliminate(eq,[c[1],c[7],c[17]])
            assert res==[]
            assert sub2=={c[1]:-c[15]*c[6],c[7]:c[18]*c[6],c[17]:-c[15]*c[18]}
            E=E.subs(sub2,simultaneous=True).applyfunc(s.expand)
            assert all(E[i,j]==0 for i in range(E.rows) for j in range(E.cols) if (rest[i],rest[j])!=(8,8))
            assert E[rest.index(8),rest.index(8)]==-c[14]-c[15]**2
            r=s.zeros(1,16);r[2]=1
            assert s.Matrix.vstack(G[idx[2],:],r).rank()==1
            prod_record['second_elimination']={str(k):str(z) for k,z in sub2.items()}
            prod_record['obstruction']='rank six forces nonzero Schur entry at 20,20; actual 02 and 20 relations'
        else:
            support=[0,8,10];a,b,d=s.symbols('a b d')
            sub2={c[0]:a*a-2*c[6]**2,c[1]:a*b+c[15]*c[6],c[7]:a*d+c[18]*c[6],
                  c[14]:b*b-c[15]**2,c[17]:b*d-c[15]*c[18],c[24]:d*d-2*c[18]**2}
            E=E.subs(sub2,simultaneous=True).applyfunc(s.expand)
            expectedE=s.zeros(E.rows);h=s.Matrix([a,b,d])
            for i,j in itertools.product(range(3),repeat=2):expectedE[rest.index(support[i]),rest.index(support[j])]=h[i]*h[j]
            assert E==expectedE
            G=G.subs(sub2,simultaneous=True).applyfunc(s.expand)
            rows=ids+[0];R=G[rows,:];assert s.factor(G[rows,rows].det())==a*a
            K=s.QQ.frac_field(a,b,d,c[6],c[15],c[18])
            # Whole flattening rowspace agrees over this generic field.
            right=(G[:,rows]*G[rows,rows].inv()*R-G).applyfunc(s.cancel)
            assert right==s.zeros(16)
            rels=[[(j//4,j%4,K.from_sympy(R[i,j])) for j in range(16) if R[i,j]!=0] for i in range(6)]
            dims,ranks=exact_hilbert_from_coefficients(rels,K,4)
            assert dims==[1,4,10,20,40]
            prod_record.update(rank_one_parametrization={str(k):str(z) for k,z in sub2.items()},
                               parameters=list(map(str,[a,b,d,c[6],c[15],c[18]])),generic_dimensions=dims,degree_ranks=ranks,
                               specialization='Full polynomial 16-row flattening specializes with degree-four quotient dimension at least 40, including a=0.')
        records[str(lam)]={'markers':markers,'top_variables':list(map(str,variables)),
            'B':[[str(z) for z in B.row(i)] for i in range(4)],
            'D':[[str(z) for z in D.row(i)] for i in range(4)],
            'rank_one_substitution':{str(k):str(z) for k,z in sub.items()},'det_D_rank_one':str(det),
            'regular_top_types':regular,'product_exclusion':prod_record}
    result={'status':'PASS','jordan_type':[2,2],'scalars':records,
            'limitations':'Binary congruence exhaustion and syzygy/PBW sufficiency proved in text. Full centralizer orbits and independent audit remain.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple22_regularity_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all scalar +/-1 Jordan22 top types and degeneracies; complete rank-six regularity criterion')


if __name__=='__main__':main()

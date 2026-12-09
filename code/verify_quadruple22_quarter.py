#!/usr/bin/env python3
"""Uniform Pfaffian obstruction for both quarter roots and Jordan type 22."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_unipotent_untwist import WORDS, flatten


def pfaffian4(M,indices):
    a,b,c,d=indices
    return s.expand(M[a,b]*M[c,d]-M[a,c]*M[b,d]+M[a,d]*M[b,c])


def main():
    basis,markers=coordinate_basis((2,2),s.I)
    opposite,markers2=coordinate_basis((2,2),-s.I)
    assert basis.cols==22 and markers==markers2
    assert basis.conjugate().applyfunc(s.expand)==opposite
    c=s.symbols('c0:22')
    F=flatten(basis,c)
    weights=[0,1,0,1]
    pw=[weights[j//4]+weights[j%4] for j in range(16)]
    assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>2)
    top=s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==2 else 0)
    idx={k:[j for j in range(16) if pw[j]==k] for k in range(3)}
    B=top[idx[0],idx[2]];C=top[idx[1],idx[1]]
    assert B==-B.T and C==-C.T
    variables=[c[j] for j in [4,8,10,12,18,20]]
    assert set(variables)==top.free_symbols
    assert [markers[j] for j in [4,8,10,12,18,20]]==['0013','0031','0033','0123','0233','0323']
    assert s.Matrix(list(B)).jacobian(variables).rank()==6
    a,b,z,d,e,h=variables
    expected=s.Matrix([[0,a,b,z],[-a,0,-s.I*(z+d),e],
                       [-b,s.I*(z+d),0,s.I*(e+h)],[-z,-e,-s.I*(e+h),0]])
    assert (B-expected).applyfunc(s.expand)==s.zeros(4)
    monomials=[a*b for j,a in enumerate(variables) for b in variables[j:]]
    pfaffians=[];labels=[]
    for name,M in [('B',B),('C',C)]:
        for indices in itertools.combinations(range(M.rows),4):
            pfaffians.append(pfaffian4(M,indices));labels.append((name,indices))
    coefficients=s.Matrix([[p.coeff(m) for m in monomials] for p in pfaffians])
    selected=list(coefficients.T.rref()[1])
    assert len(selected)==21
    minor=coefficients[selected,:]
    assert s.factor(minor.det())==-243
    chosen=s.Matrix([pfaffians[j] for j in selected])
    assert (minor*s.Matrix(monomials)-chosen).applyfunc(s.expand)==s.zeros(21,1)
    witnesses=minor.inv()
    assert (witnesses*chosen-s.Matrix(monomials)).applyfunc(s.expand)==s.zeros(21,1)
    remaining=F.subs({v:0 for v in variables})
    assert all(remaining[:,j]==s.zeros(16,1) for j in idx[2])
    assert all(remaining[i//16,i%16]==0 for i,w in enumerate(WORDS)
               if sum(weights[j] for j in w)>=2)
    result={'status':'PASS','scalar_eigenvalues':['I','-I'],'jordan_type':[2,2],
            'full_candidate_dimension':22,'top_coordinate_words':['0013','0031','0033','0123','0233','0323'],
            'top_variables':list(map(str,variables)),
            'B':[[str(x) for x in B.row(i)] for i in range(4)],
            'C':[[str(x) for x in C.row(i)] for i in range(8)],
            'quadratic_monomials':list(map(str,monomials)),
            'selected_pfaffians':[labels[j] for j in selected],
            'coefficient_matrix':[[str(x) for x in minor.row(i)] for i in range(21)],
            'determinant':'-243','monomial_witness_matrix':[[str(x) for x in witnesses.row(i)] for i in range(21)],
            'free_quotient_generators':['x1','x3'],
            'limitations':'Rank degeneration and growth implication proved in text; independent audit pending; scalar +/-1 remain.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple22_quarter_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: uniform 21-dimensional Pfaffian span excludes both quarter-root Jordan22 cases')


if __name__=='__main__':
    main()

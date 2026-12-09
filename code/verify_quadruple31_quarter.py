#!/usr/bin/env python3
"""All quarter-root scalar eigenvalues with Jordan type (3,1)."""
import json
from pathlib import Path

import sympy as s
from verify_unipotent_untwist import WORDS, INDEX, invariant_basis, flatten, peel_squares
from verify_triple31_jordan import act


def coordinate_basis(partition, lam):
    B = invariant_basis(partition, lam)
    rows = B.T.rref()[1]
    B = (B * B[list(rows), :].inv()).applyfunc(s.expand)
    assert B[list(rows), :] == s.eye(B.cols)
    return B, [''.join(map(str, WORDS[i])) for i in rows]


def main():
    B, markers = coordinate_basis((3,1), s.I)
    conjugate, markers2 = coordinate_basis((3,1), -s.I)
    assert markers == markers2
    assert B.conjugate().applyfunc(s.expand) == conjugate
    assert markers == '0001 0002 0003 0012 0013 0021 0023 0031 0032 0033 0113 0123 0133 0233 0313 0333'.split()
    c = s.symbols('c0:16')
    F = flatten(B, c).applyfunc(s.expand)
    weights = [0,1,2,1]
    pw = [weights[i//4]+weights[i%4] for i in range(16)]
    assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>4)
    top = s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==4 else 0)
    ids = [3,12,11,14,5,7,13,15]
    assert 2*sum(pw[j] for j in ids)==32
    assert s.factor(top[ids,ids].det()) == -c[13]**8
    exceptional, square_steps = peel_squares(F.subs({c[11]:0,c[13]:0}), c)
    wanted = F.subs({c[11]:0,c[13]:0,c[3]:0,c[5]:0,c[6]:0,c[8]:0})
    assert exceptional == wanted.applyfunc(s.expand)
    assert all(exceptional[:,j]==s.zeros(16,1) for j in [10,11,14])

    F = F.subs(c[11],1)
    rows = [1,2,3,6,7,11]
    rest = [j for j in range(16) if j not in rows]
    A = F[rows,rows]
    assert s.factor(A.det()) == 1
    E = (F[rest,rest]-F[rest,rows]*A.inv()*F[rows,rest]).applyfunc(s.expand)
    # These substitutions use only nonzero numerical pivots; no branch of
    # parameter space is lost. The final residual is one explicit product.
    sub = {c[13]:0,c[15]:0,c[3]:-c[5],c[6]:-s.I*c[8],
           c[12]:-(1+s.I)*c[14]/2,c[9]:(-1+s.I)*c[14]*c[8]/2,
           c[1]:(1-s.I)*c[10]*c[5],
           c[4]:-2*s.I*c[10]*c[8]+(1-s.I)*c[14]*c[5]/2-s.I*c[7]-c[8]**2,
           c[0]:-2*c[10]*c[5]*c[8]-(1+s.I)*c[14]*c[5]**2/2
                 -(1+s.I)*c[5]*c[7]+s.I*c[5]*c[8]**2}
    equations = list(dict.fromkeys(e for e in E if e!=0))
    working = equations[:]
    solved = {}
    for variable in [c[13],c[3],c[6],c[15],c[9],c[12],c[1],c[4],c[0]]:
        working = [s.expand(e.subs(solved, simultaneous=True)) for e in working]
        equation = next(e for e in working if s.diff(e,variable)!=0
                        and not s.diff(e,variable).free_symbols)
        value = s.expand(variable-equation/s.diff(equation,variable))
        solved = {k:s.expand(v.subs(variable,value)) for k,v in solved.items()}
        solved[variable]=value
    assert set(solved)==set(sub)
    assert all(s.expand(solved[k]-sub[k])==0 for k in sub)
    product = (c[8]-s.I*c[10])*(2*c[10]*c[8]+c[14]*c[5]+2*c[7]-s.I*c[8]**2)
    residual = [s.factor(e.subs(sub,simultaneous=True)) for e in equations]
    nonzero = [e for e in residual if e!=0]
    assert nonzero
    multipliers = [s.cancel(e/product) for e in nonzero]
    assert all(not a.free_symbols and a!=0 for a in multipliers)

    # Highest weight quantum polynomial relations, hence exactly 20 ordered
    # degree-three monomials for the text's syzygy/Diamond sufficiency proof.
    leading = F.subs({v:0 for v in F.free_symbols})
    R, pivots = leading.rref()
    expected = s.zeros(6,16)
    for j,(left,right) in enumerate([(1,4),(2,8),(3,12),(6,9),(7,13),(11,14)]):
        expected[j,left]=1
        expected[j,right]=s.I if left in [3,7,11] else -1
    assert R[:6,:] == expected and len(pivots)==6
    newweights=[0,2,4,1]
    fullvector=F.reshape(256,1)
    assert all(fullvector[j]==leading[j//16,j%16] for j,w in enumerate(WORDS)
               if sum(newweights[k] for k in w)>=7)
    assert leading.reshape(4,64).rank()==4 and leading.reshape(64,4).rank()==4

    vector = (B*s.Matrix(c)).subs({**sub,c[11]:1},simultaneous=True)
    f = {w:vector[j] for j,w in enumerate(WORDS) if vector[j]!=0}
    r=s.Symbol('r',nonzero=True)
    u,v,w=s.symbols('u v w')
    Q=s.Matrix([[1,0,u,v],[0,1,0,0],[0,0,1,0],[0,0,w,r]])
    transformed=act(f,[Q]*4)
    coords=[s.expand(transformed.get(tuple(map(int,m)),0)/r) for m in markers]
    assert coords[11]==1
    rebuilt=B*s.Matrix(coords)
    assert all(s.expand(transformed.get(word,0)/r-rebuilt[j])==0 for j,word in enumerate(WORDS))
    assert s.expand(coords[5]-(c[5]+(1+s.I)*v)/r)==0
    assert s.expand(coords[14]-(r*c[14]-2*w))==0
    assert s.expand(coords[7]-(c[7]-(1+s.I)*c[14]*v/2+(c[5]+(1+s.I)*v)*w/r))==0
    assert coords[8]==c[8] and coords[10]==c[10]
    normalization={v:-c[5]/(1+s.I),w:r*c[14]/2}
    normalized=[s.expand(x.subs(normalization,simultaneous=True)) for x in coords]
    assert normalized[5]==normalized[14]==0
    assert s.expand(normalized[7]-c[7]-c[14]*c[5]/2)==0
    assert s.expand(normalized[2]-c[2]+(1+s.I)*c[14]*c[8]*c[5]/2
                    +2*(c[10]+s.I*c[8])*u)==0

    a,b,h,d=s.symbols('a b h d')
    canonical={c[2]:d,c[5]:0,c[7]:h,c[8]:b,c[10]:a,c[14]:0}
    coeffs=s.Matrix(c).subs({**sub,c[11]:1},simultaneous=True).subs(canonical)
    expected=s.zeros(16,1)
    for j,val in {2:d,4:-2*s.I*a*b-s.I*h-b*b,6:-s.I*b,7:h,8:b,10:a,11:1}.items():
        expected[j]=val
    assert coeffs==expected
    for branch in [{b:s.I*a},{h:-a*b+s.I*b*b/2,d:0}]:
        assert s.expand(product.subs(canonical).subs(branch))==0
    remaining=s.Matrix(coords).subs(canonical).subs({v:0,w:0})-expected
    target=s.zeros(16,1)
    target[2]=-2*(a+s.I*b)*u
    assert remaining.applyfunc(s.expand)==target.applyfunc(s.expand)

    result={'status':'PASS','coordinate_words':markers,
            'basis':[{''.join(map(str,word)):str(B[j,k]) for j,word in enumerate(WORDS) if B[j,k]!=0}
                     for k in range(16)],
            'conjugate_scalar':'replace I by -I; full conjugate basis checked',
            'rank_exclusion_minor':'-c13^8','rank_exclusion_indices':ids,
            'zero_volume_square_steps':square_steps,'schur_pivot_determinant':'1',
            'linear_solution':{str(k):str(val) for k,val in sub.items()},
            'remaining_condition':str(product),'residual_multipliers':list(map(str,multipliers)),
            'full_centralizer_action':list(map(str,coords)),
            'canonical_coordinates':list(map(str,expected)),
            'class_set':'for each lambda=I,-I: k^3 disjoint union k x k*',
            'stabilizers':['Gm^2 x Ga^2','Gm^2 x Ga'],
            'limitations':'Independent audit pending; lambda=1,-1 and other Jordan types are separate tasks.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple31_quarter_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: both quarter-root scalars, all Jordan31 rank branches, normal forms and stabilizers')


if __name__=='__main__':
    main()

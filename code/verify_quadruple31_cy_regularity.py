#!/usr/bin/env python3
"""Exhaustive degenerate exclusions for CY scalar and Jordan type (3,1)."""
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_unipotent_untwist import WORDS, flatten, peel_squares
from verify_x_full22 import exact_hilbert_from_coefficients


def constant_eliminate(equations, order):
    """Every eliminated equation has a nonzero numerical coefficient."""
    solved = {}
    for variable in order:
        equations = [s.expand(e.subs(solved, simultaneous=True)) for e in equations]
        equation = next(e for e in equations if s.diff(e,variable)!=0
                        and not s.diff(e,variable).free_symbols)
        value=s.expand(variable-equation/s.diff(equation,variable))
        solved={k:s.expand(v.subs(variable,value)) for k,v in solved.items()}
        solved[variable]=value
    residual=[s.factor(e.subs(solved,simultaneous=True)) for e in equations]
    return solved,list(dict.fromkeys(e for e in residual if e!=0))


def schur(F, ids):
    rest=[j for j in range(16) if j not in ids]
    K=F[ids,ids]
    return (F[rest,rest]-F[rest,ids]*K.inv()*F[ids,rest]).applyfunc(s.expand),rest,s.factor(K.det())


def main():
    B,markers=coordinate_basis((3,1),s.S.One)
    assert B.cols==18
    c=s.symbols('c0:18')
    initial=flatten(B,c)
    F,first_square=peel_squares(initial,c)
    assert F==initial.subs(c[6],0)
    weights=[0,1,2,1]
    pw=[weights[i//4]+weights[i%4] for i in range(16)]
    assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>4)
    top=s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==4 else 0)
    idx={k:[j for j,v in enumerate(pw) if v==k] for k in range(5)}
    smallB=top[idx[1],idx[3]]
    smallC=top[idx[2],idx[2]]
    assert smallB.det()==0
    assert s.factor(smallB[[0,1],[0,2]].det())==-c[12]**2
    assert s.factor(smallB[[1,3],[2,3]].det())==-(c[14]**2+c[16]**2)
    assert s.factor(smallC[[0,2,5],[0,4,5]].det())==-c[14]**3
    # C=0 forces every highest coefficient zero, so rank B=3 cannot occur.
    assert s.Matrix(list(smallC)).jacobian([c[12],c[14],c[16]]).rank()==3

    # Exceptional c14!=0 branch. Both signs are related by exact conjugation.
    exceptional=F.subs({c[12]:0,c[14]:1,c[16]:s.I})
    E,rest,det=schur(exceptional,[2,3,7,11,15])
    assert det==s.I and E==E.T
    zero_rows=[i for i in range(E.rows) if E[i,i]==0]
    equations=[E[i,j] for i in zero_rows for j in range(E.cols)]
    sub1,residual=constant_eliminate(equations,[c[4],c[7],c[11],c[1],c[3],c[5]])
    assert residual==[]
    expected1={c[1]:-c[9]**2/2,c[11]:-(1-s.I)*c[9]/2,c[3]:s.I*c[9]**2/2,
               c[4]:0,c[7]:-s.I*c[9],c[5]:-s.I*(c[13]*c[9]+c[8])}
    assert all(s.expand(sub1[k]-v)==0 for k,v in expected1.items())
    E=E.subs(sub1,simultaneous=True).applyfunc(s.expand)
    zero_rows=[i for i in range(E.rows) if E[i,i]==0]
    equations=[E[i,j] for i in zero_rows for j in range(E.cols)]
    sub2,residual=constant_eliminate(equations,[c[8],c[0]])
    assert residual==[]
    assert s.expand(sub2[c[8]]+(1-s.I)*c[13]*c[9]/2)==0
    assert s.expand(sub2[c[0]]+s.I*c[13]*c[9]**2)==0
    E=E.subs(sub2,simultaneous=True).applyfunc(s.expand)
    remaining=[rest.index(0),rest.index(12)]
    assert all(E[i,j]==0 for i in range(E.rows) for j in range(E.cols)
               if i not in remaining or j not in remaining)
    obstruction=c[2]+(1-s.I)*c[15]*c[9]/2-s.I*c[17]*c[9]**2/2
    assert s.expand(E[remaining,remaining].det()+2*s.I*obstruction**2)==0
    final={c[2]:s.I*c[9]*((1+s.I)*c[15]+c[17]*c[9])/2}
    FF=exceptional.subs(sub1,simultaneous=True).subs(sub2,simultaneous=True).subs(final).applyfunc(s.expand)
    outside=[j for j in range(16) if j not in [0,3,12,15]]
    projection=FF[:,outside]
    constant=projection.subs({v:0 for v in projection.free_symbols})
    rows=list(constant.T.rref()[1]);cols=list(constant.rref()[1])
    assert len(rows)==len(cols)==3
    minor=s.factor(projection[rows,cols].det())
    assert minor!=0 and not minor.free_symbols
    remainder=projection-projection[:,cols]*projection[rows,cols].inv()*projection[rows,:]
    assert remainder.applyfunc(s.expand)==s.zeros(16,12)

    # c14=0,c16!=0 branch. Keep every affine parameter, including s=0.
    zero_volume=F.subs({c[12]:0,c[14]:0,c[16]:1})
    ids=[3,7,11,12,13,14]
    E,rest,det=schur(zero_volume,ids)
    assert det==-1
    equations=list(dict.fromkeys(e for e in E if e!=0))
    sub,residual=constant_eliminate(equations,[c[4],c[13],c[10],c[1],c[3],c[0]])
    total=c[7]+c[9]
    expected={c[4]:0,c[13]:0,c[10]:c[17]*total,c[1]:-2*c[11]*c[7]-c[7]**2,
              c[3]:(c[11]+c[7])*total,
              c[0]:-c[11]*c[5]+c[11]*c[8]-c[5]*c[7]+c[5]*c[9]+2*c[7]*c[8]}
    assert all(s.expand(sub[k]-val)==0 for k,val in expected.items())
    conditions=[total*(2*c[11]+total),c[15]*(c[7]**2-c[9]**2)
                +2*c[17]*c[7]*c[9]*total-2*c[2]*total+c[5]**2-c[8]**2]
    assert all(any(s.expand(e-sign*q)==0 for q in conditions for sign in [1,-1]) for e in residual)
    assert all(any(s.expand(e-q)==0 or s.expand(e+q)==0 for e in residual) for q in conditions)
    FF=zero_volume.subs(sub,simultaneous=True).applyfunc(s.expand)
    left=s.zeros(1,16);left[0]=c[7];left[3]=1
    right=s.zeros(1,16);right[0]=c[9];right[12]=-1
    assert FF[11,:]==left and FF[14,:]==right
    open_sub={c[11]:-total/2,c[2]:c[15]*(c[7]-c[9])/2+c[17]*c[7]*c[9]
                  +(c[5]**2-c[8]**2)/(2*total)}
    FF=FF.subs(open_sub,simultaneous=True).applyfunc(s.cancel)
    assert s.factor(FF[ids,ids].det())==-1
    parameters=[c[5],c[8],c[15],c[17],c[7],c[9]]
    field=s.QQ.frac_field(*parameters)
    relations=[[(j//4,j%4,field.from_sympy(FF[i,j])) for j in range(16) if FF[i,j]!=0]
               for i in ids]
    dims,report=exact_hilbert_from_coefficients(relations,field,4)
    assert dims==[1,4,10,20,39]

    # All highest coefficients zero: explicit exponential-growth quotient.
    remainder,steps=peel_squares(F.subs({c[12]:0,c[14]:0,c[16]:0}),c)
    assert remainder==F.subs({c[12]:0,c[14]:0,c[16]:0,c[4]:0,c[7]:0,c[9]:0})
    assert all(remainder[:,j]==s.zeros(16,1) for j in [10,11,14])
    # Nonzero-volume sufficiency: highest term is precisely the alternating
    # tensor; all other terms have lower weight (0,2,4,1).
    normal=F.subs(c[12],1)
    leading=normal.subs({v:0 for v in normal.free_symbols})
    newweights=[0,2,4,1]
    assert all(normal[j//16,j%16]==leading[j//16,j%16] for j,w in enumerate(WORDS)
               if sum(newweights[k] for k in w)>=7)
    R,pivots=leading.rref()
    expected=s.zeros(6,16)
    for k,(i,j) in enumerate([(1,4),(2,8),(3,12),(6,9),(7,13),(11,14)]):
        expected[k,i]=1;expected[k,j]=-1
    assert len(pivots)==6 and R[:6,:]==expected
    assert leading.reshape(4,64).rank()==4 and leading.reshape(64,4).rank()==4
    result={'status':'PASS','coordinate_words':markers,
            'basis':[{''.join(map(str,word)):str(B[j,k]) for j,word in enumerate(WORDS) if B[j,k]!=0}
                     for k in range(18)],'first_square':first_square,
            'top_rank_minors':['-c12^2','-(c14^2+c16^2)','-c14^3'],
            'exceptional_square_steps':[{str(k):str(v) for k,v in q.items()} for q in [sub1,sub2,final]],
            'exceptional_projection':{'rows':rows,'columns_in_projection':cols,'constant_minor':str(minor),'rank':3},
            'zero_volume_linear_solution':{str(k):str(v) for k,v in sub.items()},
            'zero_volume_conditions':list(map(str,conditions)),
            'cycle_relations':['x0*(x3+c7*x0)','(x3-c9*x0)*x0'],
            'generic_parameters':list(map(str,parameters)), 'generic_localization':'c7+c9 != 0',
            'generic_hilbert':dims,'generic_quotient_rank_records':report,
            'specialization_argument':'The full degree-four relation matrix has rational coefficients regular on this open set; all specialized ranks are at most the generic rank.',
            'all_top_zero_square_steps':steps,
            'regularity_criterion':'c6=0, c12 != 0, rank(flattening)=6',
            'limitations':'PBW and growth consequences proved in text; independent audit pending; orbit normal forms separate.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple31_cy_regularity_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all CY Jordan31 degeneracies excluded; uniform six-parameter degree-four obstruction; PBW criterion')


if __name__=='__main__':
    main()

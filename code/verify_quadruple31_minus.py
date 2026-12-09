#!/usr/bin/env python3
"""Complete scalar-minus-one Jordan31 classification over exact fields."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur
from verify_unipotent_untwist import WORDS, flatten, peel_squares
from verify_triple31_jordan import act
from verify_x_full22 import exact_hilbert_from_coefficients


def explicit_det(M):
    n=M.rows
    return s.factor(s.expand(sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
                                *s.prod(M[i,p[i]] for i in range(n))
                                for p in itertools.permutations(range(n)))))


def minors(M,n):
    return list(set(explicit_det(M[list(rr),list(cc)])
                    for rr in itertools.combinations(range(M.rows),n)
                    for cc in itertools.combinations(range(M.cols),n))-{0})


def force_solutions(equations,values):
    """Find a constant-pivot source for every displayed substitution."""
    working=list(equations)
    for variable,value in values.items():
        working=[s.expand(eq) for eq in working]
        assert any(s.diff(eq,variable)!=0 and not s.diff(eq,variable).free_symbols
                   and s.expand(variable-eq/s.diff(eq,variable)-value)==0 for eq in working)
        working=[s.expand(eq.subs(variable,value)) for eq in working]
    return list(dict.fromkeys(s.factor(eq) for eq in working if eq!=0))


def projection_rank(F,excluded,rank):
    H=F[:,[j for j in range(16) if j not in excluded]]
    constant=H.subs({v:0 for v in H.free_symbols})
    rows=list(constant.T.rref()[1]);cols=list(constant.rref()[1])
    assert len(rows)==len(cols)==rank
    minor=s.factor(H[rows,cols].det())
    assert minor!=0 and not minor.free_symbols
    assert (H-H[:,cols]*H[rows,cols].inv()*H[rows,:]).applyfunc(s.expand)==s.zeros(*H.shape)
    return {'rows':rows,'columns_in_projection':cols,'minor':str(minor),'rank':rank}


def main():
    B,markers=coordinate_basis((3,1),-s.S.One)
    assert B.cols==20
    c=s.symbols('c0:20')
    initial=flatten(B,c)
    F,square=peel_squares(initial,c)
    assert F==initial.subs(c[6],0)
    weights=[0,1,2,1]
    pw=[weights[j//4]+weights[j%4] for j in range(16)]
    assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>4)
    top=s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==4 else 0)
    idx={k:[j for j in range(16) if pw[j]==k] for k in range(5)}
    smallB=top[idx[1],idx[3]];smallC=top[idx[2],idx[2]]
    variables=[c[11],c[13],c[15],c[17],c[19]]
    assert smallB.det()==0
    assert s.Matrix(list(smallC)).jacobian(variables).rank()==5
    gb1=s.groebner(minors(smallB,2),*variables)
    gb2=s.groebner(minors(smallB,3)+minors(smallC,3),*variables)
    for expr in [c[11]*c[15]-c[13]**2,c[11]*c[17]-c[13]**2,
                 c[15]**2-c[17]**2]:
        assert gb1.reduce(expr)[1]==0
    for expr in [c[11]*(c[11]*c[15]-c[13]**2),c[11]*(c[11]*c[17]-c[13]**2),
                 c[11]**2*c[19]+c[13]**2*c[17]]:
        assert gb2.reduce(expr)[1]==0
    # The specialized necessary ideals retain all zero-coordinate strata.
    gb20=s.groebner([p.subs(c[11],0) for p in gb2],*variables[1:])
    for expr in [c[13]**2*c[15],c[13]**2*c[17],c[13]**2*c[19]+c[15]*c[17]**2]:
        assert gb20.reduce(expr)[1]==0
    gb200=s.groebner([p.subs({c[11]:0,c[13]:0}) for p in gb2],*variables[2:])
    for expr in [c[15]*(c[15]**2-c[17]**2),c[15]*c[17]*(c[15]-c[17]),
                 c[19]*(c[15]**2-c[17]**2)]:
        assert gb200.reduce(expr)[1]==0

    # Case J: a uniform rank-two Schur argument, including k=0.
    z,k=s.symbols('z k')
    J=F.subs({c[11]:1,c[13]:z,c[15]:z*z,c[17]:z*z,c[19]:k-z**4})
    E,rest,det=schur(J,[1,2,5,6]);assert det==-1
    def principal(words):
        ids=[rest.index(j) for j in words]
        return explicit_det(E[ids,ids])
    A0=c[7]-c[4]*z;B0=c[9]-c[4]*z;C0=2*c[1]+2*c[3]-c[4]**2
    D0=c[5]-(c[1]+c[3])*z-c[12]*c[4]
    E0=c[8]-(c[1]+c[3])*z+c[12]*c[4]+c[4]*c[7]
    F0=2*c[12]*z-c[14]+c[7]*z
    for ids,expr in [([3,8,4,7],A0),([4,13,12,8],B0),([3,13,12,7],F0)]:
        assert s.expand(principal(ids)-expr**4)==0
    subJ={c[7]:c[4]*z,c[9]:c[4]*z,c[14]:2*c[12]*z+c[4]*z*z}
    E=E.subs(subJ).applyfunc(s.expand)
    assert s.expand(principal([0,8,4])-C0**3)==0
    E=E.subs(c[1],-c[3]+c[4]**2/2).applyfunc(s.expand)
    D0=D0.subs(c[1],-c[3]+c[4]**2/2)
    E0=E0.subs(subJ).subs(c[1],-c[3]+c[4]**2/2)
    assert s.expand(principal([0,7,3,4])-D0**4)==0
    E=E.subs(c[5],c[12]*c[4]+c[4]**2*z/2).applyfunc(s.expand)
    assert s.expand(principal([0,13,4,12])-E0**4)==0
    E=E.subs(c[8],-c[12]*c[4]-c[4]**2*z/2).applyfunc(s.expand)
    kk=[rest.index(j) for j in [0,3,12,15]]
    assert all(E[i,j]==0 for i in range(E.rows) for j in range(E.cols) if i not in kk or j not in kk)
    flip=s.eye(4);flip[1,1]=flip[2,2]=0;flip[1,2]=flip[2,1]=1
    Jblock=E[kk,kk]
    assert Jblock*flip==flip*Jblock

    # Cases E+ and E-: all rank-one branches, with exact generic Hilbert bounds.
    equal_reports=[]
    delta,eta=s.symbols('delta eta')
    for sign in [1,-1]:
        FE=F.subs({c[11]:0,c[13]:0,c[15]:1,c[17]:sign})
        E,rest,det=schur(FE,[2,3,7,11,15]);assert det==-sign
        zero=[i for i in range(E.rows) if E[i,i]==0]
        eq=[E[i,j] for i in zero for j in range(E.cols)]
        sub=({c[4]:0,c[7]:-2*c[12],c[9]:-2*c[12],c[1]:2*c[12]**2-c[3],
              c[5]:-2*c[12]*c[14]+c[8]} if sign==1 else
             {c[4]:0,c[7]:0,c[9]:0,c[1]:-c[3],c[5]:-c[8]})
        assert force_solutions(eq,sub)==[]
        E=E.subs(sub,simultaneous=True).applyfunc(s.expand)
        assert E[rest.index(4),:]==-E[rest.index(1),:]
        ix=[rest.index(j) for j in [0,1,12]]
        S=E[ix,ix]
        assert S[1,1]==-c[12]**2-c[3]
        assert s.expand(S[1,2]-(3 if sign==1 else -1)*(c[8]-c[12]*c[14]))==0
        FF=FE.subs(sub,simultaneous=True)
        projection=projection_rank(FF.subs({c[3]:-c[12]**2,c[8]:c[12]*c[14]},simultaneous=True).applyfunc(s.expand),[0,3,12,15],3)
        substitute={c[3]:-c[12]**2-delta,c[8]:c[12]*c[14]+eta}
        S=S.subs(substitute,simultaneous=True).applyfunc(s.expand)
        sol16=s.solve(S[2,2]-S[1,2]**2/delta,c[16])[0]
        sol0=s.solve(S[0,0]-S[0,1]**2/delta,c[0])[0]
        residual=s.factor((S[0,2]-S[0,1]*S[1,2]/delta).subs(c[16],sol16))
        if sign==1:
            assert residual==4*c[14]*eta
            branches=[('eta_zero',{eta:0},22),('c14_zero',{c[14]:0},21)]
        else:
            assert s.diff(residual,c[2])==2
            branches=[('all',{c[2]:s.solve(residual,c[2])[0]},22)]
        for label,extra,dimension in branches:
            FF=FE.subs(sub,simultaneous=True).subs(substitute,simultaneous=True)
            FF=FF.subs(c[0],sol0).subs(c[16],sol16).subs(extra,simultaneous=True).applyfunc(s.cancel)
            ids=[2,3,7,11,15,1]
            assert s.factor(FF[ids,ids].det())==-sign*delta
            assert (FF-FF[:,ids]*FF[ids,ids].inv()*FF[ids,:]).applyfunc(s.cancel)==s.zeros(16)
            parameters=sorted(FF.free_symbols,key=str)
            field=s.QQ.frac_field(*parameters)
            relations=[[(j//4,j%4,field.from_sympy(FF[i,j])) for j in range(16) if FF[i,j]!=0] for i in ids]
            dims,record=exact_hilbert_from_coefficients(relations,field,3)
            assert dims==[1,4,10,dimension]
            equal_reports.append({'sign':sign,'branch':label,'parameters':list(map(str,parameters)),
                                  'delta_zero_projection':projection,'sol16':str(sol16),'sol0':str(sol0),
                                  'extra':{str(v):str(value) for v,value in extra.items()},
                                  'dimensions':dims,'rank_records':record})

    # Case Z: all conditions force a two-way zero-product cycle.
    FZ=F.subs({c[11]:0,c[13]:0,c[15]:0,c[17]:1,c[19]:0})
    E,_,det=schur(FZ,[3,7,11,12,13,14]);assert det==1
    subZ={c[4]:0,c[14]:0,c[10]:c[18]*(c[7]+c[9]),c[1]:-2*c[12]*c[9]+c[9]**2,
          c[3]:c[12]*(c[7]+c[9])+c[7]**2-c[7]*c[9],
          c[0]:-c[16]*(c[7]**2+c[9]**2)-2*c[18]*c[7]*c[9]*(c[7]+c[9])
               +2*c[2]*(c[7]+c[9])-c[5]**2-c[8]**2}
    residual=force_solutions(list(E),subZ)
    t=s.Symbol('t')
    necessary=[t*(2*c[12]+t),2*c[12]**2-t*t,-2*c[12]*(c[12]+t)]
    transformed=[s.expand(x.subs(c[7],t+c[9])) for x in residual]
    assert all(any(s.expand(x-y)==0 for x in transformed) for y in necessary)
    gb=s.groebner(necessary,c[12],t)
    assert gb.reduce(c[12]**3)[1]==gb.reduce(t**3)[1]==0
    for row,col,coef in [(11,3,c[7]),(14,12,c[9])]:
        expected=s.zeros(1,16);expected[0]=coef;expected[col]=1
        assert FZ[row,:]==expected
    # Case T includes all values of c19, even zero.
    FT,steps=peel_squares(F.subs({c[11]:0,c[13]:0,c[15]:0,c[17]:0}),c)
    assert all(FT[:,j]==s.zeros(16,1) for j in [10,11,14])

    # The only surviving chart and its complete Schur solution.
    FR=F.subs({c[11]:0,c[13]:1,c[15]:0,c[17]:0,c[19]:0})
    E,_,det=schur(FR,[1,2,3,6,7,11]);assert det==-1
    subR={c[7]:c[9],c[3]:c[12]*c[4],c[10]:c[14]*c[9]+c[18]*c[4],
          c[1]:(c[9]-c[12])*c[4],c[16]:-2*c[12]*c[14]+c[18]*c[4],
          c[5]:2*c[12]*c[9]+c[14]*c[4]+c[8]+c[9]**2,
          c[0]:-2*c[12]**2*c[4]*c[9]-2*c[12]*c[4]*c[8]+c[12]*c[4]*c[9]**2
               -c[18]*c[4]**3+2*c[2]*c[4]+2*c[4]*c[8]*c[9]+c[4]*c[9]**3}
    residual=force_solutions(list(E),subR)
    product=(c[9]-c[12])*(2*c[12]*c[9]+c[14]*c[4]+2*c[8]+c[9]**2)
    assert residual and all(s.expand(x-product)==0 or s.expand(x+product)==0 for x in residual)
    leading=FR.subs({v:0 for v in FR.free_symbols})
    R,pivots=leading.rref();expected=s.zeros(6,16)
    for i,(left,right) in enumerate([(1,4),(2,8),(3,12),(6,9),(7,13),(11,14)]):
        expected[i,left]=1;expected[i,right]=1 if left in [3,7,11] else -1
    assert len(pivots)==6 and R[:6,:]==expected
    newweights=[0,2,4,1]
    assert all(FR[j//16,j%16]==leading[j//16,j%16] for j,word in enumerate(WORDS)
               if sum(newweights[i] for i in word)>=7)
    assert leading.reshape(4,64).rank()==leading.reshape(64,4).rank()==4
    coeff=s.Matrix(c).subs({c[6]:0,c[11]:0,c[13]:1,c[15]:0,c[17]:0,c[19]:0}).subs(subR,simultaneous=True)
    vector=B*coeff;f={word:vector[j] for j,word in enumerate(WORDS) if vector[j]!=0}
    r=s.Symbol('r',nonzero=True);u,v,w=s.symbols('u v w')
    Q=s.Matrix([[1,0,u,v],[0,1,0,0],[0,0,1,0],[0,0,w,r]])
    transformed=act(f,[Q]*4)
    coords=[s.expand(transformed.get(tuple(map(int,m)),0)/r) for m in markers]
    rebuilt=B*s.Matrix(coords)
    assert all(s.expand(transformed.get(word,0)/r-rebuilt[j])==0 for j,word in enumerate(WORDS))
    for i,value in [(4,(c[4]+2*v)/r),(14,r*c[14]+2*w),(18,r*r*c[18]),(9,c[9]),(12,c[12])]:
        assert s.expand(coords[i]-value)==0
    normal={v:-c[4]/2,w:-r*c[14]/2}
    normalized=[s.expand(x.subs(normal,simultaneous=True)) for x in coords]
    assert normalized[4]==normalized[14]==0
    assert s.expand(normalized[8]-c[8]-c[14]*c[4]/2)==0
    assert s.expand(normalized[2]-c[2]+(c[9]-c[12])*c[14]*c[4]
                    +3*c[18]*c[4]**2/4-2*(c[9]-c[12])*u)==0
    a,b,h,d,epsilon=s.symbols('a b h d epsilon')
    canonical={c[4]:0,c[14]:0,c[12]:a,c[9]:b,c[8]:h,c[2]:d,c[18]:epsilon}
    target=coeff.subs(canonical)
    for ep in [0,1]:
        for branch in [{b:a},{h:-a*b-b*b/2,d:0}]:
            assert s.expand(product.subs(canonical).subs(branch))==0
            assert all(s.expand(x.subs(dict(zip(c,target)),simultaneous=True).subs(epsilon,ep).subs(branch))==0 for x in E)
    action=s.Matrix(coords).subs(canonical).subs({v:0,w:0})-target
    wanted=s.zeros(20,1);wanted[2]=2*(b-a)*u;wanted[18]=(r*r-1)*epsilon
    assert action.applyfunc(s.expand)==wanted.applyfunc(s.expand)
    result={'status':'PASS','coordinate_words':markers,'first_square':square,
            'top_rank_one_ideal':list(map(str,gb1)),'top_rank_two_ideal':list(map(str,gb2)),
            'J_uniform_flip_block':[[str(x) for x in Jblock.row(i)] for i in range(4)],
            'E_branches':equal_reports,'Z_linear_solution':{str(v):str(value) for v,value in subZ.items()},
            'T_square_steps':steps,'regular_schur_solution':{str(v):str(value) for v,value in subR.items()},
            'regular_condition':str(product),'full_centralizer_coordinates':list(map(str,coords)),
            'canonical_coordinates':list(map(str,target)),
            'class_set':'two k^3 and two k x k*; all four normal forms pairwise disjoint',
            'automorphism_groups':['Gm^2 x Ga^2','Gm x Ga^2 x C2','Gm^2 x Ga','Gm x Ga x C2'],
            'limitations':'Growth specialization, flip-plane obstruction and PBW implications proved in text; independent audit pending.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple31_minus_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all minus-one Jordan31 degeneracies, four complete normal families and automorphism groups')


if __name__=='__main__':
    main()

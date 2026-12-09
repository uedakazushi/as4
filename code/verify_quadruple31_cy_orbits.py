#!/usr/bin/env python3
"""Full CY Jordan31 Schur families, centralizer action and normal-form table."""
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur, constant_eliminate
from verify_unipotent_untwist import WORDS, flatten
from verify_triple31_jordan import act


def main():
    B,markers=coordinate_basis((3,1),s.S.One)
    c=s.symbols('c0:18')
    F=flatten(B,c).subs({c[6]:0,c[12]:1})
    E,_,det=schur(F,[1,2,3,6,7,11])
    assert det==-1
    equations=list(dict.fromkeys(e for e in E if e!=0))
    expected={c[14]:0,c[7]:c[16]*c[4]-c[9],c[10]:-c[13]*c[9]+c[17]*c[4],
              c[3]:c[16]*c[4]**2/2-c[4]*c[9],
              c[5]:c[1]*c[16]+c[11]*c[16]*c[4]-2*c[11]*c[9]+c[13]*c[4]
              +c[16]**2*c[4]**2/2-c[16]*c[4]*c[9]-c[8]+c[9]**2}
    sub={}
    residual=equations
    for variable in [c[14],c[7],c[10],c[3],c[5]]:
        chosen=[eq for eq in residual if s.diff(eq,variable)!=0
                and not s.diff(eq,variable).free_symbols
                and s.expand(variable-eq/s.diff(eq,variable)-expected[variable])==0]
        assert chosen
        one,residual=constant_eliminate(chosen+residual,[variable])
        sub={k:s.expand(val.subs(one)) for k,val in sub.items()}
        sub.update(one)
    assert all(s.expand(sub[k]-v)==0 for k,v in expected.items())
    for expr in [-c[16]*c[4],-c[13]*c[16],
                 -c[4]*(2*c[11]+c[16]*c[4]-2*c[9])/2]:
        assert any(s.expand(expr-e)==0 for e in residual)

    a,b,d,h,g,j,l,p,q,e,L=s.symbols('a b d h g j l p q e L')
    A={c[1]:2*b,c[2]:d,c[5]:b,c[8]:b,c[11]:a,c[16]:1}
    BB={c[4]:1,c[11]:b,c[9]:b,c[13]:h,c[1]:g,c[15]:-g*h-2*b*h+2*b**3,
        c[17]:2*b*h,c[2]:g*(h-b*b)/2,c[7]:-b,c[10]:b*h,c[3]:-b,c[5]:h-b*b}
    C={c[13]:1,c[9]:b,c[1]:-b**3,c[7]:-b,c[10]:-b,c[5]:b*b,
       c[0]:b**4/2,c[15]:j,c[17]:l}
    C0={c[13]:1,c[0]:p,c[2]:d,c[15]:j,c[17]:l}
    D={c[11]:a,c[9]:b,c[0]:p,c[1]:q,c[2]:d,c[15]:j,c[17]:l,
       c[8]:(e-2*a*b+b*b)/2,c[7]:-b,c[5]:-2*a*b-(e-2*a*b+b*b)/2+b*b}
    def complete(values):return {x:values.get(x,1 if x==c[12] else 0) for x in c}
    families={name:complete(values) for name,values in [('A',A),('B',BB),('C',C),('C0',C0),('D',D)]}
    for name in ['A','B','C','C0']:
        assert all(s.expand(v.subs(families[name],simultaneous=True))==0 for v in E)
    dres=list(dict.fromkeys(s.factor(v.subs(families['D'],simultaneous=True)) for v in E))
    assert set(dres)=={s.S.Zero,2*b*p-e*q,e*(a+b)}

    # Completeness on the first three normalized charts, not just existence.
    normalA={c[16]:1,c[4]:0,c[13]:0,c[9]:0,c[17]:0,c[15]:0}
    solvedA,remA=constant_eliminate([v.subs(normalA) for v in residual],[c[1],c[0]])
    assert remA==[] and solvedA=={c[1]:2*c[8],c[0]:0}
    normalB={c[16]:0,c[4]:1,c[8]:0,c[0]:0,c[9]:c[11]}
    solvedB,remB=constant_eliminate([v.subs(normalB) for v in residual],[c[17],c[15],c[2]])
    assert remB==[]
    for variable in [c[17],c[15],c[2]]:
        target=families['B'][variable]
        assert s.expand(solvedB[variable].subs({c[11]:b,c[13]:h,c[1]:g})-target)==0
    normalC={c[16]:0,c[4]:0,c[13]:1,c[8]:0}
    solvedC,remC=constant_eliminate([v.subs(normalC) for v in residual],[c[11],c[1]])
    assert solvedC=={c[11]:0,c[1]:-c[9]**3}
    assert all(s.expand(v-c[9]*(2*c[0]-c[9]**4))==0 for v in remC)

    # The entire centralizer action on every quartic, before final branching.
    vec=(B*s.Matrix(c)).subs({**sub,c[6]:0,c[12]:1},simultaneous=True)
    f={word:vec[k] for k,word in enumerate(WORDS) if vec[k]!=0}
    r=s.Symbol('r',nonzero=True);u,v,w=s.symbols('u v w')
    Q=s.Matrix([[1,0,u,v],[0,1,0,0],[0,0,1,0],[0,0,w,r]])
    image=act(f,[Q]*4)
    coordinates=[s.expand(image.get(tuple(map(int,m)),0)/r) for m in markers]
    rebuilt=B*s.Matrix(coordinates)
    assert all(s.expand(image.get(word,0)/r-rebuilt[k])==0 for k,word in enumerate(WORDS))
    assert coordinates[12]==1
    assert coordinates[16]==r*c[16] and coordinates[4]==c[4]/r and coordinates[13]==r*c[13]
    # The triangular normalization coefficients are nonzero on their charts.
    assert s.diff(coordinates[9],v)==-c[16]
    assert s.diff(coordinates[17],w)==r*c[16]
    assert s.diff(coordinates[15],u)==2*r*c[16]
    assert s.diff(coordinates[8],w)==-c[4]/r
    assert s.diff(coordinates[0],u)==-4*c[4]/r
    assert s.diff(coordinates[8],v)==c[13]
    assert s.diff(coordinates[2],u).subs({c[16]:0,c[4]:0})==-2*(c[11]+c[9])

    def shifted(name):return s.Matrix(coordinates).subs(families[name],simultaneous=True).applyfunc(s.expand)
    stabs={'A':{r:1,u:0,v:0,w:0},
           'B':{r:1,w:h*v,u:(b*b-h)*v/2+h*v*v/2},
           'C':{r:1,v:0,u:-b*b*w/2},'C0':{r:1,v:0}}
    for name,stab in stabs.items():
        target=s.Matrix([families[name][x] for x in c])
        assert (shifted(name).subs(stab,simultaneous=True)-target).applyfunc(s.expand)==s.zeros(18,1)
    # All stabilizer parameters are forced by the same coordinate equations
    # (r from c16/c4/c13, then v,w,u as applicable), as explained in text.
    dp=(p+2*e*v)/r
    dq=(q-2*(a-b)*v)/r
    dd=d-2*(a+b)*u+j*v+l*v*v+dq*w
    dj=r*(j+2*l*v)-4*a*w
    dl=r*r*l
    Dshift=shifted('D')
    for k,val in [(0,dp),(1,dq),(2,dd),(15,dj),(17,dl)]:
        assert s.expand(Dshift[k]-val)==0
    assert Dshift[11]==a and Dshift[9]==b and Dshift[8]==families['D'][c[8]]
    # Constraint preservation, without treating the two equations as generic
    # nonzero assumptions. Both branches and their intersection are retained.
    assert s.expand(2*b*dp-e*dq-((2*b*p-e*q)+2*e*(a+b)*v)/r)==0

    omega=[(1,L),(0,1),(0,0)]
    records=[]
    def row(number,condition,base,tuples):
        for tup in tuples:
            values={a:base[0],b:base[1],e:base[2],p:tup[0],q:tup[1],d:tup[2],j:tup[3],l:tup[4]}
            assert s.expand(((a+b)*e).subs(values,simultaneous=True))==0
            assert s.expand((2*b*p-e*q).subs(values,simultaneous=True))==0
            records.append({'row':number,'condition':condition,'a_b_e':list(map(str,base)),
                            'p_q_d_j_l':list(map(str,tup))})
    row(1,'e!=0, a=-b!=0',(-b,b,e),[(0,0,d,0,epsilon) for epsilon in [0,1]])
    row(2,'e!=0, a=b=0',(0,0,e),[(0,0,d,J,L0) for J,L0 in omega])
    row(3,'e=0, b!=0, a not 0,b,-b',(a,b,0),[(0,0,0,0,epsilon) for epsilon in [0,1]])
    row(4,'e=0, b!=0, a=0',(0,b,0),[(0,0,0,J,L0) for J,L0 in omega])
    row(5,'e=0, b!=0, a=b',(b,b,0),[(0,1,0,0,L),(0,0,0,0,0),(0,0,0,0,1)])
    row(6,'e=0, b!=0, a=-b',(-b,b,0),[(0,0,d,0,epsilon) for epsilon in [0,1]])
    row(7,'e=0, b=0, a!=0',(a,0,0),[(1,0,0,0,L),(0,0,0,0,0),(0,0,0,0,1)])
    for number,condition,tup in [(8,'l!=0',(p,1,0,0,l)),(9,'all p,j',(p,1,0,j,0)),
                                  (10,'l!=0',(1,0,d,0,l)),(11,'all d',(0,0,d,0,1)),
                                  (12,'all p',(p,0,0,1,0)),(13,'all d',(1,0,d,0,0)),
                                  (14,'all d',(0,0,d,0,0))]:
        row(number,'a=b=e=0; '+condition,(0,0,0),[tup])
    # The two elementary invariant combinations used in the final stratum.
    assert s.cancel(dd.subs({a:0,b:0,q:0})-dj.subs(a,0)**2/(4*dl)
                    -(d-j*j/(4*l)))==0
    assert s.cancel(dp.subs(e,0)**2*dl-p*p*l)==0
    assert s.cancel(dq.subs({a:0,b:0})**2*dl-q*q*l)==0
    # In the last row, the effective unipotent group is Heisenberg, not Ga^3.
    u2,v2,w2=s.symbols('u2 v2 w2')
    Q1=Q.subs(r,1);Q2=Q1.subs({u:u2,v:v2,w:w2},simultaneous=True)
    assert Q1*Q2==Q1.subs({u:u+u2+v*w2,v:v+v2,w:w+w2},simultaneous=True)
    result={'status':'PASS','linear_schur_solution':{str(k):str(val) for k,val in sub.items()},
            'normal_families':{name:[str(vals[x]) for x in c] for name,vals in families.items()},
            'D_conditions':['(a+b)*e=0','2*b*p=e*q'],'D_normal_form_table':records,
            'full_centralizer_coordinates':list(map(str,coordinates)),
            'D_action':list(map(str,[dp,dq,dd,dj,dl])),
            'ABC_stabilizers':{name:{str(k):str(val) for k,val in stab.items()} for name,stab in stabs.items()},
            'D_stabilizer':'Set all five displayed transformed coordinates equal to their original values; rho and s arbitrary.',
            'last_stratum_group_law':'(u,v,w)*(u2,v2,w2)=(u+u2+v*w2,v+v2,w+w2)',
            'limitations':'Completeness and unique affine orbit normalization are proved in text; independent audit pending.'}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple31_cy_orbits_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all CY Jordan31 normal forms, full centralizer action and all exact stabilizer equations')


if __name__=='__main__':
    main()

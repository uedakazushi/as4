#!/usr/bin/env python3
"""Binary-covariant classification of the alternating highest-weight Jordan22 locus."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur, constant_eliminate
from verify_quadruple22_three_orbits import transform, centralizer, same_ideal


def polynomial_action(poly,P,weight,x,y):
    return s.expand(poly.subs({x:P[0,0]*x+P[1,0]*y,y:P[0,1]*x+P[1,1]*y},simultaneous=True)/P.det()**weight)


def quotient_certificate(L,complement,units):
    """Constant dimension and spanning, with a displayed nowhere-zero minor."""
    rank=3-len(complement)
    assert L.rank()==rank
    basis=s.zeros(3,len(complement))
    for j,i in enumerate(complement):basis[i,j]=1
    combined=L.row_join(basis)
    selected=None
    for cols in itertools.combinations(range(combined.cols),3):
        det=s.factor(combined[:,list(cols)].det())
        if det==0:continue
        # Every nonconstant factor must divide a power of the stated units.
        den=s.prod(units)
        numerator=s.fraction(s.cancel(det))[0]
        if not numerator.free_symbols or all(s.rem(s.Poly(den,*sorted(den.free_symbols,key=str)),s.Poly(f,*sorted(den.free_symbols,key=str)))==0
            for f,e in s.factor_list(numerator)[1]):
            selected=(cols,det);break
    assert selected is not None
    return {'rank':rank,'complement_coordinates':complement,'spanning_columns':selected[0],'minor':str(selected[1]),'nonzero_units':list(map(str,units))}


def main():
    c=s.symbols('c0:26');f=s.symbols('f0:5');g=s.symbols('g0:3');T=s.Symbol('T')
    H0,H1,H2=s.symbols('H0 H1 H2');x,y,z=s.symbols('x y z')
    basis,markers=coordinate_basis((2,2),1)
    top={c[j]:0 for j in [3,5,9,11,13,16,20,21,23,25]};top.update({c[13]:-1,c[16]:1})
    from verify_unipotent_untwist import flatten
    Fmatrix=flatten(basis,c).subs(top);E,_,minor=schur(Fmatrix,[1,2,3,6,7,11]);assert minor==-1
    eliminated,residual=constant_eliminate(list(E),[c[10],c[18],c[4],c[7]])
    sub={c[0]:f[0],c[6]:f[1],c[22]:f[3],c[24]:f[4],c[15]:f[2]+T/3,
         c[8]:f[2]-T/6+g[1],c[12]:f[2]-T/6-g[1],c[2]:f[1]+g[0],c[19]:-f[3]-g[2],
         c[1]:H0,c[14]:H1,c[17]:H2}
    eq=[s.expand(e.subs(sub,simultaneous=True)) for e in residual]
    quartic=sum(s.binomial(4,j)*f[j]*x**(4-j)*y**j for j in range(5))
    quadratic=g[0]*x*x+2*g[1]*x*y+g[2]*y*y
    lower=H0*x*x+H1*x*y+H2*y*y
    F=quartic.subs({x:1,y:z});G=quadratic.subs({x:1,y:z})
    identity=s.expand(F*s.diff(F,z,2)/6-s.diff(F,z)**2/8+s.diff(G,z)*F-G*s.diff(F,z)/2-T*F/3)
    assert s.degree(identity,z)<=4
    equations=[identity.coeff(z,j) for j in range(5)]
    # This is a linear change of the five exact Schur equations.
    variables=list(f)+list(g)+[T]
    monomials=sorted(set().union(*(s.Poly(v,*variables).monoms() for v in eq+equations)))
    coefficients=lambda polys:s.Matrix([[s.Poly(v,*variables).coeff_monomial(m) for m in monomials] for v in polys])
    assert coefficients(eq).rank()==coefficients(equations).rank()==coefficients(eq+equations).rank()==5
    vector=(basis*s.Matrix(c)).subs(top).subs(eliminated,simultaneous=True).subs(sub,simultaneous=True)
    p,q,w,h=s.symbols('p q w h');r=s.Symbol('r',nonzero=True)
    L=s.Matrix([[-f[2]+2*T/3-2*g[1],f[0],f[1]+g[0]],
                [-2*f[3]-2*g[2],2*f[1]-2*g[0],2*f[2]+2*T/3],
                [-f[4],f[2]-2*T/3-2*g[1],f[3]-g[2]]])
    shear=transform(basis,markers,vector,centralizer(s.eye(2),p,q,w,h),1)
    assert (s.Matrix([shear[1],shear[14],shear[17]])-s.Matrix([H0,H1,H2])-L*s.Matrix([q,w,h-p])).applyfunc(s.expand)==s.zeros(3,1)
    generator_actions={}
    for name,P in [('diagonal',s.diag(1,r)),('upper',s.Matrix([[1,r],[0,1]])),('lower',s.Matrix([[1,0],[r,1]])),('swap',s.Matrix([[0,1],[1,0]]))]:
        coords=transform(basis,markers,vector,centralizer(P,0,0,0,0),P.det()**2)
        ff=[coords[0],coords[6],(coords[12]+coords[15]+coords[8])/3,coords[22],coords[24]]
        gg=[coords[2]-coords[6],(coords[8]-coords[12])/2,-coords[19]-coords[22]]
        fpoly=sum(s.binomial(4,j)*ff[j]*x**(4-j)*y**j for j in range(5))
        gpoly=gg[0]*x*x+2*gg[1]*x*y+gg[2]*y*y
        hpoly=coords[1]*x*x+coords[14]*x*y+coords[17]*y*y
        assert s.expand(fpoly-polynomial_action(quartic,P,2,x,y))==0
        assert s.expand(gpoly-polynomial_action(quadratic,P,1,x,y))==0
        assert s.expand(hpoly-polynomial_action(lower,P,1,x,y))==0
        assert s.expand(2*coords[15]-coords[12]-coords[8]-T)==0
        generator_actions[name]={'P':[[str(a) for a in P.row(i)] for i in range(2)]}
    A,B,t,d,e=s.symbols('A B t d e')
    partitions={
      '211':({'f':[-A,0,A/6,0,0],'g':[0,-A/4,0],'T':-A/2},4,[A]),
      '22':({'f':[0,0,A/6,0,0],'g':[0,B,0],'T':-A/2},3,[A]),
      '31':({'f':[0,s.Rational(1,4),0,0,0],'g':[-s.Rational(1,4),t/3,0],'T':t},3,[]),
      '4':({'f':[1,0,0,0,0],'g':[B,t/6,0],'T':t},2,[]),
      'zero':({'f':[0,0,0,0,0],'g':list(g),'T':T},0,[])}
    partition_records={}
    for name,(data,rank,units) in partitions.items():
        fs=dict(zip(f,data['f']));solution={**dict(zip(g,data['g'])),T:data['T']}
        raw=[s.expand(e.subs(fs)) for e in equations]
        assert all(s.expand(e.subs(solution,simultaneous=True))==0 for e in raw)
        J=s.Matrix(raw).jacobian(list(g)+[T]);assert J.rank()==rank
        if rank:
            minors=[s.factor(J[list(rows),list(cols)].det()) for rows in itertools.combinations(range(5),rank) for cols in itertools.combinations(range(4),rank)]
            assert any(v!=0 and (not v.free_symbols or s.cancel(v/A**s.degree(v,A)).is_number) for v in minors)
        partition_records[name]={'solution':{key:list(map(str,val)) if isinstance(val,list) else str(val) for key,val in data.items()},'linear_rank':rank}
    # The following list is also the exhaustive normal-form table in the text.
    rows=[]
    def add(label,fs,gs,ts,hs,complement,units,identification='none'):
        subst={**dict(zip(f,fs)),**dict(zip(g,gs)),T:ts}
        assert all(s.expand(poly.subs(subst,simultaneous=True))==0 for poly in equations)
        LL=L.subs(subst,simultaneous=True).applyfunc(s.expand)
        cert=quotient_certificate(LL,complement,units)
        rows.append({'label':label,'F':list(map(str,fs)),'G':list(map(str,gs)),'T':str(ts),'H':list(map(str,hs)),
                     'identification':identification,'translation_quotient':cert,'L':[[str(a) for a in LL.row(i)] for i in range(3)]})
    f211=[-A,0,A/6,0,0];f22=[0,0,A/6,0,0];f31=[0,s.Rational(1,4),0,0,0];f4=[1,0,0,0,0];fz=[0]*5
    add('211',f211,[0,-A/4,0],-A/2,[0,d,e],[1,2],[A],'e ~ -e')
    add('22-generic',f22,[0,B,0],-A/2,[0,d,0],[1],[A,A-4*B,A+4*B],'(B,d) ~ (-B,-d)')
    for eps in [0,1]:add('22-resonant-'+str(eps),f22,[0,-A/4,0],-A/2,[eps,d,0],[0,1],[A])
    add('31-nonzero',f31,[-s.Rational(1,4),t/3,0],t,[e,0,0],[0],[t])
    add('31-zero',f31,[-s.Rational(1,4),0,0],0,[e,0,d],[0,2],[])
    add('4-T-nonzero',f4,[0,t/6,0],t,[0,0,0],[],[t])
    add('4-G-nonzero',f4,[B,0,0],0,[0,0,e],[2],[B],'(B,e) ~ (-B,-e)')
    add('4-H-last-nonzero',f4,[0,0,0],0,[0,0,e],[1,2],[],'e ~ -e; e != 0')
    add('4-H-last-zero',f4,[0,0,0],0,[0,d,0],[1,2],[])
    add('0-semisimple-generic',fz,[0,B,0],t,[0,0,0],[],[B,t,t-3*B,t+3*B],'B ~ -B')
    add('0-semisimple-T-zero',fz,[0,B,0],0,[0,d,0],[1],[B],'(B,d) ~ (-B,-d)')
    for eps in [0,1]:add('0-semisimple-resonant-'+str(eps),fz,[0,B,0],3*B,[eps,0,0],[0],[B])
    add('0-nilpotent-nonzero',fz,[1,0,0],t,[0,0,0],[],[t])
    add('0-nilpotent-zero',fz,[1,0,0],0,[0,0,e],[2],[])
    add('0-zero-T-nonzero',fz,[0,0,0],t,[0,0,0],[],[t])
    add('0-zero-H-semisimple',fz,[0,0,0],0,[0,2*B,0],[0,1,2],[],'B ~ -B; B != 0')
    add('0-zero-H-nilpotent',fz,[0,0,0],0,[1,0,0],[0,1,2],[])
    add('0-zero-H-zero',fz,[0,0,0],0,[0,0,0],[0,1,2],[])
    # Residual actions responsible for all continuous gauges and finite signs.
    Pupper=s.Matrix([[1,r],[0,1]]);Pdiag=s.diag(1,r);Pswap=s.Matrix([[0,1],[1,0]])
    assert s.expand(polynomial_action(quadratic.subs({g[0]:B,g[1]:t/6,g[2]:0}),Pupper,1,x,y)
                    -((B+t*r/3)*x*x+t*x*y/3))==0
    assert s.expand(polynomial_action(lower.subs({H0:0,H1:d,H2:e}),Pupper,1,x,y)
                    -((d*r+e*r*r)*x*x+(d+2*e*r)*x*y+e*y*y))==0
    assert s.expand(polynomial_action(lower,Pdiag,1,x,y)-(H0*x*x/r+H1*x*y+H2*r*y*y))==0
    assert s.expand(polynomial_action(lower,Pswap,1,x,y)-(-H2*x*x-H1*x*y-H0*y*y))==0
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple22_alternating_orbits_certificate.json'
    result={'status':'PASS','markers':markers,'Schur_elimination':{str(k):str(v) for k,v in eliminated.items()},
            'coordinate_substitution':{str(k):str(v) for k,v in sub.items()},'covariant_equation':str(identity),
            'translation_matrix':[[str(a) for a in L.row(i)] for i in range(3)],'GL2_generators':generator_actions,
            'root_partition_solutions':partition_records,'normal_forms':rows,
            'automorphisms':'C(P,P A), with P preserving F,G and P.(H+L(q,z,h-p))=H; P stabilizers explicitly listed in text.',
            'limitations':'Root-partition exhaustion and residual orbit argument proved in text; independent audit pending.'}
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: binary covariant reduction, all root partitions, 20 normal-form rows, full translation and GL2 actions')


if __name__=='__main__':main()

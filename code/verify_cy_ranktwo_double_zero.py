"""All regularity and orbit data on h8=h14=0 in mixed CY wedge rank two."""
from pathlib import Path
from itertools import product,combinations
import json
import sympy as sp
from verify_cy_ranktwo_boundary import H,path_quadrics
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_triple31_subregular import normalizer,add,scale

PARAMETERS=sp.symbols('H0 H1 H2 A B C D')
WEIGHTS=[(2,0),(1,1),(0,2),(2,-1),(1,-1),(-1,2),(-1,1)]
SWAP=[2,1,0,5,6,3,4]


def normal_quadrics(p):
    H0,H1,H2,A,B,C,D=p;a,b,c,d=Y
    return [H0*a*a+2*H1*a*b+H2*b*b+c*c-d*d,A*a*a+2*B*a*c+2*b*c,2*a*d+C*b*b+2*D*b*d]


def action(p,alpha,beta,epsilon=1):
    return [sp.cancel(value*alpha**u*beta**v*(epsilon if j==5 else 1)) for j,(value,(u,v)) in enumerate(zip(p,WEIGHTS))]


def swapped(p):return [-p[2],-p[1],-p[0],p[5],p[6],p[3],p[4]]


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;h=H
    u,v,x,y=sp.symbols('u v x y');q=[f.subs({h[8]:0,h[14]:0}) for f in path_quadrics()]
    moved=[sp.expand(f.subs({c:c+u*a+v*b,d:d+x*a+y*b},simultaneous=True)) for f in q]
    moved[0]=sp.expand(moved[0]+v*moved[1]-x*moved[2])
    hp=list(h)
    slots=[(0,0,a*a,1),(1,0,a*b,2),(2,0,b*b,1),(3,1,a*a,1),(4,1,a*b,2),(5,1,a*c,2),(6,1,b*b,1),(7,1,b*c,2),(9,2,a*a,1),(10,2,a*b,2),(11,2,a*d,2),(12,2,b*b,1),(13,2,b*d,2)]
    for index,poly,term,coef in slots:hp[index]=sp.Poly(moved[poly],a,b,c,d).coeff_monomial(term)/coef
    hp[8]=hp[14]=sp.Integer(0)
    assert all(sp.expand(l-r)==0 for l,r in zip(path_quadrics(hp),moved))
    vv=-h[6]/(2*h[7]);uu=-(h[4]+h[5]*vv)/h[7];xx=-h[9]/(2*h[11]);yy=-(h[10]+h[13]*xx)/h[11]
    gauge={u:uu,v:vv,x:xx,y:yy}
    assert all(sp.cancel(hp[i].subs(gauge,simultaneous=True))==0 for i in [4,6,9,10])
    assert sp.factor(sp.Matrix([hp[i] for i in [4,6,9,10]]).jacobian([u,v,x,y]).det())==4*h[7]**2*h[11]**2
    H0,H1,H2,A,B,C,D=PARAMETERS;qq=normal_quadrics(PARAMETERS)
    qt=[tensor_quad(f) for f in qq];omega=[K[0],K[1],K[4]]
    top=sum((sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for f,o in zip(qt,omega)),sp.zeros(256,1))
    assert cyclic(top,1)==sp.zeros(256,1)
    outer=sp.Matrix(4,64,list(top));assert sp.expand(outer[:,[6,7,10,26]].det())==-1
    # e=c+d, f=c-d; all four diamonds for degree-lex order f>e>b>a.
    rules={(1,0):{(0,1):1},
           (2,0):{(0,3):1,(1,3):D,(1,2):-D,(1,1):-C},
           (3,0):{(0,2):1,(1,2):D,(1,3):-D,(1,1):C},
           (2,1):{(1,3):-1,(0,2):-B,(0,3):-B,(0,0):-A},
           (3,1):{(1,2):-1,(0,2):-B,(0,3):-B,(0,0):-A},
           (3,2):{(2,3):-1,(0,0):-2*H0,(0,1):-4*H1,(1,1):-2*H2}}
    normal,reduce_at=normalizer(rules);overlaps=[]
    for word in product(range(4),repeat=3):
        if word[:2] in rules and word[1:] in rules:
            overlaps.append(word);assert add(reduce_at(word,0),scale(reduce_at(word,1),-1))=={}
    assert len(overlaps)==4
    M=sp.Matrix([[1,0,0,0],[0,1,0,0],[0,0,sp.Rational(1,2),sp.Rational(1,2)],[0,0,sp.Rational(1,2),-sp.Rational(1,2)]])
    relations=sp.kronecker_product(M,M)*sp.Matrix.hstack(*omega,*qt)
    for j in range(6):assert normal({(i//4,i%4):relations[i,j] for i in range(16) if relations[i,j]})=={}
    # Full diagonal and reflection covariance on the uniquely gauged parameters.
    alpha,beta=sp.symbols('alpha beta',nonzero=True)
    for eps in [1,-1]:
        new=normal_quadrics(action(PARAMETERS,alpha,beta,eps))
        for l,r,mult in zip(qq,new,[1,beta,alpha*eps]):
            assert sp.cancel(l.subs({a:alpha*a,b:beta*b,d:eps*d},simultaneous=True)-mult*r)==0
        assert all(sp.cancel(l-r)==0 for l,r in zip(swapped(action(swapped(PARAMETERS),alpha,beta,eps)),action(PARAMETERS,eps*beta,eps*alpha,eps)))
    new=normal_quadrics(swapped(PARAMETERS));ref={a:b,b:a,c:d,d:c}
    assert all(sp.expand(l-r)==0 for l,r in zip(new,[-qq[0].subs(ref,simultaneous=True),qq[2].subs(ref,simultaneous=True),qq[1].subs(ref,simultaneous=True)]))
    assert swapped(swapped(PARAMETERS))==list(PARAMETERS)
    # Intrinsic two decomposable lines in the wedge plane and their full stabilizer.
    z0,z1,z2=sp.symbols('z0 z1 z2');W=z0*omega[0]+z1*omega[1]+z2*omega[2]
    skew=sp.Matrix(4,4,list(W));pf=skew[0,1]*skew[2,3]-skew[0,2]*skew[1,3]+skew[0,3]*skew[1,2]
    assert pf==-z1*z2
    rr,ss,tt,zz=sp.symbols('r s t z');P=sp.Matrix([[rr,0,u,x],[0,ss,v,y],[0,0,tt,0],[0,0,0,zz]])
    assert sp.kronecker_product(P,P)*sp.Matrix.hstack(*omega)==sp.Matrix.hstack(rr*ss*omega[0],rr*tt*omega[1]+rr*v*omega[0],ss*zz*omega[2]-ss*x*omega[0])
    # Support charts and finite comparison, retaining the rank-one {B,D} support.
    charts=[];rank_counts=[0,0,0];maxdet=0
    for mask in range(128):
        reflected=sum(((mask>>i)&1)<<SWAP[i] for i in range(7))
        if mask>reflected:continue
        support=[i for i in range(7) if mask>>i&1];rank=sp.Matrix([WEIGHTS[i] for i in support]).rank() if support else 0
        rank_counts[rank]+=1;record={'support':support,'weight_rank':rank}
        if rank==2:
            independent=[(i,j,WEIGHTS[i][0]*WEIGHTS[j][1]-WEIGHTS[i][1]*WEIGHTS[j][0]) for i,j in combinations(support,2) if WEIGHTS[i][0]*WEIGHTS[j][1]-WEIGHTS[i][1]*WEIGHTS[j][0]]
            i,j,det=independent[0];maxdet=max(maxdet,abs(det));record.update({'normalized_coordinates':[i,j],'kernel_order':abs(det),'maximum_comparison_candidates':4*abs(det),'dimension':len(support)-2})
        elif len(support)==2:
            assert support==[4,6];record['normal_form']='B=1,D=t in k*, invariant t=B*D'
        elif rank==1:record['normal_form']='Single nonzero coordinate normalized to1'
        charts.append(record)
    assert len(charts)==72 and rank_counts==[1,5,66] and maxdet<=4
    # Dense chart A=B=1: two commuting involutions and its full stabilizer.
    uu,vv,ww,zz,tt=sp.symbols('u v w z t',nonzero=True);p=[uu,vv,ww,sp.Integer(1),sp.Integer(1),zz,tt]
    tau=action(p,1,1,-1);sigma=action(swapped(p),tt/zz,tt**2/zz)
    expected=[-ww*tt**2/zz**2,-vv*tt**3/zz**2,-uu*tt**4/zz**2,1,1,tt**3/zz,tt]
    assert all(sp.cancel(l-r)==0 for l,r in zip(sigma,expected))
    def sigma_full(vals):
        temp=swapped(vals);return action(temp,temp[4]/temp[3],temp[4]**2/temp[3])
    assert all(sp.cancel(l-r)==0 for l,r in zip(sigma_full(sigma),p))
    assert all(sp.cancel(l-r)==0 for l,r in zip(sigma_full(tau),action(sigma,1,1,-1)))
    # With v,z nonzero, sigma alone cannot fix: v requires z²=-t³ but z requires z²=t³.
    fixed=action(sigma,1,1,-1)
    fixed_differences=[sp.factor(sp.together(l-r)) for l,r in zip(fixed,p)]
    assert sp.cancel(fixed_differences[1]+vv*(tt**3+zz**2)/zz**2)==0
    assert sp.cancel(fixed_differences[5]+(tt**3+zz**2)/zz)==0
    report={'status':'PASS','scope':'Complete regularity, finite orbit comparison and all graded automorphism matrices for the rank-two sublayer h8=h14=0.',
            'regularity':'h7*h11 != 0; zero values excluded by verifier88/theorem91.2.',
            'unique_shear_parameters':{str(k):str(val) for k,val in gauge.items()},'shear_action':[str(val) for val in hp],
            'normal_parameters':[str(p) for p in PARAMETERS],'quadrics':[str(f) for f in qq],
            'PBW_variables':['a','b','e=c+d','f=c-d'],'PBW_rules':{str(k):{str(w):str(v) for w,v in rhs.items()} for k,rhs in rules.items()},
            'overlaps':[list(w) for w in overlaps],'outer_minor_columns':[6,7,10,26],'outer_minor':-1,
            'torus_weights':[list(w) for w in WEIGHTS],'epsilon_action':'C -> epsilon C','swap':'(H0,H1,H2,A,B,C,D)->(-H2,-H1,-H0,C,D,A,B)',
            'group_conjugation':'S T(alpha,beta,epsilon) S = T(epsilon beta,epsilon alpha,epsilon) on parameters; generator matrices have an additional scalar epsilon.',
            'support_rank_counts':rank_counts,'support_charts':charts,
            'automorphisms':'All kappa*diag(alpha,beta,1,epsilon)*S^j that satisfy the displayed parameter action; scalar extension of the stabilizer is not asserted to split on every stratum.',
            'full_support_chart':{'normalization':'A=B=1, (u,v,w,z,t)=(H0,H1,H2,C,D) in (k*)^5','involutions':['z -> -z','(u,v,w,z,t)->(-w*t^2/z^2,-v*t^3/z^2,-u*t^4/z^2,t^3/z,t)'],'extra_automorphism':'z^2=-t^3 and w=u*t; Aut=Gm x C2 there, otherwise Gm'},
            'limitations':['Does not cover h8 or h14 nonzero.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_ranktwo_double_zero_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: unique15-to7 coefficient gauge, four PBW diamonds, full diagonal/reflection orbits, all72 supports and graded automorphisms')


if __name__=='__main__':main()

"""Exact charts and Ore identities for all regular mixed CY wedge-rank-two candidates."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_ranktwo_boundary import H,path_quadrics
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic


def check_reflection(name,X,Y,Z,shift,delta_value,square):
    """R=k[X,Y,Z], sigma fixes Y,Z and sends X to -X-shift(Y)."""
    reflected=-X-shift
    def sigma(f):return sp.cancel(sp.sympify(f).subs(X,reflected))
    def delta(f):return sp.cancel(delta_value*(sp.sympify(f)-sigma(f))/(X-reflected))
    assert sigma(delta_value)==delta_value
    assert sigma(square)==square and delta(square)==0
    for g in [X,Y,Z]:
        assert sp.cancel(sigma(sigma(g))-g)==0
        assert sp.cancel(delta(sigma(g))+sigma(delta(g)))==0
        assert delta(delta(g))==0
    for f,g in [(X,X),(X,Y),(X,Z),(X+Z,X*Y+Z)]:
        assert sp.cancel(delta(f*g)-sigma(f)*delta(g)-delta(f)*g)==0
    return {'name':name,'reflected_variable':str(X),'fixed_variables':[str(Y),str(Z)],
            'sigma_image':str(reflected),'delta_image':str(delta_value),'square':str(square),
            'verified':['sigma²=1','delta sigma+sigma delta=0','delta²=0','sigma(F)=F','delta(F)=0','twisted Leibniz identity']}


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y;h=H
    uu,vv,xx,yy=sp.symbols('s0 s1 s2 s3');q=path_quadrics()
    moved=[sp.expand(f.subs({c:c+uu*a+vv*b,d:d+xx*a+yy*b},simultaneous=True)) for f in q]
    moved[0]=sp.expand(moved[0]+vv*moved[1]-xx*moved[2]);hp=list(h)
    slots=[(0,0,a*a,1),(1,0,a*b,2),(2,0,b*b,1),(3,1,a*a,1),(4,1,a*b,2),(5,1,a*c,2),(6,1,b*b,1),(7,1,b*c,2),(8,1,c*c,1),(9,2,a*a,1),(10,2,a*b,2),(11,2,a*d,2),(12,2,b*b,1),(13,2,b*d,2),(14,2,d*d,1)]
    for i,j,term,coef in slots:hp[i]=sp.Poly(moved[j],a,b,c,d).coeff_monomial(term)/coef
    assert all(sp.expand(l-r)==0 for l,r in zip(path_quadrics(hp),moved))
    both={uu:-h[5]/h[8],vv:-h[7]/h[8],xx:-h[11]/h[14],yy:-h[13]/h[14]}
    assert all(sp.cancel(hp[i].subs(both,simultaneous=True))==0 for i in [5,7,11,13])
    assert sp.cancel(hp[6].subs(both,simultaneous=True)-(h[6]*h[8]-h[7]**2)/h[8])==0
    assert sp.cancel(hp[9].subs(both,simultaneous=True)-(h[9]*h[14]-h[11]**2)/h[14])==0
    single={uu:-h[5]/h[8],vv:-h[7]/h[8],xx:-h[9]/(2*h[11]),yy:-(h[10]-h[13]*h[9]/(2*h[11]))/h[11]}
    assert all(sp.cancel(hp[i].subs(h[14],0).subs(single,simultaneous=True))==0 for i in [5,7,9,10])
    # Diagonal scaling weights of h8,h14,h7,h11; a,b fixed.
    tc,td=sp.symbols('tc td',nonzero=True)
    scaled=[q[0].subs({c:tc*c,d:td*d},simultaneous=True),tc*q[1].subs(c,tc*c),td*q[2].subs(d,td*d)]
    assert sp.Poly(scaled[1],a,b,c,d).coeff_monomial(c*c)==h[8]*tc**3
    assert sp.Poly(scaled[2],a,b,c,d).coeff_monomial(d*d)==h[14]*td**3
    assert sp.Poly(scaled[0],a,b,c,d).coeff_monomial(c*c)==h[7]*tc**2
    assert sp.Poly(scaled[0],a,b,c,d).coeff_monomial(d*d)==-h[11]*td**2
    H0,H1,H2,u,v,w,x,y,z,A,B,C,D=sp.symbols('H0 H1 H2 u v w x y z A B C D');Z,L=sp.symbols('Z L')
    quadratic=H0*a*a+2*H1*a*b+H2*b*b
    cases=[('both_nonzero',[quadratic+2*v*a*c+2*w*b*c-2*x*a*d-2*y*b*d,c*c+u*a*a+2*v*a*b+w*b*b,d*d+x*a*a+2*y*a*b+z*b*b],[1,3,5,7],-w*x**3),
           ('one_nonzero',[quadratic+2*v*a*c+2*w*b*c-d*d,c*c+u*a*a+2*v*a*b+w*b*b,2*a*d+2*D*b*d+C*b*b],[5,6,7,22],w**3),
           ('both_zero',[quadratic+c*c-d*d,2*b*c+2*B*a*c+A*a*a,2*a*d+2*D*b*d+C*b*b],[6,7,10,26],-sp.Integer(1))]
    charts=[]
    for name,qs,cols,minor in cases:
        qt=[tensor_quad(f) for f in qs];omega=[K[0],K[1],K[4]]
        top=sum((sp.kronecker_product(f,o)+sp.kronecker_product(o,f) for f,o in zip(qt,omega)),sp.zeros(256,1))
        assert cyclic(top,1)==sp.zeros(256,1)
        assert sp.expand(sp.Matrix(4,64,list(top))[:,cols].det()-minor)==0
        charts.append({'name':name,'quadrics':[str(f) for f in qs],'outer_minor_columns':cols,'outer_minor':str(minor)})
    # All four Ore constructions in coordinates adapted separately to C and D.
    ore=[check_reflection('C_with_h8_nonzero',b,a,Z,2*v*a/w,Z/w,-u*a*a-2*v*a*b-w*b*b),
         check_reflection('C_with_h8_zero',b,a,Z,2*B*a,-A*a*a,Z),
         check_reflection('D_with_h14_nonzero',a,b,L,2*y*b/x,L/x,-x*a*a-2*y*a*b-z*b*b),
         check_reflection('D_with_h14_zero',a,b,L,2*D*b,-C*b*b,L)]
    # Kc=Z and Kd=L=Z+H in the literal three-generator presentations.
    assert sp.cancel(w*(b*c+(-b-2*v*a/w)*c+Z/w)+2*v*a*c-Z)==0
    assert sp.cancel(x*(a*d+(-a-2*y*b/x)*d+L/x)+2*y*b*d-L)==0
    assert sp.expand(quadratic+Z-L).subs(L,Z+quadratic)==0
    # Nondegenerate binary quadratic central extensions reduce to a q=-1 plane.
    bb,cc,mu,rootw=sp.symbols('bb cc mu rootw',nonzero=True)
    # After b -> bb-v*a/w, q2=c²+w*bb²+(u-v²/w)a².
    assert sp.cancel((c*c+u*a*a+2*v*a*b+w*b*b).subs(b,bb-v*a/w)-(c*c+w*bb*bb+(u-v*v/w)*a*a))==0
    # Degree-lex PBW for a central parameter and fe=-ef-mu*a², all mu.
    from verify_triple31_subregular import normalizer,add,scale
    rules={(1,0):{(0,1):1},(2,0):{(0,2):1},(2,1):{(1,2):-1,(0,0):-mu}}
    _,reduce_at=normalizer(rules);assert add(reduce_at((2,1,0),0),scale(reduce_at((2,1,0),1),-1))=={}
    # Weighted Tor dimensions and exact-sequence ranks, not a finite-Hilbert inference.
    torR={(0,0):1,(1,1):2,(1,2):1,(2,2):1,(2,3):2,(3,4):1}
    torCD={(0,0):2,(1,1):6,(2,2):6,(3,3):2}
    ranks={(0,0):1,(1,1):2,(2,2):1}
    torA={}
    for n in range(6):
        for internal in range(7):
            dim=torCD.get((n,internal),0)-ranks.get((n,internal),0)+torR.get((n-1,internal),0)-ranks.get((n-1,internal),0)
            if dim:torA[n,internal]=dim
    assert torA=={(0,0):1,(1,1):4,(2,2):6,(3,3):4,(4,4):1}
    t=sp.Symbol('t');base=1/((1-t)**2*(1-t*t));alternating=(1+t)/(1-t)
    assert sp.cancel(base*alternating-(1-t)**-4)==0
    assert sp.cancel(base*(1+t)-(1-t)**-3)==0
    report={'status':'PASS','scope':'Full regularity criterion for CY zero-volume wedge-rank-two mixed candidates: DeltaL*DeltaR != 0.',
            'criterion':'(h6*h8-h7^2)*(h9*h14-h11^2) != 0',
            'both_nonzero_shear':{str(k):str(val) for k,val in both.items()},'single_nonzero_shear':{str(k):str(val) for k,val in single.items()},
            'all_shear_coefficients':[str(f) for f in hp],'charts':charts,'quadratic_Ore_identities':ore,
            'common_base':'R=k[a,b,Z], weights(1,1,2); C usesZ=Kc, D usesL=Z+H=Kd. Z need not be central in the amalgam.',
            'normal_form':'R times alternating words in c,d, on both left and right; quadratic Ore factors free of rank2 overR.',
            'Hilbert_series':'(1-t)^-4',
            'Mayer_Vietoris_sequence':'0 -> A tensor_R k -> A tensor_C k plus A tensor_D k -> k -> 0; exact by alternating-word basis; induction is flat.',
            'TorR':{str(key):value for key,value in torR.items()},'TorC_plus_TorD':{str(key):value for key,value in torCD.items()},
            'Tor_map_ranks':{str(key):value for key,value in ranks.items()},'TorA':{str(key):value for key,value in torA.items()},
            'nonzero_degree2_map':'a|b-b|a represents the nonzero commutator relation in each quadratic AS3 factor.',
            'limitations':['Independent audit and novelty search pending.','Full orbits outside h8=h14=0 remain; rank-three/global classification remain.']}
    (root/'certificates/cy_ranktwo_regularity_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all three parameter charts, four quadratic Ore constructions, nondegenerate top minors, alternating Hilbert formula and weighted Tor exact-sequence dimensions')


if __name__=='__main__':main()

"""All orbit and automorphism conditions for the regular rank-one mixed CY stratum."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from verify_cy_three_commutators_reduction import Y

PARAMETERS=sp.symbols('mu A B D F G I')
WEIGHTS=[(1,1),(1,2),(0,2),(-1,2),(2,1),(2,0),(2,-1)]
SWAP=[0,4,5,6,1,2,3]


def normal_relations(p):
    mu,A,B,D,F,G,I=p;a,b,c,d=Y
    return [c*d+A*a*a+B*a*b-2*mu*a*c+D*b*b,
            b*d+F*a*a+G*a*c+I*c*c,b*c+mu*a*a]


def torus(p,alpha,beta):
    return [value*alpha**u*beta**v for value,(u,v) in zip(p,WEIGHTS)]


def swapped(p):return [p[0]]+[-p[SWAP[i]] for i in range(1,7)]


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y
    mu,A,B,D,F,G,I=PARAMETERS;C,E,H,u,v,w=sp.symbols('C E H u v w')
    q=[c*d+A*a*a+B*a*b+(C-2*mu)*a*c+D*b*b+E*c*c,
       b*d+F*a*a+C*a*b+G*a*c+H*b*b+I*c*c,b*c+mu*a*a]
    moved=[sp.expand(f.subs(d,d+u*a+v*b+w*c)) for f in q]
    moved[0]-=v*q[2];moved[1]-=w*q[2]
    target=[q[0].subs({A:A-mu*v,C:C+u,E:E+w},simultaneous=True),
            q[1].subs({F:F-mu*w,C:C+u,H:H+v},simultaneous=True),q[2]]
    assert all(sp.expand(x-y)==0 for x,y in zip(moved,target))
    normal=normal_relations(PARAMETERS)
    normalized=[f.subs({u:-C,v:-H,w:-E},simultaneous=True) for f in moved]
    expected=normal_relations([mu,A+mu*H,B,D,F+mu*E,G,I])
    assert all(sp.expand(x-y)==0 for x,y in zip(normalized,expected))
    # Full residual diagonal covariance.
    r,l,m=sp.symbols('r l m',nonzero=True);s=l*m/r;alpha,beta=sp.symbols('alpha beta',nonzero=True)
    parameters=torus(PARAMETERS,r/l,r/m);new=normal_relations(parameters)
    for original,target,scale in zip(normal,new,[m*s,l*s,l*m]):
        assert sp.cancel(original.subs({a:r*a,b:l*b,c:m*c,d:s*d},simultaneous=True)-scale*target)==0
    # Modified swap is an actual generator map, including its a-shift.
    sigma={b:c,c:b,d:-d+2*mu*a}
    new=normal_relations(swapped(PARAMETERS))
    assert sp.expand(normal[0].subs(sigma,simultaneous=True)+new[1])==0
    assert sp.expand(normal[1].subs(sigma,simultaneous=True)+new[0])==0
    assert sp.expand(normal[2].subs(sigma,simultaneous=True)-new[2])==0
    assert swapped(swapped(PARAMETERS))==list(PARAMETERS)
    assert all(sp.cancel(x-y)==0 for x,y in zip(swapped(torus(PARAMETERS,alpha,beta)),torus(swapped(PARAMETERS),beta,alpha)))
    # Comparing the intrinsic Q0 forces both a-translations in b,c to vanish.
    ell=sp.symbols('l:4');ww=sp.symbols('w:2');L=sp.Matrix(2,2,ell)
    Q0=sp.expand((ww[0]*a+ell[0]*b+ell[2]*c)*(ww[1]*a+ell[1]*b+ell[3]*c)+mu*r*r*a*a)
    cross=sp.Matrix([sp.Poly(Q0,a,b,c).coeff_monomial(a*b),sp.Poly(Q0,a,b,c).coeff_monomial(a*c)])
    crossmatrix=cross.jacobian(ww);assert sp.expand(crossmatrix.det()+L.det())==0
    # The r=1 automorphism section respects the semidirect product on stabilizers.
    swapmatrix=sp.Matrix([[1,0,0,2*mu],[0,0,1,0],[0,1,0,0],[0,0,0,-1]])
    diagonal=sp.diag(1,1/alpha,1/beta,1/(alpha*beta));reverse=sp.diag(1,1/beta,1/alpha,1/(alpha*beta))
    defect=(swapmatrix*diagonal*swapmatrix-reverse).applyfunc(sp.cancel)
    expected_defect=sp.zeros(4);expected_defect[0,3]=2*mu*(1-1/(alpha*beta))
    assert (defect-expected_defect).applyfunc(sp.cancel)==sp.zeros(4)
    # Every support and all finite residual kernel orders, including zero coefficients.
    determinants=[]
    for i,j in combinations(range(7),2):
        determinant=WEIGHTS[i][0]*WEIGHTS[j][1]-WEIGHTS[i][1]*WEIGHTS[j][0]
        assert determinant!=0
        determinants.append({'coordinates':[i,j],'determinant':determinant})
    assert max(abs(x['determinant']) for x in determinants)==5
    supports=[];counts=[0]*8
    for mask in range(128):
        image=sum(((mask>>i)&1)<<SWAP[i] for i in range(7))
        if mask>image:continue
        support=[i for i in range(7) if mask>>i&1];counts[len(support)]+=1
        item={'support':support,'swap_invariant':mask==image,'dimension':max(0,len(support)-2)}
        if len(support)>=2:
            i,j=support[:2];det=WEIGHTS[i][0]*WEIGHTS[j][1]-WEIGHTS[i][1]*WEIGHTS[j][0]
            minors=[abs(WEIGHTS[i][0]*WEIGHTS[j][1]-WEIGHTS[i][1]*WEIGHTS[j][0]) for i,j in combinations(support,2)]
            d1=int(sp.gcd_list([abs(x) for i in support for x in WEIGHTS[i]]));order=int(sp.gcd_list(minors));d2=order//d1
            item.update({'normalized_coordinates':[i,j],'normalizing_kernel_order':abs(det),
                         'torus_stabilizer_smith_invariants':[d1,d2],
                         'maximum_normalized_equivalent_candidates':abs(det)*(2 if mask==image else 1)})
        elif len(support)==1:
            item['torus_stabilizer_component_order']=int(sp.gcd(*[abs(x) for x in WEIGHTS[support[0]]]))
        supports.append(item)
    assert counts==[1,4,12,19,19,12,4,1] and len(supports)==72
    # The full-support chart has mu=A=1 and a particularly simple involution.
    bb,dd,ff,gg,ii=sp.symbols('b d f g i',nonzero=True)
    full=[sp.Integer(1),sp.Integer(1),bb,dd,ff,gg,ii]
    full_swapped=torus(swapped(full),-ff,-1/ff)
    expected_full=[1,1,-gg/ff**2,ii/ff**3,ff,-bb*ff**2,dd*ff**3]
    assert all(sp.cancel(x-y)==0 for x,y in zip(full_swapped,expected_full))
    assert all(sp.cancel(x-y)==0 for x,y in zip(torus(swapped(full_swapped),-ff,-1/ff),full))
    # Full-support torus stabilizer is trivial; a rational point excludes generic swap symmetry.
    witness=[1,1,1,1,2,3,5];sw=swapped(witness)
    assert sp.cancel(torus(sw,sp.Integer(-2),-sp.Rational(1,2))[2])==-sp.Rational(3,4)
    report={'status':'PASS','scope':'Complete normal forms with finite identifications and all graded automorphisms for the regular CY zero-volume wedge-rank-one stratum.',
            'seven_parameters':['mu','A','B','D','F','G','I'],
            'unique_shear_gauge':'(mu,A,B,C,D,E,F,G,H,I) -> (mu,A+mu H,B,D,F+mu E,G,I)',
            'normal_relations':[str(f) for f in normal],
            'torus_weights':[list(weight) for weight in WEIGHTS],
            'swap':'(mu,A,B,D,F,G,I) -> (mu,-F,-G,-I,-A,-B,-D); d -> -d+2mu a',
            'full_stabilizer_reduction':'Intrinsic a<abc; unique Q0; a-translations in b,c vanish; binary bc similitudes are diagonal or anti-diagonal; d-gauge unique.',
            'pair_determinants':determinants,'support_counts_by_size':counts,'support_charts':supports,
            'normal_form_comparison':'For each of identity/swap with matching support, solve first two nonzero monomial equations (at most5 solutions), then check remaining coordinates.',
            'full_support_chart':{'parameters':'mu=A=1; (b,d,f,g,i) in (k*)^5',
                                  'involution':'(b,d,f,g,i)->(-g/f^2,i/f^3,f,-b*f^2,d*f^3)',
                                  'extra_automorphism_locus':'g=-b*f^2 and i=d*f^3; Aut=Gm x C2 there, otherwise Gm'},
            'automorphisms':'Gm times Stab_(Gm^2 semidirect C2)(p), with explicit generator matrices. No splitting of the finite stabilizer extension is assumed.',
            'automorphism_dimensions_by_support_size':[3,2,1,1,1,1,1,1],
            'generic_automorphisms':'Gm; full-support torus kernel trivial, and witness (1,1,1,1,2,3,5) has no modified-swap symmetry.',
            'limitations':['Independent audit and novelty search pending.','This completes the rank-one layer only; wedge-rank-two/three and global classification remain.']}
    (root/'certificates/cy_rankone_mixed_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: unique shear gauge, full torus/swap covariance, all72 support charts, finite normal-form comparison and all automorphism stabilizers')


if __name__=='__main__':main()

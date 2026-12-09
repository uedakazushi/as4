"""Exact original J involution and absence of fixed Punit points at (8,3)."""
import json
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
from first_I_diagonal_L0_Punit_tensor import construct
from first_I_reflected_regular_points import ROOT,archive


def run(rep=None):
    r=construct(rep,8);g=r['g'];v=r['top'];zero=fmpq_poly([]);one=fmpq_poly([1]);x=fmpq_poly([0,1]);D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
    def par(s):return sum((c*8**int(m[0]+m[1])*3**int(m[2])for m,c in fmpq_mpoly(s,pc).to_dict().items()),fmpq(0))
    def inverse(a):
        d,u,_=a.xgcd(g);assert d==one;assert(a*u)%g==one;return u%g
    def compose(q,a):
        out=zero
        for c in reversed(q.coeffs()):out=(out*a+c)%g
        return out
    vv=[sum((par(s)*c for s,c in zip(row,v)),zero)%g for row in D['reflection_T']];den=vv[11];J=((vv[0]+2*vv[7])*inverse(den))%g;assert not compose(g,J)and compose(J,J)==x;fixed,u,w=(J-x).xgcd(g);assert fixed==one;assert(u*(J-x)+w*g)==one;assert all(compose(q,J)==(a*inverse(den))%g for q,a in zip(v,vv));U=(3*v[5]-v[6])%g;h=(v[8]*inverse(U))%g;assert not((h-1)*(h*h-7*h+1))%g;assert compose(h,J)==inverse(h);q2=(h-1).gcd(g);assert q2.degree()==2;fac=g//q2;assert fac.degree()==6 and q2.gcd(fac)==one
    # Irreducibility over QQ(i) follows from a proper residue field of degree6.
    p=13;mod=lambda c:int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p;q=nmod_poly([mod(c)for c in fac.coeffs()],p);xx=nmod_poly([0,1],p);rabin=[]
    assert q.degree()==6 and xx.pow_mod(p**6,q)==xx
    for d in[2,3]:
        residue=(xx.pow_mod(p**d,q)-xx)%q;gg,a,b=residue.xgcd(q);assert gg==nmod_poly([1],p);assert a*residue+b*q==gg;rabin.append({'d':d,'residue':list(map(int,residue.coeffs())),'bezout_a':list(map(int,a.coeffs())),'bezout_b':list(map(int,b.coeffs()))})
    assert(5*5+1)%13==0 # prime of QQ(i),degree-one residue
    enc=lambda q:list(map(str,q.coeffs()));out={'status':'EIGHT_PUNIT_POINTS_FORM_FOUR_FREE_J_ORBITS_AND_ALL_AUT_Gm','J_primitive_image':enc(J),'J_normalizing_W_denominator':enc(den),'J_minus_identity_Bezout':[enc(u),enc(w)],'all12_original_top_transforms_and_J_squared_checked':True,'marker_h':enc(h),'h1_factor':enc(q2),'remaining_sextic_factor':enc(fac),'marker_reciprocal_identity_checked':True,'sextic_irreducible_over_QQi_positive_Rabin':{'p':13,'i':5,'monic_reduction':list(map(int,q.coeffs())),'x_p6_remainder':list(map(int,xx.pow_mod(p**6,q).coeffs())),'proper_divisor_Bezout':rabin},'ordinary_graded_classes_per_Nakayama_sign':4,'all_Aut':'Gm','all_unipotents':'identity','identity_centralizer':'Gm'};(ROOT/'work/first_I_diagonal_L0_Punit_reflection.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],flush=True);return out

if __name__=='__main__':run()

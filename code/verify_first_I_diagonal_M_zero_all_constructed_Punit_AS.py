#!/usr/bin/env python3
"""All closed M0 constructed individualPunit AS and uniform diagonal Aut.

Original15Q/15SchurPf/globalPunitcubic,28actualnorms,2positiveBezoutcovers.
600s/2GiB,120s stages;field100/40000bit,scalar1600/250000bit unchanged.
"""
import argparse,functools,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_M_zero_remaining_cubic_tensor import construct,det
from first_I_diagonal_M_zero_remaining_raw_norms import run as chart
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_M_zero_all_constructed_individual_Punit_AS_and_uniform_Aut.json.gz'


def elimination():
    u,S,F,U,y,r=sp.symbols('u S F U y r');h=u;t=u+1/u;ell=(h-1)**2/u;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');polys=[];den=[]
    for q in old['source_conics_after_exact_content_divisions']:
        e=sum(sp.Rational(c)*h**a*t**b*S**m[0]*F**m[1]*U**m[2]for m,cs in q for(a,b),c in cs);e=sp.factor(e.subs({F:y/(u+1),S:(ell-h*h*t*y/(u+1)+2*h*h*U)/((h-1)**2*(h+1))}));aa,bb=sp.fraction(e);polys.append(aa);den.append(bb)
    Q=r**4+2*r**3+r*r+8*r+24+4*r*(r*r+3*r+6)*y+4*(2*r*r-1)*y*y-4*r*(r+1)*y**3;mult=16*u**16*(u-1)**12*(u+1)**8
    res=sp.resultant(*polys,U);assert not sp.expand(res-mult*Q.subs(r,t));disc=-16*(r-2)**2*(r+1)**4*(r+2)**2*(27*r**4+134*r**3+211*r*r+88*r-24);assert not sp.expand(sp.discriminant(Q,y)-disc)
    lit=lambda e,vs:[[list(m),str(c)]for m,c in sp.Poly(e,*vs).terms()]
    return{'original_chart_conic_numerators':[lit(q,(u,y,U))for q in polys],'original_chart_conic_denominators':list(map(str,den)),'resultant_unit_multiplier':str(mult),'Q_in_r_y':str(Q),'resultant_identity_exact':True,'discriminant_exact':str(disc),'base_domain':'u(u^2-1)(u^2+1)(u^2+u+1)!=0,equivalently r(r^2-4)(r+1)!=0','global_chart':'h=u,r=u+1/u,n=r+1,t=r,ell=(h-1)^2/u,F=y/(u+1).Punit implies ell!=0 by the retained original Pf factorization.Whole M0 includes t=-r by an actual sign generator change.'}


def original_equations():
    B,E,u,h,t,T,n,S,z,U,v,C,R,W,P,src=construct();qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));vs=v+[E(n),E(n),E(t)];total=lambda xs:sum(xs,E.zero);count=0
    for text in qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]:
        q=E.zero
        for m,c in fmpq_mpoly(text,pc).to_dict().items():
            a=E(B(sp.Rational(str(c))))
            for b,e in zip(vs,m):
                if e:a*=b**e
            q+=a
        assert not q;count+=1
    assert count==15
    @functools.cache
    def pf(ids):
        if not ids:return E.one
        return total((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids)))
    for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
    d=det(list(map(list,zip(*[(P*b).values for b in E.basis]))),B);assert d==B(2)*(u-1)**23*(u+1)**7*(u*u+1)*(u*u+u+1)/(u**26);assert not d.imag
    src['all15_original_quadrics_exact']=True;src['all15_original_principal_Schur_8Pf_exact']=True;src['all495_8Pf_logical_extension']='Punit makes the first6 skew block invertible;the15 checked8Pf are P times the15 entries of its skew Schur complement,so all4958Pf vanish.';src['actual_P_norm3']=encode(d);src['all_P_inverse_coordinate_denominators_are_base_units']=True
    # Every final model scalar is regular on the declared base. Explicitly
    # divide its denominator's squarefree support into the allowed product.
    x=fmpq_poly([0,1]);allowed=x*(x*x-1)*(x*x+1)*(x*x+x+1);poles=[]
    def walk(a):
        if isinstance(a,dict):
            if all(k in a for k in['real','imag','den']):
                dd={tuple(m):fmpq(c)for m,c in a['den']};q=fmpq_poly([dd.get((j,),0)for j in range(max((m[0]for m in dd),default=-1)+1)]);assert q;q=q//q.gcd(q.derivative());assert not allowed%q;poles.append(list(map(str,q.coeffs())))
            else:
                for b in a.values():walk(b)
        elif isinstance(a,list):
            for b in a:walk(b)
    walk(src);src['all_final_model_pole_supports_checked']=poles;src['base_max_degrees_after_fresh_Q_and_Schur']=B.max_degrees;return src





def uniform_Aut_and_counts():
    n,t,S,F,W=sp.symbols('n t S F W');old=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');frame=old['original_polynomial_plane'];vs=[n,t,S,F,W];ev=lambda q:sum(sp.Rational(c)*sp.prod(x**e for x,e in zip(vs,m))for m,c in q);v=[sp.cancel(ev(q)/ev(frame['common_denominator']))for q in frame['top_coordinate_numerators']];data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');T=sp.Matrix([[sp.sympify(c).subs({'x':n,'y':n})for c in row]for row in data['reflection_T']]);jv=T*sp.Matrix(v);expected=[S+t*F,-F,4*(n-2)*S+2*t*(n-2)*F-W];assert all(not sp.cancel(jv[j]-a)for j,a in zip([4,5,11],expected))
    J=sp.Matrix([[1,t,0],[0,-1,0],[4*(n-2),2*t*(n-2),-1]]);plus=sp.Matrix([1,0,2*(n-2)]);minus=sp.Matrix([[-t/2,0],[1,0],[0,1]]);assert J*plus==plus and(J*minus+minus).applyfunc(sp.expand)==sp.zeros(3,2);assert (J*J-sp.eye(3)).applyfunc(sp.expand)==sp.zeros(3)
    pf=archive('certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz')['fresh_original_h1_main_P_and_three_binary_projective_resultants'];lines=[sp.expand(ev(q))for q in pf['lines']];assert not sp.expand(lines[0]-2*S-t*F) and not sp.expand(lines[1]-(F*(n-3)*t+2*S*(n-2)-W));assert not sp.expand(ev(pf['original_denominator_cleared_P'])-8*(n+1)*sp.prod(lines));assert not sp.expand(lines[0].subs(S,-t*F/2));assert not sp.expand(lines[1].subs({F:0,W:2*(n-2)*S}))
    # Exact h1 geometry on M0 away from the already retained L/G/D1 bridges.
    r=sp.Symbol('r');N=r+1;Tr=r*r;G=-Tr*Tr+(2*N*N-6*N+8)*Tr-9*N*N+30*N-25;L=N+1-Tr;H=Tr*Tr+(N*N-3*N-8)*Tr+N**3-9*N*N+15*N+25;D1=N*N-6*N+4*Tr-7;assert sp.expand(G-(r-2)**2*(r*r+2*r-1))==0;assert sp.expand(L+(r-2)*(r+1))==0;assert sp.expand(H-2*(r-2)**2*(r+2)**2)==0;assert sp.expand(D1-(r-2)*(5*r+6))==0
    q=[]
    for co in old['source_conics']:q.append(sp.expand(sum(sp.Rational(c)*n**a*t**b*S**m[0]*F**m[1]*W**m[2]for m,cs in co for(a,b),c in cs)))
    finite=[p.subs({n:-2,t:-3,F:1})for p in q];gb=sp.groebner(finite,W,S);expectedgb=sp.groebner([8*S+W-sp.Rational(55,3),S*S-3*S+sp.Rational(19,9)],W,S);assert gb==expectedgb;inf=[sp.factor(p.subs({n:-2,t:-3,F:0,S:1}))for p in q];assert all(not sp.expand(a-b)for a,b in zip(inf,[(W*W+16*W+74)/2,0]));assert all(sp.discriminant(p,a)!=0 for p,a in[(S*S-3*S+sp.Rational(19,9),S),(W*W+16*W+74,W)]);assert [p.subs({n:-2,t:-3,F:0,S:0,W:1})for p in q]==[sp.Rational(1,2),0]
    x=fmpq_poly([0,1]);f=27*x**4+134*x**3+211*x*x+88*x-24;assert f.gcd(f.derivative()).degree()==0;assert f.gcd(x*(x*x-4)*(x+1)*(x*x+2*x-1)*(5*x+6)*(x+3)).degree()==0;A=-4*x*(x+1);Bb=4*(2*x*x-1);Cc=4*x*(x*x+3*x+6);g,a,b=f.xgcd(Bb*Bb-3*A*Cc);assert g.degree()==0;a/=g[0];b/=g[0];assert a*f+b*(Bb*Bb-3*A*Cc)==1
    return{'uniform_diagonal_Aut_theorem':'For every constructed individualPunit point on the full diagonal n!=-1,3,t(T-4)!=0,if it is targetAS then fullAutGm,no nonidentityunipotent,andidentitycentralizerGm.No ASsufficiency assertion outside the separately proved loci.','actual_h1_all12_top_reflection_identity_checked':True,'h1_reflection_on_SFW':list(map(str,expected)),'all_projective_J_fixed_components':{'plus_eigenpoint':list(map(str,plus)),'minus_eigenplane_basis':[[str(c)for c in row]for row in minus.tolist()]},'original_P_divisible_by_both_linear_factors':list(map(str,lines[:2])),'J_fixed_implies_Pzero_exact':True,'remaining_marker_J_fixed_exclusion':'J exchanges distinct h,h^-1 markerplanes;their closed disjointness is the retained universal6minor.','nzero_case':'Retained projectiveS3 action is free on every individualPunit point,allclosed120.','M0_h1_divisor_and_discriminant_restrictions':{'L':str(sp.factor(L)),'G':str(sp.factor(G)),'H':str(sp.factor(H)),'D1':str(sp.factor(D1))},'M0_h1_Aline_pole_closed_fiber':{'n':-2,'t':-3,'finite_Groebner_basis':list(map(str,gb.polys)),'infinity_quadratic':'W^2+16W+74','four_distinct_points_exact':True},'remaining_cubic_ramification_polynomial':list(map(str,f.coeffs())),'no_triple_root_positive_Bezout':[list(map(str,p.coeffs()))for p in[a,b]],'constructed_geometric_counts':'Withr=n-1,t=+/-r,r(r^2-4)!=0: r=-1 gives6points/1class persign; r^2+2r-1=0 or5r+6=0 or27r4+134r3+211r2+88r-24=0 gives8points/4classes persign;otherwise10points/5classes persign.Each remainingcubic has one doublepoint at the4ramification rvalues.','h1_count_bridges':'Retained118 gives2individualPunitpoints onG0;114 gives2doublegeometricpoints onD1;120gives2h1Punitpoints atr=-1.Otherh1fibers are4distinct by the exacttwo-tower discriminants,with the Alinepole r=-3 checked independently here.','scope':'Counts are for constructed individualPunit AS points,not original whole M0 exhaustion.'}


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();elim=elimination();stage();orig=original_equations();charts={};covers=[];x=fmpq_poly([0,1]);allowed=x*(x*x-1)*(x*x+1)*(x*x+x+1);allowed/=allowed.leading_coefficient()
    for sign in[1,-1]:
        ds=[]
        for j in[0,1]:stage();a=chart(j,sign);charts[f'chart{j}_sign{sign}']=a;ds.append(fmpq_poly([fmpq(c)for c in a['D']]))
        g,a,b=ds[0].xgcd(ds[1]);lc=g.leading_coefficient();g,a,b=[p/lc for p in[g,a,b]];assert g==allowed and a*ds[0]+b*ds[1]==allowed;covers.append({'nil_sign':sign,'chart_Ddegrees':[p.degree()for p in ds],'gcd':list(map(str,g.coeffs())),'positive_Bezout_coefficients':[list(map(str,p.coeffs()))for p in[a,b]]})
    stage();counts=uniform_Aut_and_counts();pins=['code/first_I_diagonal_M_zero_remaining_cubic_tensor.py','code/first_I_diagonal_M_zero_remaining_Koszul_witnesses.py','code/first_I_diagonal_M_zero_remaining_raw_norms.py','code/first_I_diagonal_L_zero_remaining_cubic_tensor.py','code/first_I_diagonal_bounded_gaussian.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_h1_D1_zero_all_closed_AS.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex']
    for p in pins:assert(ROOT/p).is_file(),p
    out={'status':'ALL_CLOSED_M_ZERO_CONSTRUCTED_INDIVIDUAL_PUNIT_KOSZUL_AS4_COMPLETE_AND_UNIFORM_DIAGONAL_CONSTRUCTED_AS_AUT_GM','base':'M0:(n-1)^2=T=t^2,t(T-4)!=0;representative r=n-1,t=r and actual t-sign isomorphism','global_cubic_elimination':elim,'fresh_original_equations_and_Punit_cubic':orig,'four_actual_source_norm_charts':charts,'two_positive_Bezout_covers':covers,'h1_and_nzero_bridges':'h1 all individualPunit complete118;n0 r=-1 complete120/124.','uniform_Aut_and_Mzero_counts':counts,'sufficiency_logic':'Actualnil/plane/fullsource-rank/perfect-pairing certificates plus retained all-degreeFrobenius andtwo-pencil lemmas.Allclosed positiveBezout covers,no lowdegree or finitepoint AS inference.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes constructed individualPunit AS on M0 and conditional-on-AS uniformAut on allconstructed diagonal Punit points.','Original candidate exhaustion on whole M0/L0,Pzero recognition,otherdiagonalregions/forms/globalAS4remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS all closed M0 constructed individualPunit AS,uniform diagonalAut,andcounts','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'M0 all constructed closed AS/uniform Aut mismatch'

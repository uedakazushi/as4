#!/usr/bin/env python3
"""Complete all constructed L0 individual Punit AS, including closed values.

Original conic elimination,15Q/15SchurPf,global cubic Punit model,28 source
norms,two exact Bezout covers,and closed isomorphism/count witnesses.
600s/2GiB,120s stages;field100/40000bits,scalar1600/250000bits unchanged.
"""
import argparse,functools,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_L_zero_remaining_cubic_tensor import construct,det
from first_I_diagonal_L_zero_remaining_raw_norms import run as chart
from first_I_diagonal_h1_L_zero_tensors import construct as h1tensor
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_L_zero_all_constructed_individual_Punit_AS.json.gz'


def elimination():
    u,S,F,U,z,T=sp.symbols('u S F U z T');h=u*u;t=u+1/u;ell=(h-1)**2/u;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');polys=[];den=[]
    for q in old['source_conics_after_exact_content_divisions']:
        e=sum(sp.Rational(c)*h**a*t**b*S**m[0]*F**m[1]*U**m[2]for m,cs in q for(a,b),c in cs);e=sp.factor(e.subs({F:z,S:(ell-h*h*t*z+2*h*h*U)/((h-1)**2*(h+1))}));aa,bb=sp.fraction(e);polys.append(aa);den.append(bb)
    Q=T**3-2*T*T+9*T+8+4*T*(T*T+T+2)*z+4*T*(2*T*T-1)*z*z+4*T*T*(T-1)*z**3;mult=16*u**26*(u-1)**12*(u+1)**12*(u*u+1)**2
    res=sp.resultant(*polys,U);assert not sp.expand(res-mult*Q.subs(T,t*t));disc=-16*T**3*(T-4)**2*(T-1)**4*(11*T**3+2*T*T-13*T-8);assert not sp.expand(sp.discriminant(Q,z)-disc)
    # The eliminated conics are equivalent as schemes: the resultant is a
    # base unit times Q, and the U-linear coefficient has a positive inverse
    # modulo Q in construct(). No division by a variable is implicit.
    lit=lambda e,vs:[[list(m),str(c)]for m,c in sp.Poly(e,*vs).terms()]
    return{'original_chart_conic_numerators':[lit(q,(u,z,U))for q in polys],'original_chart_conic_denominators':list(map(str,den)),'resultant_unit_multiplier':str(mult),'Q_in_T_z':str(Q),'resultant_identity_exact':True,'discriminant_exact':str(disc),'base_domain':'u(u^4-1)(u^4+u^2+1)!=0,equivalently t(T-4)(T-1)!=0','global_chart':'ell=(h-1)^2/u,F=z;Punit implies ell!=0 by the retained original Pf factorization,so this loses no Punit point.'}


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
    d=det(list(map(list,zip(*[(P*b).values for b in E.basis]))),B);assert d==B(-2)*(u-1)**23*(u+1)**23*(u*u-u+1)*(u*u+u+1)/(u**33*(u*u+1));assert not d.imag
    src['all15_original_quadrics_exact']=True;src['all15_original_principal_Schur_8Pf_exact']=True;src['all495_8Pf_logical_extension']='Punit makes the first6 skew block invertible;the15 checked8Pf are P times the15 entries of its skew Schur complement,so all4958Pf vanish.';src['actual_P_norm3']=encode(d);src['all_P_inverse_coordinate_denominators_are_base_units']=True
    # Every final model scalar is regular on the declared base. Explicitly
    # divide its denominator's squarefree support into the allowed product.
    x=fmpq_poly([0,1]);allowed=x*(x**4-1)*(x**4+x*x+1);poles=[]
    def walk(a):
        if isinstance(a,dict):
            if all(k in a for k in['real','imag','den']):
                dd={tuple(m):fmpq(c)for m,c in a['den']};q=fmpq_poly([dd.get((j,),0)for j in range(max((m[0]for m in dd),default=-1)+1)]);assert q;q=q//q.gcd(q.derivative());assert not allowed%q;poles.append(list(map(str,q.coeffs())))
            else:
                for b in a.values():walk(b)
        elif isinstance(a,list):
            for b in a:walk(b)
    walk(src);src['all_final_model_pole_supports_checked']=poles;src['base_max_degrees_after_fresh_Q_and_Schur']=B.max_degrees;return src


def h1_reflection_and_counts():
    B,F,E,t,tt,n,xi,rho,v,C,W,R,P,src=h1tensor('kappa_minus');data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));total=lambda xs:sum(xs,E.zero)
    def par(s):return total(NativeQuadraticFraction(E,F(B(sp.Rational(str(c)))),F.zero)*n**int(m[0]+m[1])*tt**int(m[2])for m,c in fmpq_mpoly(s,pc).to_dict().items())
    jv=[total(par(c)*a for c,a in zip(row,v))for row in data['reflection_T']];assert all(a==-b.conjugate()for a,b in zip(jv,v));assert P==-tt**4*(tt*tt-4)**3*rho/4
    x=fmpq_poly([0,1]);f=11*x**3+2*x*x-13*x-8;assert f.gcd(f.derivative()).degree()==0;assert all(f(a)for a in[0,1,2,4]);A=4*x*x*(x-1);Bb=4*x*(2*x*x-1);Cc=4*x*(x*x+x+2);triple=Bb*Bb-3*A*Cc;g,a,b=f.xgcd(triple);assert g.degree()==0 and a*f+b*triple==g;a/=g[0];b/=g[0];assert a*f+b*triple==1
    return{'h1_actual_all12_top_reflection_identity':'Jv=-v(rho->-rho),exact before specialization','h1_P_and_two_distinct_Punit_points_except_T2':src,'cubic_ramification_polynomial':list(map(str,f.coeffs())),'no_triple_root_positive_Bezout':[list(map(str,q.coeffs()))for q in[a,b]],'constructed_geometric_counts':'T1:6points/1class per sign by retainedn0 S3;T2 or11T3+2T2-13T-8=0:6points/3classes per sign;otherwise8points/4classes per sign.Each cubic branch has one double point at its3 ramification Tvalues.','all_constructed_Aut':'Gm everywhere in the stated t(T-4)!=0 L0 base.No nonidentityunipotents;identity centralizerGm.','scope':'Counts classify the constructed individualPunit AS points.Original candidate exhaustion on the whole L0 curve is NOT inferred.'}


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();elim=elimination();stage();orig=original_equations();charts={};covers=[];x=fmpq_poly([0,1]);allowed=x*(x**4-1)*(x**4+x*x+1);allowed/=allowed.leading_coefficient()
    for sign in[1,-1]:
        ds=[]
        for j in[0,1]:stage();r=chart(j,sign);charts[f'chart{j}_sign{sign}']=r;ds.append(fmpq_poly([fmpq(c)for c in r['D']]))
        g,a,b=ds[0].xgcd(ds[1]);lc=g.leading_coefficient();g,a,b=[q/lc for q in[g,a,b]];assert g==allowed and a*ds[0]+b*ds[1]==allowed;covers.append({'nil_sign':sign,'chart_Ddegrees':[d.degree()for d in ds],'gcd':list(map(str,g.coeffs())),'positive_Bezout_coefficients':[list(map(str,q.coeffs()))for q in[a,b]]})
    stage();counts=h1_reflection_and_counts();pins=['code/first_I_diagonal_L_zero_remaining_cubic_tensor.py','code/first_I_diagonal_L_zero_remaining_Koszul_witnesses.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_diagonal_h1_L_zero_tensors.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex'];out={'status':'ALL_CLOSED_L_ZERO_CONSTRUCTED_INDIVIDUAL_PUNIT_KOSZUL_AS4_COMPLETE','base':'n=T-1,t(T-4)!=0,T=t^2,charzero algclosed,both scalarNakayamasigns','global_cubic_elimination':elim,'fresh_original_equations_and_Punit_cubic':orig,'four_actual_source_norm_charts':charts,'two_positive_Bezout_covers':covers,'h1_and_T1_bridges':'h1 all individualPunit alreadycomplete118;T1/n0 all constructedPunit complete120/124.No T2 exclusion: the cubicmodel and its norm atlas includeT2.','geometric_counts_and_full_iso_Aut_on_constructed_points':counts,'sufficiency_logic':'Punit Frobenius apolarE withHilbert1,4,6,4,1;freshnil squares/ranks,allfourplane coloninclusions andactualranks,two intrinsicperfectpairings giveall-degree Koszul family bythe retainedFrobeniusandtwo-pencil lemmas.No finiteorbitor lowdegree inference.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes AS sufficiency and iso/Aut for all constructed individualPunit points on L0;original source exhaustion on wholeL0 remainsOPEN.','Pzero recognition,otherdiagonal curves/forms/globalAS4remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS all closed L0 constructed individualPunit AS and counts/iso/Aut','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'L0 all constructed individualPunit closed AS mismatch'

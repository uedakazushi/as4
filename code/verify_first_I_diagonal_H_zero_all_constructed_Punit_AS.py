#!/usr/bin/env python3
"""All closed H0 constructed individualPunit AS, via eight positive norm charts.

600s whole/120s stages/2GiB; unchanged accepted100/40000bit coordinate
domain and separately declared scalar1600/250000bit formulas.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_H_zero_residual_geometry import run as geometry
from first_I_diagonal_H_zero_nil_parent_descent import run as parents
from first_I_diagonal_H_zero_remaining_raw_norms import run as chart
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_H_zero_all_constructed_individual_Punit_AS.json.gz'


def exact_base_and_descent_units():
    s,n,T,z=sp.symbols('s n T z');N=-(s*s+1)/(s+1);TT=s*(s+3)**2/(s+1)**2;H=T*T+(n*n-3*n-8)*T+(n-5)**2*(n+1);A=s*s+3*s+4;d=s*s+s-1
    assert not sp.cancel(H.subs({n:N,T:TT}));assert not sp.cancel(N+1+s*(s-1)/(s+1));assert not sp.cancel(N-3+A/(s+1));assert not sp.cancel(TT-4-(s-1)*A/(s+1)**2);assert not sp.cancel(TT*(N-3)**2/(TT+2*N-10)**2-s);assert not sp.expand(H.subs(T,10-2*n)+(n-5)*(n-3)**2)
    # The normalization inverse is everywhere defined on the allowed H0:
    # its failure would force n3 or n5,T0, both outside the domain.
    Z=sp.Matrix([d,-(s*s+4*s+1)/2,(8-21*s-18*s*s-5*s**3)/4]);domain=s*(s-1)*(s+1)*(s+3)*A;allowed=sp.Poly(domain*(s*s+1),s)
    t=z*(z*z+3)/(z*z+1);delta=t*t-4;perm=[2,3,0,1];off=[-delta,delta,1,-1];G=sp.Matrix([[(t-2)/(2*t)if i==j else off[i]/(2*t)if j==perm[i]else 0 for j in range(4)]for i in range(4)]);assert not sp.cancel(G.det()-(t-2)**2/(4*t*t));assert sp.cancel(t*t-4-(z*z-1)*(z**4+3*z*z+4)/(z*z+1)**2)==0
    u=sp.Matrix([0,1,0,0]);v=sp.Matrix([0,1,0,(s-1)*A/(2*(s+1)**2)]);e=sp.Matrix([1,0,(s-1)/(s+1),(s-1)/(s+1)]);f=sp.Matrix([1,0,-2*(s-1)/(s+1)**2,s*(s-1)*(s+3)/(2*(s+1)**2)]);parentdet=sp.factor(sp.Matrix.hstack(u,e,v,f).det());assert not sp.cancel(parentdet+(s-1)**2*(s+3)*A/(2*(s+1)**4))
    return {'H':str(H),'normalization_n_T':[str(N),str(TT)],'inverse_s':'T(n-3)^2/(T+2n-10)^2','inverse_denominator_failure_exact':'H(n,10-2n)=-(n-5)(n-3)^2;on the declared domain T!=0,n!=3,so the denominator is nonzero.','domain':str(domain),'nzero_bridge':'s2+1=0 iff n0','whole_plane_actual_descent_unit_support':'D3 determinant norm=z4(z2-1)^2(z4+3z2+4)^2/(z2+1)^4;second Hilbert90 scalar=-8z(z2+1)(z2+3)/((z-1)^2(z2-z+2)^2);primitive common scalar=1/(s(s+1)^6(s+3)^3).All zeros and poles belong to the declared domain complement.','second_GL4_determinant':str(sp.factor(G.det())),'nil_parent_complement_determinant':str(parentdet),'both_nakayama_signs':'Conjugate all Gaussian coefficients i->-i in every original identity;no new assumption on k.','source_h_and_h_inverse':'The actual J and actual t-sign generator changes used in the two descents identify both marker choices and both t signs.'}


def clean(value):
    if isinstance(value,dict):return{k:clean(v)for k,v in value.items()if k!='seconds'}
    if isinstance(value,list):return[clean(v)for v in value]
    return value


def check_actual_descent_units(geo):
    z,s=sp.symbols('z s');source=geo['previous']
    def dec(c,x):
        p=lambda q:sum(sp.Rational(a)*x**m[0]for m,a in q)
        return(p(c['real'])+sp.I*p(c['imag']))/p(c['den'])
    assert not sp.cancel(dec(source['previous']['plane_coordinate_determinant_norm'],z)-z**4*(z*z-1)**2*(z**4+3*z*z+4)**2/(z*z+1)**4)
    assert not sp.cancel(dec(source['second_Hilbert90_scalar'],z)+8*z*(z*z+1)*(z*z+3)/((z-1)**2*(z*z-z+2)**2))
    assert not sp.cancel(dec(source['s_tensor_primitive_common_scalar'],s)-1/(s*(s+1)**6*(s+3)**3))


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();base=exact_base_and_descent_units();stage();geo=geometry();check_actual_descent_units(geo);stage();par=parents()[-1];x=fmpq_poly([0,1]);allowed=x*(x-1)*(x+1)*(x+3)*(x*x+3*x+4)*(x*x+1);charts={};covers=[]
    selected={1:[(0,0),(2,0),(6,2),(7,0)],-1:[(0,1),(0,2),(2,0),(7,0)]}
    for sign,models in selected.items():
        ds=[];weights=[];g=fmpq_poly([])
        for model,cc in models:
            stage();report=chart(cc,sign,model);charts[f'model{model}_chart{cc}_sign{sign}']=report;q=fmpq_poly([fmpq(c)for c in report['D']]);ds.append(q);ng,a,b=g.xgcd(q);weights=[a*w for w in weights]+[b];g=ng
        assert g==allowed and sum((w*q for w,q in zip(weights,ds)),fmpq_poly([]))==allowed
        covers.append({'nil_sign':sign,'model_and_chart_pairs':[list(q)for q in models],'Ddegrees':[q.degree()for q in ds],'gcd':list(map(str,g.coeffs())),'positive_Bezout_weights':[list(map(str,q.coeffs()))for q in weights]})
    pins=['code/first_I_diagonal_H_zero_Pzero_point.py','code/first_I_diagonal_H_zero_descended_plane.py','code/first_I_diagonal_H_zero_entire_plane_square_descent.py','code/first_I_diagonal_H_zero_nil_parent_descent.py','code/first_I_diagonal_H_zero_residual_geometry.py','code/first_I_diagonal_H_zero_remaining_cubic_tensor.py','code/first_I_diagonal_H_zero_remaining_Koszul_witnesses.py','code/first_I_diagonal_H_zero_remaining_raw_norms.py','code/first_I_diagonal_L_zero_remaining_cubic_tensor.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py','code/exact_gaussian_multivariate_function.py','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_embedded_cover_and_h1_P_divisor.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_all_constructed_Pzero_target_exclusion.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex','research/proofs/FIRST_I_DIAGONAL_ALL_CONSTRUCTED_PZERO_TARGET_EXCLUSION.tex']
    for p in pins:assert(ROOT/p).is_file(),p
    out={'status':'ALL_CLOSED_H_ZERO_CONSTRUCTED_TARGET_AS_IFF_INDIVIDUAL_PUNIT_COMPLETE','base':'H0,n!=-1,3,t(T-4)!=0;all geometric points of the full constructed K12 cover,both scalar Nakayama signs','exact_base_and_actual_descent_units':base,'all_closed_original_conic_cover_and_reduced_section':geo,'actual_dual_nil_and_parent_descent':par,'eight_actual_rank_and_pairing_norm_charts':charts,'two_positive_Bezout_covers':covers,'AS_sufficiency_logic':'The four actual plane colons,two perfect pairings,and all-degree Frobenius/two-pencil Koszul-family lemmas apply to each individual Punit point.Each nil sign has a positive four-chart cover of the whole base outside n0,which is supplied by retained120/124.All original Pzero points are target-excluded by retained128.','retained_other_results':'Full graded-isomorphism formula and uniformAutGm/no nonidentityunipotents for constructed targetAS apply;h1 allclosed118 and n0 allclosed120/124 are kept dependencies.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes constructed H0 AS iffPunit;it is not original-candidate exhaustion on H0 or the full diagonal.','Other remaining-marker individualPunit loci,other forms,and global AS4 remain OPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS all closed H0 constructed AS iff Punit','seconds',time.monotonic()-start,flush=True);return clean(out)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'H0 all-closed constructed AS certificate mismatch'

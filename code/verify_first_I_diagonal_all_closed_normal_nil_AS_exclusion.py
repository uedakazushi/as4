#!/usr/bin/env python3
"""Whole diagonal original Punit targetAS: both nil pairings have rank2.

No threeL assumption. Whole2parameter positive reduction, all actual pole
factors, uniform T2 Ore/Hilbert37, and retained n0/n1 closure. Old bounds.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_general_normal_nil_J_descent import construct
from first_I_diagonal_general_normal_nil_J_Plinear_reduction import run as linear
from first_I_diagonal_general_normal_nil_four_phase_exclusion import run as positive
from first_I_diagonal_general_T2_Ore_Hilbert_exclusion import run as ore
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));source=construct();lin=linear();pos=positive();signal.alarm(120);assert source['threeL_not_assumed']and lin['threeL_not_assumed']and pos['threeL_not_assumed'];assert pos['P_squared_remainder_exact_zero'];assert source['native_products']+lin['native_products']<=1000000;K=ScalarField(*sp.symbols('n s'));C=K.context;nn,ss=C.gens();one=C.constant(1)
    def pol(a):return C.from_dict({tuple(m):fmpq(c)for m,c in a})
    def dec(c):return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
    def determinant(rows):
        d=len(rows);out=K.zero
        for pp in itertools.permutations(range(d)):
            v=K((-1)**sum(pp[i]>pp[j]for i in range(d)for j in range(i+1,d)))
            for i,j in enumerate(pp):v*=rows[i][j]
            out+=v
        return out
    normrows=[[dec(row[j])for j in source['normal_kernel_pivots']]for row in source['normal_nil_linear_rows']];d3=determinant(normrows);a3=dec(source['normal_kernel_selected_minor_up_to_sign']);assert d3==a3 or d3==-a3;Ls={i:{tuple(m):dec(c)for m,c in q}for i,q in zip(lin['all_Pf_divisible_by_P_indices'],lin['Pf_over_P_linear_forms'])};rows=[[Ls[i].get(tuple(int(k==j)for k in range(9)),K.zero)for j in lin['linear_kernel_pivot_columns']]for i in lin['selected_five_Pf_indices']];d5=determinant(rows);a5=dec(lin['linear_kernel_selected_minor_up_to_sign']);assert d5==a5 or d5==-a5
    D=one
    def add(q):
        nonlocal D
        assert q;D=D*(q//D.gcd(q));assert all(a<=24000 for a in D.degrees());assert len(D.to_dict())<=100000
        assert all(abs(int(a.numerator)).bit_length()<=40000 and int(a.denominator).bit_length()<=40000 for a in D.to_dict().values())
    def walk(v):
        if isinstance(v,dict):
            if set(v)=={'real','imag','den'}:add(pol(v['den']))
            else:
                for k,a in v.items():
                    if k not in['normal_kernel_pivot_scalars','linear_kernel_pivot_scalars']:walk(a)
        elif isinstance(v,list):
            for a in v:walk(a)
    def factors(p):return[(q/q.leading_coefficient(),int(e))for q,e in p.factor()[1]]
    def same_set(left,right):return{str(q)for q,e in left}=={str(q)for q in right}
    preallowed=[nn,nn-1,nn+1,ss,ss-2,ss+2];walk(source);walk(lin);add(fmpq_mpoly(source['original_J_phase_eigenbasis_det'].replace('**','^'),C));assert not a3.imag and not a5.imag;add(a3.real);add(a5.real);pre=factors(D);assert same_set(pre,preallowed);walk(pos['positive_Q2_transform']);walk(pos['positive_six_binomial_quadrics']);walk(pos['P_cubic_normal_form']);qopen=factors(D);assert all(any(q==a for a in preallowed)for q,e in qopen);pn=pos['P_cubic_normal_form'];assert len(pn)==1 and pn[0][0]==[0,0,0,3];pc=dec(pn[0][1]);assert not pc.imag;assert all(any(q==a for a in preallowed)for q,e in factors(pc.real)+factors(pc.den));walk(pos['quartic_positive_normalization_factor']);allf=factors(D);assert same_set(allf,preallowed+[ss*ss-2]);assert pos['quartic_Pf_index']==2
    poleaudit={'all_actual_selected3_and5_minor_products_verified_up_to_sign':True,'prelude_actual_denominator_and_minor_factors':[[str(q),e]for q,e in pre],'positive_quadric_domain_factors':[[str(q),e]for q,e in qopen],'complete_endpoint_pole_factors':[[str(q),e]for q,e in allf],'P_cubic_normal_form_numerator_factors':[[str(q),e]for q,e in factors(pc.real)],'P_cubic_normal_form_denominator_factors':[[str(q),e]for q,e in factors(pc.den)],'support_logic':'Every actual factor is explicitly one ofn,n-1,n+1,s,s-2,s+2,s2-2.Thus off n0/n±1 and s0/s±2,only T2 remains.This is explicit factor support,not multivariable gcd1=>unitideal.','audit_scalar_max_degrees':K.max_degrees,'audit_scalar_products':K.multiplications};print('PASS whole2parameter actual poles and P2 identity','seconds',time.monotonic()-start,flush=True);signal.alarm(0);o=ore();signal.alarm(120);assert o['constant_base_Hilbert_dimensions']==[1,3,6,10,17]and o['Ore_Hilbert_dimensions_through4']==[1,4,10,20,37];assert o['sigma_and_inverse_preserve_original_base_relations_exact']and o['delta_sigma_derivation_check_all30_native_components_exact_zero']and o['actual_six_relations_times_Ore_quadratic_projection_all60_components_exact_zero'];assert[o['constant_base_positive_border_proofs'][j]['norm_operator_dimension']for j in range(3)]==[12,32,52];assert all(q['all_original_source_times_projection_zero_in_all4_QQ_components']for q in o['constant_base_positive_border_proofs']);h=sp.Symbol('n');A=Field(h);F=NativeQuadraticFunctionField(A,2)
    def p1(a):
        d={m[0]:fmpq(c)for m,c in a};return fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)])
    def dec1(c):
        f=lambda a:A.context.from_dict({tuple(m):fmpq(v)for m,v in a});return A(GaussianMultivariateFraction(A.native,f(c['real']),f(c['imag']),f(c['den'])))
    U=fmpq_poly([1])
    def walk1(v):
        nonlocal U
        if isinstance(v,dict):
            if set(v)=={'real','imag','den'}:
                q=p1(v['den']);assert q;U=U*(q//U.gcd(q))
            else:
                for a in v.values():walk1(a)
        elif isinstance(v,list):
            for a in v:walk1(a)
    walk1(o);uf=U.factor()[1];assert uf and all(q.degree()==1 and q[0]==0 for q,e in uf);Pdata=o['fresh_actual_Ore_family']['actual_P'];P=NativeQuadraticFraction(F,dec1(Pdata[0]),dec1(Pdata[1]));N=P.norm().norm();assert N and not N.imag;np,dp=p1([[list(m),str(a)]for m,a in N.real.to_dict().items()]),p1([[list(m),str(a)]for m,a in N.den.to_dict().items()]);nf=np.factor()[1];df=dp.factor()[1];assert{str(q/q.leading_coefficient())for q,e in nf}=={'x + (-1)','x + 1'};assert all(q.degree()==1 and q[0]==0 for q,e in df);familyaudit={'all_actual_family_Ore_endpoint_pole_factors':[[list(map(str,q.coeffs())),int(e)]for q,e in uf],'actual_P_Gaussian_quadratic_norm':encode(N),'P_norm_numerator_factors':[[list(map(str,q.coeffs())),int(e)]for q,e in nf],'P_norm_denominator_factors':[[list(map(str,q.coeffs())),int(e)]for q,e in df],'closed_scope':'Every closed n outside0,+/-1 has regular actual six-relations and Ore formulas,and actualPunit. Source-to-Ore60 component identities specialize;bothsixrelationplanes have rank6,so they are equal. Thus every such closed candidate is the actual gradedOre extension and has A4=37.','no_generic_to_closed_pivot_gap':'No intermediate row pivot is used as a closure assumption. Target Ore presentation has moniccross3+constant independentbase3,source has rank6 byactualPunit.'}
    nz='certificates/first_I_diagonal_n_zero_T2_original_14_candidates_12_target_AS.json.gz';n1='certificates/first_I_diagonal_LM_N1_all_closed_original_normal_nil_target_AS_exclusion.json.gz';cs='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz';old=archive(n1)
    for p,sha in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    assert old['status']=='ALL_CLOSED_ORIGINAL_L_M_N1_MAINPUNIT_TARGET_AS_HAS_BOTH_NIL_PAIRINGS_NONZERO_AND_NO_NORMAL_NIL_WITHOUT_THREEL_ASSUMPTION';pins=['code/first_I_diagonal_general_normal_nil_J_descent.py','code/first_I_diagonal_general_normal_nil_J_Plinear_reduction.py','code/first_I_diagonal_general_normal_nil_four_phase_exclusion.py','code/first_I_diagonal_general_T2_normal_Ore_family.py','code/first_I_diagonal_general_T2_Ore_Hilbert_exclusion.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_primitive_tower_rows.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json',nz,n1,cs,'research/proofs/FIRST_I_DIAGONAL_LM_N1_ALL_CLOSED_NORMAL_NIL_AS_EXCLUSION.tex','research/proofs/FIRST_I_DIAGONAL_N_ZERO_T2_EXHAUSTION_AND_ALL_CLOSED_TARGET_AS.tex','research/proofs/FIRST_I_DIAGONAL_ALL_CONSTRUCTED_PUNIT_AS.tex'];out={'status':'ENTIRE_DIAGONAL_ORIGINAL_MAINPUNIT_TARGET_AS_BOTH_NIL_PAIRINGS_RANK2_NO_NORMAL_NIL_COMPLETE','base':'Allclosed n!=-1,3,t(t2-4)!=0,bothscalarNakayamasigns,alloriginalmainPunit targetAS;no threeL assumption.','fresh_whole_two_parameter_original_J_descent':source,'fresh_Pf_linear_five_consequences':lin,'fresh_four_phase_positive_P_squared_identity':pos,'whole_two_parameter_actual_pole_audit':poleaudit,'fresh_uniform_T2_Ore_and_Hilbert_exclusion':o,'uniform_T2_actual_closed_family_audit':familyaudit,'closed_cover':'Off n0/n±1 and T2,the positiveP2identity excludes all original Bv0Punitcandidates.AtT2,the unique normalnilpointpernilchoice is the actual Ore family and has A4=37.For n1 the retained allclosed original normalnil theorem applies;forn0 alltargetASareconstructed and their pairings are nonzero.n=-1,3 andt0/t2=4 are outside the stated source domain.','intrinsic_radical_plane':'For every such original targetAS,each Bv is nonzero alternating withv in its radical,so its rankis2 andkernelis an intrinsic2plane containingv. Neither nil is normal.','limits':['This completes only the original Bv0/normalnil AS exclusion on the whole diagonal firstI mainPunit domain.','Nil multiplication ranks2/3,quantum-parent recognition,originalthreeL necessity andfullcandidateexhaustion remainOPEN.','UnconstructedPzero,offdiagonal,otherforms,semisimple gluing andcompleteAS4remainOPEN.','No domain/noetherian/PBW assumption or lowdegreeHilbert sufficiency claim.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-start<600;signal.alarm(0);print('PASS entire original diagonal allclosed normalnil targetAS exclusion','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'whole diagonal normalnil AS exclusion certificate mismatch'

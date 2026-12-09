#!/usr/bin/env python3
"""Allclosed original L/M/n1 target-AS exclusion of the Bv=0 branch.

No threeL assumption. Exact J descent, Pf=P*linear, positive four-phase
identities, and the isolated T2 points' exact Hilbert4=37. All old bounds.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_normal_nil_J_descent import construct as descend
from first_I_diagonal_n_one_normal_nil_J_descent import construct as descend_n1
from first_I_diagonal_normal_nil_J_Plinear_reduction import run as linear
from first_I_diagonal_normal_nil_J_four_phase_exclusion import run as positive
from first_I_diagonal_LM_normal_nil_positive_exclusion import S,decode
from first_I_diagonal_M_T2_normal_exact_Hilbert_border import run_one as border_M
from first_I_diagonal_N1_T2_normal_exact_Hilbert_border import run_one as border_n1
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_LM_N1_all_closed_original_normal_nil_target_AS_exclusion.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));ss=sp.Symbol('s');x=fmpq_poly([0,1]);base=x*(x*x-4);records=[]
    def poly(data):
        d={m[0]:fmpq(a)for m,a in data};return fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)])
    def determinant(rows):
        d=len(rows);out=S()
        for pp in itertools.permutations(range(d)):
            v=S((-1)**sum(pp[i]>pp[j]for i in range(d)for j in range(i+1,d)))
            for i,j in enumerate(pp):v*=rows[i][j]
            out+=v
        return out
    for component in['L','M','N1']:
        source=descend(component)if component!='N1'else descend_n1();lin=linear(component);pos=positive(component);signal.alarm(120);assert source['threeL_not_assumed']and lin['threeL_not_assumed']and pos['threeL_not_assumed'];assert pos['P_squared_remainder_exact_zero'];assert source['native_products']+lin['native_products']<1000000
        rr=[[decode(row[j])for j in source['normal_kernel_pivots']]for row in source['normal_nil_linear_rows']];dn=determinant(rr);nn=decode(source['normal_kernel_selected_minor_up_to_sign']);assert dn==nn or dn==-nn
        dl={i:{tuple(m):decode(c)for m,c in q}for i,q in zip(lin['all_Pf_divisible_by_P_indices'],lin['Pf_over_P_linear_forms'])};rows=[[dl[i].get(tuple(int(k==j)for k in range(9)),S())for j in lin['linear_kernel_pivot_columns']]for i in lin['selected_five_Pf_indices']];dg=determinant(rows);ng=decode(lin['linear_kernel_selected_minor_up_to_sign']);assert dg==ng or dg==-ng
        D=base
        def add(q):
            nonlocal D
            assert q;q=q//q.gcd(q.derivative());q/=q.leading_coefficient();D=D*(q//D.gcd(q));D/=D.leading_coefficient();assert D.degree()<=24000
            assert all(abs(int(a.numerator)).bit_length()<=40000 and int(a.denominator).bit_length()<=40000 for a in D.coeffs())
        def walk(v):
            if isinstance(v,dict):
                if set(v)=={'real','imag','den'}:add(poly(v['den']))
                elif set(v)=={'num','den'}:add(fmpq_poly([fmpq(a)for a in v['den']]))
                else:
                    for k,a in v.items():
                        if k not in['normal_kernel_pivot_scalars','linear_kernel_pivot_scalars']:walk(a)
            elif isinstance(v,list):
                for a in v:walk(a)
        walk(source);walk(lin);Sd=sp.Poly(sp.sympify(source['original_J_phase_eigenbasis_det']),ss);add(fmpq_poly([fmpq(str(a))for a in reversed(Sd.all_coeffs())]))
        for q in[nn,dg]:add(fmpq_poly([fmpq(int(a))for a in q.x.num.coeffs()]));add(fmpq_poly([fmpq(int(a))for a in q.x.den.coeffs()]))
        pre=D;walk(pos['positive_Q2_transform']);walk(pos['positive_six_binomial_quadrics']);walk(pos['P_cubic_normal_form']);quad_open=D
        if component in['M','N1']:
            assert pre.gcd(x*x-2).degree()==0 and quad_open.gcd(x*x-2).degree()==0;c=pos['P_cubic_normal_form'][0][1];assert fmpq_poly([fmpq(a)for a in c['num']]).gcd(x*x-2).degree()==0;assert all(any(tuple(m)==tuple(int(k==j)+int(k==3)for k in range(4))for m,c in q)for j in range(3)for q in [next(q for q in pos['positive_six_binomial_quadrics']if any(tuple(m)==tuple(int(k==j)+int(k==3)for k in range(4))for m,c in q))])
        walk(pos['quartic_positive_normalization_factor']);expected=base*(x*x-2)*(x*x-1 if component=='L'else x+1 if component=='M'else fmpq_poly([1]));expected/=expected.leading_coefficient();assert D==expected,('actual closed pole support differs',component,D,expected);assert D(3)
        rec={'component':component,'fresh_whole_original_tensor_J_descent':source,'fresh_Pf_linear_positive_reduction':lin,'fresh_four_phase_positive_exclusion':pos,'actual_selected3_and5_minor_identities_up_to_sign_exact':True,'full_actual_endpoint_domain_polynomial':list(map(str,D.coeffs())),'prelude_and_Q_positive_domain_at_T2':{'prelude_D':list(map(str,pre.coeffs())),'Q_D':list(map(str,quad_open.coeffs())),'both_coprime_to_T2':component in['M','N1']},'closed_open':'s(s2-4)(s2-1)(s2-2)!=0'if component=='L'else's(s2-4)(s+1)(s2-2)!=0'if component=='M'else's(s2-4)(s2-2)!=0','source_kernel_domain_reason':'Final kernel basis has free identity rows and annihilates every original linear row;the ACTUAL selected3/5 minor is a unit.All final source/positive formula poles are included.Intermediate Gaussian pivot zeros impose no extra condition.','native_products_total_this_model':source['native_products']+lin['native_products']};records.append(rec);signal.alarm(0);print('PASS original threeLfree normalnil exact closed open',component,'degree',D.degree(),'seconds',time.monotonic()-start,flush=True)
    points=[]
    for component,border in[('M',border_M),('N1',border_n1)]:
        b=border(1,start);p=json.loads((ROOT/f'work/first_I_diagonal_{component}_T2_normal_candidate.json').read_text());assert [d['dimension']for d in b['degree_reports']]==[10,20,37];assert b['status']=='EXACT_HILBERT_MISMATCH_EXCLUDES_TARGET';assert all(d['all_original_QQ_component_products_zero']for d in b['positive_all_original_source_projection_proofs']);assert p['all_original15Q_and495Pf_exact_zero']and p['actual_GL4_and_symmetric_anti_frame_C_congruence_exact'];assert p['actual_A3_dimension']==20 and p['nil_left_and_right_ranks']==[3,3];assert p['two_nil_choices_distinct_projective_tensors'];assert not p['threeL_values'][0]and p['threeL_values'][1]and not p['threeL_values'][2];assert b['positive_all_original_source_projection_proofs'][-1]['norm_operator_dimension']==172;points.append({'component':component,'fresh_exact_original_extra_necessary_point':p,'fresh_exact_noncommutative_border':b,'closed_exhaustion':'At s2=2 all prelude/Q denominators are units;NF(P)=nonzero*c*x3^3.Thus Punit forces x3unit,and three of the six positive quadrics force unique x0,x1,x2 afterx3=1.The two rootchoices give exactly two distinct J-related original necessary tensors per scalarNakayama sign.They have A4=37 and are targetexcluded.','all_embeddings':'QQ(zeta8),minpoly z4+1,contains s=sqrt2,i,xi=i*s and all four scalar embeddings.The opposite nil choice is the actual J generator isomorphism.'})
    # The actual degree-one sign change, not a Zhang twist, maps Mminus to Mplus.
    nn,tt=sp.symbols('n t');U=[{(0,1):sp.Rational(1,2),(1,0):sp.Rational(1,2)},{(0,3):sp.Rational(1,2),(3,0):sp.Rational(1,2)},{(1,3):sp.Rational(1,2),(3,1):sp.Rational(1,2),(0,0):-1},{(2,3):sp.Rational(1,2),(3,2):sp.Rational(1,2)},{(3,3):1,(0,2):-sp.Rational(1,2),(2,0):-sp.Rational(1,2)},{(1,1):1,(2,2):1,(0,0):nn,(0,2):nn/2,(2,0):nn/2,(1,2):tt/2,(2,1):tt/2}];sign=[1,-1,1,-1];cols=[-1,-1,1,-1,1,1];assert all(sp.expand(sign[a]*sign[b]*sp.sympify(q.get((a,b),0))-cols[j]*sp.sympify(q.get((a,b),0)).subs(tt,-tt))==0 for j,q in enumerate(U)for a,b in itertools.product(range(4),repeat=2))
    nzero='certificates/first_I_diagonal_n_zero_T2_original_14_candidates_12_target_AS.json.gz';constructed='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz';old=archive(nzero);cs=archive(constructed);assert old and cs['status']=='ALL_ALLOWED_CLOSED_DIAGONAL_CONSTRUCTED_TARGET_AS_IFF_INDIVIDUAL_PUNIT_COMPLETE';pins=['code/first_I_diagonal_normal_nil_J_descent.py','code/first_I_diagonal_n_one_normal_nil_J_descent.py','code/first_I_diagonal_normal_nil_J_Plinear_reduction.py','code/first_I_diagonal_normal_nil_J_four_phase_exclusion.py','code/first_I_diagonal_M_T2_normal_candidate.py','code/first_I_diagonal_N1_T2_normal_candidate.py','code/first_I_diagonal_M_T2_normal_exact_Hilbert_border.py','code/first_I_diagonal_N1_T2_normal_exact_Hilbert_border.py','code/first_I_diagonal_n_zero_T2_new_tensor.py','code/first_I_diagonal_LM_normal_nil_positive_exclusion.py','code/first_I_univariate_fraction.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json',nzero,constructed,'research/proofs/FIRST_I_DIAGONAL_N_ZERO_T2_EXHAUSTION_AND_ALL_CLOSED_TARGET_AS.tex','research/proofs/FIRST_I_DIAGONAL_ALL_CONSTRUCTED_PUNIT_AS.tex','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_FIFTEEN_NECESSARY_QUADRICS.tex']
    out={'status':'ALL_CLOSED_ORIGINAL_L_M_N1_MAINPUNIT_TARGET_AS_HAS_BOTH_NIL_PAIRINGS_NONZERO_AND_NO_NORMAL_NIL_WITHOUT_THREEL_ASSUMPTION','base':'n!=-1,3;t(t2-4)!=0;L=n+1-t2=0 orM=(n-1)^2-t2=0 or n=1;both scalarNakayama signs.','threeL_not_assumed_anywhere':True,'three_exact_closed_open_models':records,'two_exact_T2_source_exhaustions_and_Hilbert_exclusions':points,'closed_cover':'L outsideT1/T2 handled by its model,T1 is n0 andT2 is n1.Mplus outside n0/T2 handled by its model,T2 by M isolated point and n0 by the retained originaltargetAS theorem.Mminus is transported by diag(1,-1,1,-1).The whole n1line is covered by its model and isolatedT2 point.','nzero_bridge':'The retained allclosed original n0 targetAS classification forces every targetAS to lie on constructedK12. The allclosed constructed perfect pairings give Bv!=0 at both nils. This bridge is an AS assertion,not an assertion that every n0 necessary tensor is constructed.','actual_M_sign_generator_map_U96_coefficients_exact':True,'normal_nil_logic':'Normal squarezero v has vx=yv,so vxv=0,henceBv0.The excluded stronger Bv0 branch implies neither nil is normal.','scope_note':'At M/T2 and n1/T2 exactly two nonconstructed original necessary points per scalar sign have L0=L2=0,L1!=0,A2/A3/A4=10/20/37. Thus no all-necessary threeL claim is made.The earlier allclosed AS-threeL theorem on n1 remains consistent.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes the normalnil/Bv0 AS exclusion on the stated union,not full original candidate exhaustion.','The non-normal nil strata,original threeL necessity on L/M,unconstructedPzero,otherforms and completeAS4 remainOPEN.','No domain/noetherian/PBW or lowdegreeHilbert-sufficiency assumption.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS allclosed original L/M/n1 normalnil targetAS exclusion','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'allclosed original normalnil AS exclusion certificate mismatch'

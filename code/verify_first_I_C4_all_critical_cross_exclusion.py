#!/usr/bin/env python3
"""All14 C4/reciprocal-critical cells plus reflection,new positive frame.
Whole600/native120/input32,40,512/output1240,20000/direct24000,40000.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context
from first_I_E_positive_specific_frame_field import replay_field
from first_I_C4_specific_positive_frame_gate import gate
from verify_first_I_E_kernel_weight_cross_exclusion import reciprocal
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_C4_all_critical_cross_all_closed.json.gz'


def compute():
    started=time.monotonic();scratch=ROOT/'work/first_I_C4_all_critical_cross_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second C4 critical cross stage')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-started))))
    alarm();progress={'status':'C4_ALL_CRITICAL_CROSS_WIP','records':[]}
    try:
        C=Context(scratch);allg=[]
        for j in range(14):
            elimination=build(27,j);alarm();H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']]
            majors=[fmpz_poly(r['field_polynomial'])for r in elimination['factors']if r['degree']>1];assert len(majors)==1;g=majors[0]
            assert all(fmpz_poly(r['field_polynomial'])in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]for r in elimination['factors']if r['degree']==1)
            field=replay_field(H,R,g,scratch/f'critical{j}',C,started+600,gate);assert field['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS',field
            progress['records'].append({'critical_index':j,'elimination':elimination,'actual_field':field});allg.extend([g,reciprocal(g)])
            (scratch/'progress.json').write_text(json.dumps(progress,indent=2)+'\n');print('C4_CRITICAL_CROSS_ALL_CLOSED',j,'degree',g.degree(),'seconds',time.monotonic()-started,flush=True)
        selfcert=archive('certificates/first_I_C4_self_reciprocal_all_closed.json.gz');selfg=fmpz_poly(selfcert['reciprocal_reduction']['original_field_polynomial']);allg.append(selfg)
        for i,g in enumerate(allg):
            for h in allg[:i]:assert g.gcd(h).degree()==0,'distinct coefficient census requires disjoint k supports'
        assert sum(g.degree()for g in allg)==4324
        fresh=C.finish();atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=atlas['finite_residual_factored_polynomial'];remaining=fs[:14];prod=PC.constant(1)
        for f in remaining:prod*=fmpz_mpoly(f,PC)
        assert tuple(map(int,prod.degrees()))==(78,49)
        # Exact coprimality to reflected remaining product gives finite Bezout.
        rho=PC.constant(1)
        for f in remaining:rho*=fmpz_mpoly(next(r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']if r['polynomial']==f),PC)
        assert prod.gcd(rho).degrees()==(0,0)
        pins=['code/first_I_E_positive_specific_frame_field.py','code/first_I_C4_specific_positive_frame_gate.py','code/first_I_E_regular_field.py','code/first_I_sylvester_cofactors.cpp','code/first_I_E_pair_intersection.py','certificates/first_I_C4_selected_positive_quartic_pair.json.gz','certificates/first_I_C4_self_reciprocal_all_closed.json.gz','certificates/first_I_E_all_mixed_support.json.gz','certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz']
        for q in pins:assert(ROOT/q).exists(),q
        result={'status':'ALL_C4_CRITICAL_SUPPORT_REMOVED_BY28_CROSS_CELLS_AND_SELF618', 'records':progress['records'],'all29_k_polynomials_pairwise_coprime':True,'total_distinct_C4_related_pairs':4324,
            'fresh_original_source_and_coordinates_G6':fresh,'remaining_critical_indices':list(range(14)),'remaining_critical_bidegree':[78,49],'remaining_critical_product':str(prod),'remaining_reflected_product':str(rho),'remaining_products_coprime':True,'bezout_upper_bound':7644,'revision68_four_points_excluded':True,'remaining_AS_coefficient_upper_bound':7640,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'proof_logic':['All14 C4 versus reflected-other-critical cells have complete resultants,unique tau by unit integer cofactors and original two-equation all-row identities. Only k0,+/-1 fibers are removed byS21.','The new positive S(17,5) frame replaces the identically vanishing oldC4 determinant. Its regular433 columns transport only the accepted genericPf residual. All original source units,rank15/117,local cubic9/9/16 and fresh65 identities/G6 hold on every field.','Actual generator reflection covers the reverse14 cells. Together with the separately verified618 self-cell and all390 mixed cells,this removes C4 from both critical supports.','The remaining14-factor product has bidegree78,49 and no common component with its reciprocal. Bezout gives7644 points; the already excluded four Q2/reciprocalL8 points lie on this support and give7640.'],
            'limits':['Other critical points,other charts,AS sufficiency,all isomorphisms and fullAS4 remain open.','No unproved full-plane sharpQ4 rank upper bound is used.']}
        signal.alarm(0);assert time.monotonic()-started<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-started,flush=True);return result
    except BaseException as e:
        signal.alarm(0);progress.update(status='BOUNDED_C4_CRITICAL_CROSS_STOP',error=str(e),seconds=time.monotonic()-started);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'C4 critical cross fixed replay mismatch'

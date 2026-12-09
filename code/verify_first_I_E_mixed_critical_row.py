#!/usr/bin/env python3
"""Fresh one-post-factor versus all15 critical factors;whole600seconds.

Ordinary cubic,Pf necessary-point,and linear-subresultant recipes remain
separate. Small fibres use exact original tau-gcds and explicit fixed proofs.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_E_C95_regular_field import replay_field_C95
from first_I_E_linear_subresultant_field import formula_controls,replay_linear_subresultant_field
from first_I_E_weight_self_regular import small_fibre
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive


def compute(row):
    assert row in range(14,27);start=time.monotonic();scratch=ROOT/f'work/first_I_E_mixed_row{row}_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second mixed critical row')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);source=f'research_inputs/first_I_E_mixed_row{row}_discovery.json.gz';saved=archive(source)
    assert saved['status']=='BOUNDED_MIXED_CRITICAL_ROW_DISCOVERY'
    for p,d in saved['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    critical=list(range(14))+[27];assert [r['pair']for r in saved['records']]==[[row,j]for j in critical]
    C=Context(scratch);records=[];small_proofs=[]
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=support['finite_residual_factored_polynomial']
    for record in saved['records']:
        column=record['pair'][1];elimination=build(row,column);assert elimination==record['elimination'];signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
        H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];out={'pair':[row,column],'elimination':elimination,'major_fields':[],'small_fibres':[],'S21_linear_fibres':[]}
        for a in elimination['factors']:
            g=fmpz_poly(a['field_polynomial']);linear_gate=None
            if g.degree()==1:
                for text in C.S21:
                    p=fmpz_mpoly(text,PC)
                    if p.degrees()[1]>0:continue
                    h=fmpz_poly([int(p.to_dict().get((i,0),0))for i in range(int(p.degrees()[0])+1)])
                    if h.gcd(g).degree()>0:linear_gate=text;break
            if linear_gate:
                out['S21_linear_fibres'].append({'polynomial':a['field_polynomial'],'actual_S21_unit':linear_gate});continue
            if g.degree()<=2:
                q=small_fibre(H,R,g);assert q in record['small_fibres']
                if q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE':assert q['monic_common_tau_polynomial']==[['1']];proof=None
                elif list(map(int,g.coeffs()))==[1,0,1]and q['monic_common_tau_polynomial']==[['2'],['1']]:
                    proof='certificates/first_I_E_minus2_collision.json.gz';r=archive(proof);assert r['field_polynomial']==[1,0,1]and r['tau']==-2
                elif list(map(int,g.coeffs()))==[2,-19,15]and q['monic_common_tau_polynomial']==[['-68/9','10/3'],['1']]:
                    proof='certificates/first_I_E_B3_critical2_small_field.json.gz';r=archive(proof);assert r['field_polynomial']==[2,-19,15]and r['tau_numerator']==[68,-30]and r['tau_denominator']==[9]
                else:raise AssertionError(('unresolved actual small fibre',row,column,q))
                if proof:
                    assert r['fresh_source_sha256']==C.spec['fresh_source_sha256'];small_proofs.append(proof)
                    q=dict(q,accepted_exact_small_field_proof=proof,small_proof_sha256=hashlib.sha256((ROOT/proof).read_bytes()).hexdigest())
                out['small_fibres'].append(q);continue
            r=next(r for r in record['fields']if r['field_polynomial']==a['field_polynomial']);folder=scratch/f'cell{column}_field{g.degree()}'
            if r['status']=='ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS':
                q=replay_field(H,R,g,folder,C,start+600);assert q==r
            elif r['status']=='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS':
                q=replay_field_C95(H,R,g,folder,C,start+600);assert q==r
            else:
                assert row==22 and column==27 and g.degree()==663 and r['status']=='UNRESOLVED_NATIVE32_SOURCE_DIMENSION_GATE'
                controls=formula_controls();special=archive('certificates/first_I_E_22_27_linear_subresultant.json.gz');assert controls==special['independent_formula_controls']
                q=replay_linear_subresultant_field(H,R,g,folder,C,start+600);assert q==special['actual_field']
            assert q['status']in['ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS','ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS','ALL_EMBEDDINGS_LINEAR_SUBRESULTANT_INTRINSIC_CUBIC_NON_AS']
            out['major_fields'].append(q);print('PASS_MIXED_CRITICAL_FIELD',row,column,g.degree(),q['status'],'seconds',time.monotonic()-start,flush=True)
        assert len(out['major_fields'])==len(record['fields'])and len(out['small_fibres'])==len(record['small_fibres']);records.append(out)
    fresh=C.finish();pins=[source,'certificates/first_I_global_AS_coefficient_support.json.gz','code/first_I_E_mixed_critical_batch.py','code/first_I_E_regular_field.py',
      'code/first_I_E_C95_regular_field.py','code/first_I_E_weight_self_regular.py','code/first_I_second_root_pf_point.py']+sorted(set(small_proofs))
    if row==22:pins+=['certificates/first_I_E_22_27_linear_subresultant.json.gz','code/first_I_E_linear_subresultant_field.py']
    result={'status':'ALL_FIFTEEN_MIXED_ROW_CELLS_AND_THEIR_FIFTEEN_REFLECTIONS_NON_AS','post_factor_index':row,'post_factor':fs[row],
      'critical_factor_indices':critical,'fifteen_fresh_original_cell_replays':records,'fresh_original_source_and_G6_identities':fresh,
      'accepted_exact_small_field_proofs':sorted(set(small_proofs)),'all_actual_fibres_covered':True,
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['Each original resultant is fully factored. Actual S21 unit linear fibres are removed by exact divisibility. Every major field has unique tau from integer determinants and both original polynomial equations checked on every cleared coefficient.',
        'Every major fibre has the actual original A0/source gates and either three intrinsic cubic bounds,or first/third cubic with a second-root positive necessary point and actual nonzero original Pfaffian. The sole native33-source case uses the proved31-shifted-row linear-subresultant recipe with native32 unchanged.',
        'Every small resultant factor has a fresh exact original tau-polynomial gcd. Empty fibres have gcd1;actual fibres are bound to explicit independently replayed number-field affine flag/actual Q/P/Pf proofs,whose exact source hash agrees.',
        'Original positive relations,all projective ratios,actual coordinates and fixedG6 exclude the remaining marker-zero part. Actual generator reflection supplies all opposite ordered cells. No distinctness or new coefficient census is assumed.'],
      'limits':['One complete mixed row only;the other rows and critical/critical support require their own proofs. FullAS4 remains open.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'row',row,'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('row',type=int);ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute(a.row);cert=f'certificates/first_I_E_mixed_row{a.row}.json.gz'
    if a.generate:write_new_archive(ROOT/cert,r)
    else:assert r==archive(cert),'mixed critical row fixed replay mismatch'

"""One assumed additional linear form forces the other two, generically.

Every matrix is rebuilt from the original sources. The three small exceptional
membership certificates are checked on every polynomial row over QQ[k,tau].
No necessity of the assumed form for all original candidates is asserted.
"""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly


def verify_single_flag(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True)
    started=time.monotonic();work=scratch/'work';work.mkdir()
    for name in ['code','research_inputs','certificates','research']:
        (scratch/name).symlink_to(root/name,target_is_directory=True)
    for item in inp['archive_sources']:
        p=root/item['archive'];payload=gzip.decompress(p.read_bytes())if item['gzip']else p.read_bytes()
        assert hashlib.sha256(payload).hexdigest()==item['uncompressed_sha256']
        (work/item['scratch_name']).write_bytes(payload)
    parent=json.load(open(root/inp['parent_input']))
    assumptions=json.load(open(work/'5900_conditional_parameter_module.json'))['targets']
    assert inp['assumed_A0']==parent['additional_linear_forms'][0]==assumptions[0]
    expected=json.load(open(work/'5954_one_flag_eight_Q_model.json'));expected={k:v for k,v in expected.items()if k!='seconds'}
    stages=[]
    for name in inp['replay_stages']:
        with(work/(name+'.log')).open('w')as log:
            process=subprocess.Popen([sys.executable,str(work/name)],cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            assert process.stdout is not None
            for line in process.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
            assert process.wait()==0,('FRESH_SINGLE_FLAG_STAGE_FAILED',name)
        stages.append({'source':name,'elapsed':time.monotonic()-started})
    actual=json.load(open(work/'5954_one_flag_eight_Q_model.json'))
    assert {k:v for k,v in actual.items()if k!='seconds'}==expected
    pc=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(8))+('k','tau'));U=list(pc.gens()[:8]);k,tau=pc.gens()[8:]
    for row,text in zip(inp['displayed_normalized_eight_coefficients'],actual['remaining_linears']):
        assert sum((fmpq_mpoly(c,pc)*v for c,v in zip(row,U)),pc.constant(0))==fmpq_mpoly(text,pc)
    generic=json.load(open(work/'5967_eight_ratio_kernel_and_binary_gcd.json'))
    assert len(generic['pivots'])==6 and len(generic['free'])==2
    cc=fmpq_mpoly_ctx.get(('k','tau','u'));kk,tt,uu=cc.gens()
    assert all(not fmpq_mpoly(text,cc)for row in generic['kernel_polynomial_columns']for text in row[:2])
    boundary=json.load(open(work/'5968_eight_ratio_exception_factors.json'))
    expected_factors=[(kk+1)*uu-1,(kk**3-kk**2*tt+3*kk**2-kk*tt-kk-3)*uu-kk**2+3*kk*tt+1,kk*((kk+1)*tt-8*kk-4)*uu+8*kk-2]
    fs=[f for f in boundary['factors']if f['u_degree']]
    assert len(fs)==3 and [f['multiplicity']for f in fs]==[1,1,2]
    for row,poly in zip(fs,expected_factors):
        p=fmpq_mpoly(row['factor'],cc);assert p/p.leading_coefficient()==poly/poly.leading_coefficient()
    roots=[];rc=fmpq_mpoly_ctx.get(('k','tau'))
    for p in expected_factors:
        aa=rc.from_dict({ex[:2]:co for ex,co in p.to_dict().items()if ex[2]==1})
        bb=rc.from_dict({ex[:2]:co for ex,co in p.to_dict().items()if ex[2]==0});assert aa;roots.append((aa,bb))
    assert all(roots[i][0]*roots[j][1]!=roots[j][0]*roots[i][1]for i in range(3)for j in range(i))
    assert boundary['u_infinity_rank']==6 and boundary['infinity_m0_forced_zero']and boundary['infinity_m1_forced_zero']
    replay=json.load(open(work/'5974_replay_eight_exception_literals.json'))
    assert replay['status']=='PASS_FRESH_ORIGINAL_THREE_EXCEPTION_P_M1_IDENTITIES_FROM_PINNED_LITERALS'
    assert [r['pencil_rank']for r in replay['records']]==[5,5,4]
    assert [r['all_degree4_rows_checked']for r in replay['records']]==[15,15,35]
    assert [r['source_count']for r in replay['records']]==[14,14,30]
    assert all(r['all_parameter_coefficients_checked']for r in replay['records'])
    return {'status':'PASS_GENERIC_DOUBLE_SINGLE_ADDITIONAL_A0_FOUR_POINT_SET_NON_AS',
            'scope':inp['scope'],'only_A0_assumed':True,
            'A0_necessity_for_all_original_candidates_proved':False,
            'fresh_original_N_C_Q_P_and_one_flag_eight_space':True,
            'five_Q_relations_and_six_by_eight_ratio_pencil_checked':True,
            'generic_kernel_m0_m1_coordinates_identically_zero':True,
            'all_maximal_minor_common_factors':fs,
            'three_rational_ratio_values_distinct_over_generic_base':True,
            'infinity_rank_six_forces_m0_m1_zero':True,
            'all_three_exception_P_m1_identities_all_parameter_coefficients_checked':True,
            'exception_rows':[15,15,35],'exception_source_counts':[14,14,30],
            'remaining_A1_A2_pointwise_necessary_from_A0':True,
            'conditional_candidate_point_set_exactly_four_all_non_AS_by769':True,
            'reduced_candidate_scheme_asserted':False,
            'all_closed_coefficient_theorem':False,
            'full_original_double_candidate_exhaustion':False,
            'external_CAS_or_FireFly_used':False,'stages':stages,
            'independent_audit':'pending','novelty':'unsearched',
            'full_AS4_complete':False,'seconds':time.monotonic()-started}

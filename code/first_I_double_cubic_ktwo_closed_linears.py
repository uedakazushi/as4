"""Closed tau coverage of the original construction L rows at kappa=2.

The positive proof uses exact integer identities on every word row. The source
subset and its listed minor are fixed data; no finite-field rank upper bound is
used. At the three known exceptional tau values the conclusion for AS objects
uses the separately proved exclusions, not an extension to every rank-six point.
"""
from pathlib import Path
import gzip,hashlib,json,shutil,struct,subprocess,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_double_cubic_generic_necessity import flint_flags,verify_generic_double_necessity


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def extract_actual_frame(source,destination,selection):
    raw=Path(source).read_bytes();magic,zero,ns,nt=struct.unpack_from('<IIII',raw)
    assert magic==0x4153344D and zero==0 and nt==3
    selected=selection['selected_source_keys'];minor=selection['minor_word_rows']
    assert len(selected)==len(set(selected))==len(minor)==len(set(minor))==84
    wanted=set(selected);records={};targetkeys=[];allrows=set();at=16
    for j in range(ns+nt):
        key,nr=struct.unpack_from('<II',raw,at);at+=8;take=key in wanted or j>=ns
        if j>=ns:targetkeys.append(key)
        record=bytearray(struct.pack('<I',nr)) if take else None
        for _ in range(nr):
            row,nn=struct.unpack_from('<QI',raw,at);at+=12
            if take:record.extend(struct.pack('<QI',row,nn));allrows.add(row)
            for _ in range(nn):
                a,b,nc=struct.unpack_from('<III',raw,at);at+=12
                assert b==0
                if take:
                    assert a<256;record.extend(struct.pack('<II',a,nc));record.extend(raw[at:at+nc])
                at+=nc
        if take:assert key not in records;records[key]=record
    assert at==len(raw) and targetkeys==[6000,6001,6002]
    assert len(records)==87 and len(allrows)==238 and set(minor)<=allrows
    with Path(destination).open('wb') as f:
        f.write(struct.pack('<IIII',0x41533447,84,238,3))
        f.write(struct.pack('<'+'I'*87,*(selected+targetkeys)))
        f.write(struct.pack('<'+'Q'*84,*minor))
        for key in selected+targetkeys:f.write(records[key])


def verify_ktwo_closed_linears(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True)
    work=scratch/'work';work.mkdir();started=time.monotonic();stages=[]
    for name in ['code','research_inputs','certificates','research']:
        (scratch/name).symlink_to(root/name,target_is_directory=True)
    for item in inp['archive_sources']:
        raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw) if item['gzip'] else raw
        assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256']
        (work/item['scratch_name']).write_bytes(data)
    def run(command,label,expected=0):
        with (work/(label+'.log')).open('w') as log:
            process=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            for line in process.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
            code=process.wait();assert code==expected,('KTWO_FRESH_STAGE_FAILED',label,code)
        stages.append({'stage':label,'elapsed':time.monotonic()-started})
    def script(name,label=None):run([sys.executable,work/name],label or name)
    flags=flint_flags(root)
    for source,executable,extra in [('6345_k2_known_curve_unit_prefix.cpp','6345_k2_known_curve_unit_prefix',[]),('6414_parallel_dense_rational_tau_field_prefix.cpp','6414_parallel_dense_rational_tau_field_prefix',['-fopenmp'])]:
        run(['g++','-O2','-std=c++17',*extra,work/source,*flags,'-o',work/executable],executable+'_compile')
    native=work/'6099_curve_exact_integer_rows'
    run(['g++','-O2','-std=c++17','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flags,'-lz','-o',native],'integer_all_row_verifier_compile')
    script('6428_fresh_original_source_and_L_binding.py','fresh_original_sources_and_three_construction_L')
    binding=json.load(open(work/'6428_fresh_original_source_binding.json'))
    assert binding['status'].startswith('PASS_FRESH_ORIGINAL_ALL228') and binding['all_1668_normalizers_equal']
    pc=fmpq_mpoly_ctx.get(('k','tau'))
    def unit(u,factors):
        n=fmpq_mpoly(u.get('coefficient_k_numerator',u.get('QQscalar','1')),pc)
        d=fmpq_mpoly(u.get('coefficient_k_denominator','1'),pc)
        for text,e in zip(factors,u['factor_powers']):
            if e>0:n*=fmpq_mpoly(text,pc)**e
            elif e<0:d*=fmpq_mpoly(text,pc)**(-e)
        assert n and d;return n,d
    source=work/'6428_fresh_original_k2_all_sources_three_L.bin';records=[]
    for spec in inp['prefix_stages']:
        if spec.get('rename_before'):
            run([sys.executable,work/'6403_rename_fixed_k2_tau_as_coefficient_parameter.py',source,'work/6405_original_k2_rational_tau_input'],'exact_variable_rename')
            source=work/'6405_original_k2_rational_tau_input.bin';assert sha(source)==inp['renamed_input_sha256']
        expected=json.load(open(work/spec['expected_report']))
        prefix='work/'+spec['prefix'];run([work/spec['native'],source,prefix,'1200',work/spec['pivots']],spec['prefix']+'_all_prescribed_pivots')
        actual=json.load(open(scratch/(prefix+'_report.json')));output=scratch/(prefix+'_residual.bin')
        assert actual['unit_pivots']==spec['pivots_count'] and actual['stop']=='PRESCRIBED_PREFIX_COMPLETE'
        assert sha(output)==spec['residual_sha256']
        for a,b in zip(expected['target_unit_scales'],actual['target_unit_scales']):
            assert a['key']==b['key'];an,ad=unit(a,expected['unit_factors']);bn,bd=unit(b,actual['unit_factors']);assert an*bd==bn*ad
        assert len(actual['target_unit_scales'])==len(expected['target_unit_scales'])==3
        def normal(items):
            out=set()
            for s in items:
                p=fmpq_mpoly(s,pc);assert p;out.add(str(p/p.leading_coefficient()))
            return out
        if 'inverted_coefficient_k_polynomials' in expected:
            assert normal(expected['inverted_coefficient_k_polynomials'])==normal(actual['inverted_coefficient_k_polynomials'])
        records.append({'prefix':spec['prefix'],'exact_pivots':actual['unit_pivots'],'residual_sha256':sha(output),'all_original_source_and_target_coefficients_bound':True,'all_three_target_rational_units_exactly_equal':True})
        if source.name.endswith('_residual.bin'):source.unlink()
        source=output
    assert sum(r['exact_pivots'] for r in records)==1044
    selection=json.load(open(root/inp['frame_selection']));matrix=work/'6421_small_univariate_frame.bin'
    extract_actual_frame(source,matrix,selection);assert sha(matrix)==inp['frame_sha256']
    proposal=work/'6423_small_frame_proposal.txt'
    with proposal.open('w') as f:
        for index,path in enumerate(inp['integer_literals']):
            d=json.load(gzip.open(root/path,'rt'));assert d['target_key']==6000+index and len(d['cleared_residual_source_numerators'])==84
            for n in d['cleared_residual_source_numerators']:f.write('('+n+')/('+d['common_denominator']+');\n')
    run([native,matrix,proposal,'work/6425_small_frame_exact_all_rows','4'],'all238_word_rows_three_exact_integer_identities')
    positive=json.load(open(work/'6425_small_frame_exact_all_rows.json'))
    assert positive['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS' and (positive['source_functions_per_target'],positive['targets'],positive['all_rows_checked'])==(84,3,238)
    script('6427_mutate_actual_unselected_target_row.py','actual_existing_unselected_word_row_plus_one')
    negative=json.load(open(work/'6427_actual_negative_input.json'))
    assert negative['all_source_column_bytes_unchanged'] and negative['minor_excludes_mutated_row']
    run([native,work/'6427_actual_unselected_target_row_plus_one.bin',proposal,'work/6427_actual_negative_all_rows','4'],'actual_unselected_row_negative',expected=1)
    log=(work/'actual_unselected_row_negative.log').read_text()
    assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(negative['row']) in log
    script('6426_check_small_frame_closed_tau_cover.py','all_actual_new_denominators_and_old_domain_closed_cover')
    cover=json.load(open(work/'6426_small_frame_actual_closed_domain_cover.json'))
    assert cover['common_bad_degree_outside_known_S']==0 and cover['poles_checked']==82 and cover['old_remaining_squarefree_domain_degree']==78
    # Rebuild the old source/prefix and bind its completed all-row polynomial
    # identities. These remain identities at a closed specialization where their
    # recorded denominator and the original monomial chart units are nonzero.
    oldinp=json.load(open(root/inp['old_generic_input']))
    old=verify_generic_double_necessity(root,oldinp,scratch/'fresh_old_source',reuse_completed=True)
    assert old['fresh_original_source']['reflection_P_fixed_and_L2_to_L0_half']
    assert old['fresh_all828_QQ_prefix']['exact_QQ_monomial_pivots']==828
    from flint import fmpq
    values=[]
    for k in [fmpq(2),fmpq(1,2)]:
        s=(k+2)*(2*k+1)/k;q=(k+2)**3/k;assert s==10 and q
        values.append({'k':str(k),'s':str(s),'q':str(q)})
    for p,status in inp['parents'].items():assert json.load(open(root/p))['status']==status
    return {'status':'PASS_FIXED_KAPPA2_ALL_CLOSED_NONZERO_TAU_AS_CANDIDATES_REQUIRE_ORIGINAL_THREE_CONSTRUCTION_LINEARS','scope':inp['scope'],'fresh_original_binding':binding,'exact_prefix_stages':records,'all1044_original_source_pivots_freshly_replayed':True,'fixed_actual_source_subset_no_finite_rank_upper_bound_used':True,'all238_word_rows_all3_integer_identities':positive,'actual_unselected_row_plus_one_rejected':negative,'closed_tau_domain_cover':cover,'old_source_and_828_monomial_prefix_freshly_rebuilt_with_pinned_completed_integer_identities':old,'old_closed_specialization_chart_units':values,'rank6_scheme_L3_asserted_only_outside_tau_0_2_4_9over2':True,'at_tau_2_4_9over2_AS_exclusion_by_proved_parents':True,'all_r_T_root_choices_and_both_Nakayama_signs':True,'additional_A0_necessity_proved':False,'fixed_kappa2_AS_exclusion_proved':False,'other_coefficient_charts_classified':False,'full_AS4_complete':False,'CAS_or_FireFly_invoked':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}

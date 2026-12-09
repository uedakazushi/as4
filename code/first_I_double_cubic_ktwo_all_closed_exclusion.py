"""Closed kappa=2 exclusion, using original sources and all-row identities."""
from pathlib import Path
import gzip,hashlib,json,shutil,subprocess,sys,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
from first_I_double_cubic_conditional_marker_exclusion import verify_conditional_marker_exclusion
from first_I_double_cubic_generic_necessity import flint_flags

def sha(p):
    with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_ktwo_all_closed_exclusion(root,inp,scratch):
    root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True);started=time.monotonic()
    base=scratch/'fresh_sources';parent=json.load(open(root/inp['source_parent_input']))
    fresh=verify_conditional_marker_exclusion(root,parent,base)
    assert fresh['status']=='PASS_CONDITIONAL_GENERIC_DOUBLE_THREE_ADDITIONAL_LINEAR_FOUR_POINT_SET_NON_AS'
    work=base/'work';stages=[]
    # The old function is used to rebuild sources. Its generic geometry is not
    # an all-closed coefficient theorem and is not the closed argument below.
    original=json.load(open(root/inp['original_source_kit_input']))
    for item in original['archive_sources']+inp['archive_sources']:
        raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw
        assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
    def run(command,label,expected=0):
        print('BEGIN_KTWO_CLOSED_STAGE',label,'seconds',time.monotonic()-started,flush=True)
        with(work/(label+'.log')).open('w')as log:
            p=subprocess.Popen(list(map(str,command)),cwd=base,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            for line in p.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
            assert p.wait()==expected,('KTWO_CLOSED_STAGE_FAILED',label,str(base))
        stages.append({'stage':label,'seconds':time.monotonic()-started})
    def script(name,label=None,args=()):run([sys.executable,work/name,*args],label or name)
    def report(name):return json.load(open(work/(name+'.json')))
    flags=flint_flags(root);prefix_native=work/'6345_k2_known_curve_unit_prefix';integer=work/'6099_curve_exact_integer_rows'
    run(['g++','-O2','-std=c++17',work/'6345_k2_known_curve_unit_prefix.cpp',*flags,'-o',prefix_native],'compile_known_unit_prefix')
    run(['g++','-O2','-std=c++17','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flags,'-lz','-o',integer],'compile_all_word_integer_checker')
    script('6428_fresh_original_source_and_L_binding.py','original_C66_all228_Q15_Pf495_and_L3')
    script('6348_prepare_conditional_additional_L_module.py')
    script('6431_specialize_conditional_A0_at_original_k2.py')
    script('6445_add_all_original_pfaffians_to_conditional_k2.py','all495_original_Pf_on_full_nine_kernel')
    script('6475_fixed_rational_tau_nine_Pw_source.py','fixed_six_sevenths_original_source',args=['6/7','work/6477_fixed_k2_tau6over7'])
    norms=report('6477_fixed_k2_tau6over7_source_report')['all_nonzero_integer_normalizers'];pn=[r for r in norms if 2000<=r['key']<=2008]
    assert len(pn)==9 and len({(r['cleared_QQ_denominator'],r['positive_integer_divisor'])for r in pn})==1
    run([prefix_native,work/'6477_fixed_k2_tau6over7_source.bin','work/6477_fixed_k2_tau6over7_prefix','1200',work/'6431_conditional_k2_known_unit_prefix_pivots.txt'],'fixed_six_sevenths_all312_exact_pivots')
    assert report('6477_fixed_k2_tau6over7_prefix_report')['unit_pivots']==312
    script('6478_fixed_tau6over7_QQ_lifts.py','fixed_six_sevenths_actual_QQ_kernel_all183_rows')
    positives=[];negatives=[]
    def identity(matrix,proposal,prefix,n,nt,nrows,label):
        assert sha(matrix)==inp['matrix_sha256'][Path(matrix).name]
        run([integer,matrix,proposal,'work/'+prefix,'4'],label+'_all_word_rows')
        r=report(prefix);assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(n,nt,nrows);positives.append(r)
        neg=label+'_negative';script('6462_fixed_actual_frame_and_negative.py',neg+'_actual_mutation',args=['negative',str(matrix),'work/'+neg]);m=report(neg);assert m['all_source_bytes_unchanged']
        run([integer,'work/'+neg+'.bin',proposal,'work/'+neg+'_integer','4'],neg+'_reject',expected=1)
        assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(m['row'])in(work/(neg+'_reject.log')).read_text();negatives.append(dict(label=label,**m))
        return r
    identity(work/'6478_fixed_tau6over7_actual_small_frame.bin',work/'6478_fixed_tau6over7_actual_small_frame_proposal.txt','6478_fixed_tau6over7_integer_rows',160,3,183,'six_sevenths_kernel')
    lift=report('6478_fixed_tau6over7_QQ_kernel_lifts');F=fmpq_mat([[fmpq(c)for c in row]for row in lift['full_original_W9_embedding_in_free_coordinates']]);six=report('5906_conditional_six_free_model');cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));G=[]
    for text in six['images']:
        row=[fmpq(0)]*6
        for e,c in fmpq_mpoly(text,cx).to_dict().items():assert sum(e[:6])==1;j=next(j for j in range(6)if e[j]);row[j]+=c*2**int(e[6])*fmpq(6,7)**int(e[7])
        G.append(row)
    G=fmpq_mat(G);H=fmpq_mat([[F[i,j]for j in range(6)]+[G[i,j]for j in range(6)]for i in range(9)]);assert[F.rank(),G.rank(),H.rank()]==[6,6,6]
    script('6467_k2_closed_K_quadric_identities.py','K_quadric_generic_and_closed_constant_sources')
    identity(work/'6467_k2_K_generic_actual_frame.bin',work/'6467_k2_K_generic_actual_frame_proposal.txt','6468_K_generic_exact_integer_rows',10,5,21,'K_generic')
    identity(work/'6467_k2_K_thirteen_tenths_actual_frame.bin',work/'6467_k2_K_thirteen_tenths_actual_frame_proposal.txt','6468_K_thirteen_tenths_integer_rows',10,5,21,'K_thirteen_tenths')
    script('6473_half_tau_PK_constant_membership.py','K_half_full_quadric_and_Phi_degree4_sources')
    assert report('6473_half_tau_PK_QQ_report')['status']=='PASS_EXACT_CONSTANT_QQ_ALL_ROWS_PK_MEMBERSHIP'
    identity(work/'6473_half_tau_PK_actual_frame.bin',work/'6473_half_tau_PK_actual_frame_proposal.txt','6474_half_tau_PK_integer_rows',114,1,126,'K_half_PK')
    uc=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1]);KD=fmpq_poly([1])
    for i in range(5):
        d=json.load(gzip.open(work/('6468_K_generic_exact_integer_rows.target'+str(i)+'.literal.json.gz'),'rt'));dd={}
        for e,c in fmpq_mpoly(d['common_denominator'],uc).to_dict().items():assert e[1:]==(0,0);dd[int(e[0])]=c
        q=fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)]);assert q;KD=(KD//KD.gcd(q))*q
    remaining=KD
    for f in [x,x-4,2*x-1,10*x-13]:
        while remaining.degree()>0 and not remaining%f:remaining//=f
    assert remaining.degree()==0
    # Rebuild the one-variable source input directly, without the CAS discovery.
    five=report('5936_five_after_quadric_K_model');old=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));new=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('tau',))
    def specialize(text):
        dd={}
        for e,c in fmpq_mpoly(text,old).to_dict().items():ee=e[:5]+(e[6],);dd[ee]=dd.get(ee,0)+c*2**int(e[5])
        return str(new.from_dict(dd))
    field={'status':'FRESH_ORIGINAL_FIVE_SPACE_SOURCE_ONLY_NO_CAS','quadrics':list(map(specialize,five['quadrics'])),'Phi33':list(map(specialize,five['Phi33'])),'P':specialize(five['P']),'marker_linears':list(map(specialize,report('5940_five_all258_three_PL')['target_linears']))}
    (work/'6480_k2_five_marker_field_input.json').write_text(json.dumps(field)+'\n')
    for builder,frame,positive,paths in [('6482_five_marker_power_actual_frames.py','6482_five_Ppower1_actual_frame','6485_five_marker_integer_rows',inp['marker_integer_literals'][0]),('6486_alternative_five_marker_actual_frames.py','6486_five_Ppower1_actual_frame','6486_five_marker_integer_rows',inp['marker_integer_literals'][1])]:
        script(builder,frame+'_fresh_actual_source_monomial_columns');sel=report(frame);assert sel['P_power']==1 and len(sel['selected_actual_sources'])==59
        proposal=work/(positive+'_proposal.txt')
        with proposal.open('w')as f:
            for index,path in enumerate(paths):
                d=json.load(gzip.open(root/path,'rt'));assert d['target_key']==100000+index and len(d['cleared_residual_source_numerators'])==59
                for num in d['cleared_residual_source_numerators']:f.write('('+num+')/('+d['common_denominator']+');\n')
        identity(work/(frame+'.bin'),proposal,positive,59,2,70,positive)
    script('6487_two_five_marker_denominator_gcd.py','fresh_two_actual_marker_denominators_closed_cover')
    marker=report('6487_two_five_marker_closed_cover');assert marker['common_bad_outside_tau0_tau4_degree']==0
    script('6489_closed_k2_marker_plane_audit.py','full_closed_unit_contents_marker_rank_and_original_plane')
    plane=report('6489_closed_marker_plane_audit');assert plane['marker_Bezout_product_sum_exactly_one']and plane['parent_plane_Z4_Z5_Z11_identity_block_all_closed_rank3']
    assert plane['A3_six_kernel_full_except_tau6over7']and plane['K_v0_coefficient_constant_one_and_five_kernel_full_all_tau']
    assert plane['all12_nine_embedding_of_plane_matches_original_plane']and plane['all9_six_embedding_of_plane_matches_original_nine_plane']
    assert plane['all3_A_forms_and_all3_markers_zero_on_fresh_original_plane']
    assert len(positives)==len(negatives)==6
    for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
    delta=fmpq(10)**2-4*fmpq(32)-4*fmpq(125,4)+18*fmpq(10)-27;assert delta==0
    return {'status':'PASS_ENTIRE_FIXED_KAPPA2_DOUBLE_ROOT_COEFFICIENT_CURVE_ALL_CLOSED_T_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS','scope':inp['scope'],'old_generic_parent_used_only_for_fresh_sources_not_closed_geometry':{'status':fresh['status'],'seconds':fresh['seconds']},'original_L3_and_additional_A3_necessity_by_pinned781_782':True,'A3_rank_drop_tau6over7_closed_by_original_nine_actual_kernel_identities':True,'fixed_tau6over7_derived_and_generic_six_frames_QQ_ranks':[6,6,6],'all_six_positive_integer_all_word_reports':positives,'all_six_actual_nonminor_target_word_negatives':negatives,'K_generic_actual_denominator_coefficients':list(map(str,KD.coeffs())),'K_generic_closed_exceptions_half_and_thirteen_tenths_verified':True,'marker_two_actual_integer_domains_cover_outside_zero_four':marker,'closed_marker_plane_identification':plane,'parent768_all_closed_plane_nonAS_applies':True,'tau2_tau4_delta_curve_special_values_excluded_by_parents':True,'Tzero_global_classification_parent_and_discriminant':{'xy':'10','x_cubed':'32','y_cubed':'125/4','Delta':'0'},'all_r_T_root_choices_and_both_Nakayama_signs':True,'other_Pzero_charts_classified':False,'full_AS4_complete':False,'CAS_or_FireFly_invoked_in_verification':False,'finite_fields_only_choose_actual_columns_not_characteristic_zero_rank_upper_bounds':True,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}

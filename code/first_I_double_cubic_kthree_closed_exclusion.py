"""Fixed kappa=3 original closed chart: proof uses fresh sources and integer rows.
No interpolation, finite-field rank, discovery frame, or operator trace is trusted.
"""
from pathlib import Path
from fractions import Fraction
import gzip,json,hashlib,struct,subprocess,sys,time,shutil
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from first_I_double_cubic_generic_necessity import flint_flags
from first_I_double_cubic_kthree_sources import specialize_original_L_root,build_original_B_matrix

def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_kthree_closed(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=False);work=scratch/'work';work.mkdir();started=time.monotonic()
 for name in ['code','research_inputs']:(scratch/name).symlink_to(root/name,target_is_directory=True)
 for item in inp['archive_sources']:
  data=(root/item['archive']).read_bytes();data=gzip.decompress(data)if item['gzip']else data;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
 shutil.copy2(root/inp['all495_normalizers'],work/'all495_QQ_k_tau_normalizers.json');stages=[]
 def run(cmd,name,expected=0):
  t=time.monotonic()
  with(work/(name+'.txt')).open('w')as f:r=subprocess.run(list(map(str,cmd)),cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
  assert r.returncode==expected,('KTHREE_STAGE_FAILED',name,r.returncode,str(scratch));stages.append({'stage':name,'seconds':time.monotonic()-t});print('KTHREE_STAGE',name,stages[-1]['seconds'],flush=True)
 for name in ['6673_original_first_I_global_kernel_binding.py','6300_two_parameter_double_root_original_source.py','6307_export_two_parameter_all_source_raw.py']:run([sys.executable,work/name],name)
 kernel=json.load(open(work/'6673_original_first_I_global_kernel_binding.json'));assert kernel['uniform_constraint_rank']==54 and kernel['kernel_dimension']==12 and not kernel['inverted_coefficient_parameters'];assert sha(work/'6307_two_parameter_original_all_source.bin')==inp['original_1665_plus12_raw_sha256']
 prefixexe=work/'prefix';run(['g++','-O2','-std=c++17',work/'6308_two_parameter_unit_prefix.cpp',*flint_flags(root),'-o',prefixexe],'compile_QQ_k_tau_only_prefix')
 acc={3000+j:{'QQscalar':Fraction(1),'k_power':0,'tau_power':0}for j in range(12)};prefix_reports=[]
 for stage in inp['original_prefix_stages']:
  prefix=stage['prefix'];source=work/stage['input_name'];run([prefixexe,source,work/prefix,'900',work/stage['pivots_name']],prefix)
  report=json.load(open(work/(prefix+'_report.json')));assert report['stop']=='PRESCRIBED_PREFIX_COMPLETE'and report['unit_pivots']==stage['unit_pivots'];assert report['target_unit_scales']==stage['target_unit_scales'];assert sha(work/(prefix+'_residual.bin'))==stage['residual_sha256'];source.unlink()
  for u in report['target_unit_scales']:
   a=acc[u['key']];a['QQscalar']*=Fraction(u['QQscalar']);a['k_power']+=u['k_power'];a['tau_power']+=u['tau_power']
  prefix_reports.append(report)
 composed=[dict(key=k,QQscalar=str(a['QQscalar']),k_power=a['k_power'],tau_power=a['tau_power'])for k,a in sorted(acc.items())];assert composed==inp['composed_twelve_target_units'];(work/'6319_composed_three_stage_unit_prefix.json').write_text(json.dumps({'composed_target_unit_scales':composed,'total_unit_pivots':817}))
 text=(work/'6319_construct_three_L_residual_targets.py').read_text();cut="\nZ=json.load(open('work/6251_";assert text.count(cut)==1;text=text.split(cut)[0]+'\nPath("work/fresh_L_phase_report.json").write_text(json.dumps({"reports":reports},indent=2)+"\\n")\n';(work/'fresh_PL.py').write_text(text);run([sys.executable,work/'fresh_PL.py'],'original_L_phases_and_PL_combinations')
 Lroot=work/'6319_three_L_residual_source.bin';assert sha(Lroot)==inp['original_L_root_sha256'];(work/'6316_two_parameter_unit_prefix_stage3_residual.bin').unlink();Lmatrix=work/'original_L_unscaled_kappa3.bin';Lsource=specialize_original_L_root(Lroot,Lmatrix);assert Lsource['matrix_sha256']==inp['L_unscaled_matrix_sha256']and Lsource['all_word_rows']==516;Lroot.unlink()
 Bmatrix=work/'original_B_unscaled_kappa3.bin';Bsource=build_original_B_matrix(work/'6300_two_parameter_double_root_original_source.json',work/'fresh_L_phase_report.json',work/'5889_double_surface_conditional_model.json',work/'5906_conditional_six_free_model.json',work/'6594_original_nine_flat_B_targets.json',work/'all495_QQ_k_tau_normalizers.json',work/'7126_legacy33_to_original495_exact_binding.json',work/'7153_actual_Q_and_PB_original_form_binding.json',Bmatrix);assert Bsource['matrix_sha256']==inp['B_unscaled_matrix_sha256']and Bsource['all_word_rows']==495
 assert json.load(open(work/'5906_conditional_six_free_model.json'))==json.load(gzip.open(root/inp['flat_six_frozen_model_archive'],'rt'))
 integerexe=work/'integer';run(['g++','-O2','-std=c++17','-fopenmp',root/inp['integer_source'],*flint_flags(root),'-lz','-o',integerexe],'compile_original_integer_rows')
 pc=fmpq_mpoly_ctx.get(('k',));k=pc.gen(0);units=[k,k-2,k-4,3*k-16,2*k-3,4*k+3]
 def dense(p):
  d=p.to_dict();return fmpq_poly([d.get((i,),0)for i in range(p.total_degree()+1)])
 def run_family(label,matrix,source,witness_sets):
  all_reports=[];Ds=[[]for _ in range(3)];negatives=[]
  for j,paths in enumerate(witness_sets):
   proposal=work/(label+str(j)+'_proposal.txt')
   with proposal.open('w')as f:
    for t,path in enumerate(paths):
     lit=json.load(gzip.open(root/path,'rt'));N=lit.get('cleared_original_source_numerators',lit.get('cleared_residual_source_numerators'));D=lit['common_denominator'];assert len(N)==source['sources']and lit['target_key']==source['target_keys'][t];assert fmpq_mpoly(D,pc);Ds[t].append(fmpq_mpoly(D,pc))
     for n in N:fmpq_mpoly(n,pc);f.write('('+n+')/('+D+');\n')
   out=work/(label+str(j)+'_integer');run([integerexe,matrix,proposal,out,'4'],label+str(j)+'_ALL_original_integer_rows');report=json.load(open(str(out)+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and report['source_functions_per_target']==source['sources']and report['all_rows_checked']==source['all_word_rows']and report['targets']==3;assert [x['target_key']for x in report['records']]==source['target_keys'];all_reports.append(report)
   if j==0:
    data=matrix.read_bytes();ns=source['sources'];at=16+4*(ns+3);nm,=struct.unpack_from('<I',data,at);at+=4+8*nm;selected={};source_end=None
    for c in range(ns+3):
     nr,=struct.unpack_from('<I',data,at);at+=4
     for _ in range(nr):
      row,nn=struct.unpack_from('<QI',data,at);at+=12
      for _ in range(nn):
       e,n=struct.unpack_from('<II',data,at);at+=8
       if c>=ns and c-ns not in selected:selected[c-ns]=(row,e,at-4,at,n,int(data[at:at+n]))
       at+=n
     if c==ns-1:source_end=at
    assert at==len(data)and len(selected)==3
    for t,(row,e,npos,pos,n,value)in selected.items():
     new=str(value+1).encode();bad=data[:npos]+struct.pack('<I',len(new))+data[npos+4:pos]+new+data[pos+n:];assert bad[:source_end]==data[:source_end];path=work/(label+str(t)+'_negative.bin');path.write_bytes(bad);negout=work/(label+str(t)+'_negative');name=label+str(t)+'_actual_target_negative';run([integerexe,path,proposal,negout,'4'],name,1);assert 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target='+str(t)+' row='+str(row)in(work/(name+'.txt')).read_text();negatives.append({'target_key':source['target_keys'][t],'actual_word_row':row,'actual_tau_exponent':e,'all_original_source_bytes_unchanged':True,'same_positive_proposal':True,'expected_integer_identity_rejection_seen':True});path.unlink()
   proposal.unlink()
  cover=[]
  for t,denominators in enumerate(Ds):
   g=denominators[0];bezout=[]
   for d in denominators[1:]:
    before=g;g=g.gcd(d);gg,u,v=dense(before).xgcd(dense(d));assert u*dense(before)+v*dense(d)==gg and gg==dense(g);bezout.append({'previous_degree':int(before.total_degree()),'next_degree':int(d.total_degree()),'gcd_degree':int(g.total_degree()),'exact_QQ_Bezout_identity':True})
   rem=g;powers=[]
   for unit in units:
    count=0
    while rem and not rem%unit:rem//=unit;count+=1
    powers.append(count)
   assert rem and rem.total_degree()==0;cover.append({'target_key':source['target_keys'][t],'actual_denominator_degrees':[int(d.total_degree())for d in denominators],'actual_closed_gcd_monic':str(g),'six_known_factor_powers':powers,'remaining_factor_nonzero_QQ_unit':str(rem),'Bezout_steps':bezout})
  return {'all_original_integer_reports':all_reports,'six_factor_closed_cover':cover,'actual_original_target_negatives':negatives}
 Lproof=run_family('L',Lmatrix,Lsource,inp['L_witness_sets']);Bproof=run_family('B',Bmatrix,Bsource,inp['B_witness_sets'])
 # Frozen parents are bound by the outer wrapper. No parent wrapper runs here.
 disc=(k+2)**2*(2*k+1)**2-4*k*(k+2)**3-4*(2*k+1)**3+18*k*(k+2)*(2*k+1)-27*k*k;assert not disc
 source=(root/inp['transport_source']).read_text();(work/'transport.py').write_text(source);run([sys.executable,work/'transport.py'],'fresh_global_actual_generator_reflection');transport=json.load(open(work/'6680_original_reflection_full_transport.json'));assert transport['all192_original_generator_frame_transport_components_equal']and transport['all144_original_C_congruence_components_equal']and transport['all144_J_swap_J_components_identity']and transport['selected_first_six_Pfaffian_identity_verified_directly']and transport['rank6_and_selected_Punit_preserved_all_closed_coefficients'];marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'";assert source.count(marker)==1;(work/'bad_transport.py').write_text(source.replace(marker,'transport[6][7]+=one\n'+marker));run([sys.executable,work/'bad_transport.py'],'actual_nonselected_C_reflection_negative',1);assert 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'in(work/'actual_nonselected_C_reflection_negative.txt').read_text()
 assert 1-3*k==-(3*k-1)and 3-k==-(k-3)
 return {'status':'PASS_ALL_CLOSED_ORIGINAL_KAPPA3_AND_RECIPROCAL_KAPPA_THIRD_PUNIT_RANK6_CANDIDATES_NON_AS','fresh_uniform_original_N':kernel,'fresh_original_prefix_reports':prefix_reports,'total_QQ_k_tau_unit_pivots':sum(x['unit_pivots']for x in prefix_reports),'fresh_original_L_source':Lsource,'fresh_original_B_source':Bsource,'original_L_necessary_all_closed_six_factor_open':Lproof,'original_B_necessary_all_closed_six_factor_open':Bproof,'same_fixed_G6_as_frozen_closed_flat_six_parent':True,'Tzero_original_discriminant_identically_zero':True,'other_excluded_tau_values':['0','2','4','16/3','3/2','-3/4'],'all_closed_tau_covered_by_six_factor_open_and_pinned_original_curve_parents':True,'fresh_actual_global_generator_transport':transport,'actual_nonselected_C_6_7_plus_one_rejected':True,'all_r_T_roots_and_both_Nakayama_signs':True,'original_L_B_or_fixed_flat_six_assumed':False,'additional_AS_localization_units':['k-3','3*k-1'],'other_Pzero_charts_or_full_AS4_classified':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}

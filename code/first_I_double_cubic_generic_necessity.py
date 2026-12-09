"""Fresh original double-root source replay and exact generic linear necessity.

Reconstruction is optional research tooling. Proof uses the characteristic-zero
all-row integer identities. The fast mode explicitly binds a completed full
integer run to the freshly regenerated specialized matrix and pinned literals.
"""
from pathlib import Path
import json,gzip,hashlib,struct,time,os,shlex,subprocess,sys

def sha(path):
 with Path(path).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def flint_flags(root):
 include=os.environ.get('AS4_FLINT_INCLUDE','/workspace/as4-tools/flint-deps/root/usr/include');library=os.environ.get('AS4_FLINT_LIBRARY','/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0')
 if Path(include).is_dir()and Path(library).is_file():return ['-I'+include,library,'-lgmp','-Wl,-rpath,'+str(Path(library).parent)]
 return shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True))+['-lgmp']

def subset_matrix(source,destination,selection):
 data=Path(source).read_bytes();pos=0
 def ui():
  nonlocal pos
  v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v
 assert ui()==0x41533447;n,nr,nt=ui(),ui(),ui();assert(n,nr,nt)==(304,494,2);keys=[ui()for i in range(n+nt)];pos+=8*n;chosen=selection['source_keys'];minor=selection['minor_rows'];assert len(chosen)==len(set(chosen))==len(minor)==len(set(minor))==300;assert selection['target_keys']==keys[n:]==[1666,1667];wanted=set(chosen);records={}
 for key in keys:
  start=pos
  for i in range(ui()):
   pos+=8
   for j in range(ui()):pos+=4;length=ui();pos+=length
  if key in wanted or key in keys[n:]:records[key]=data[start:pos]
 assert pos==len(data)and len(records)==302
 with Path(destination).open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,300,494,2));f.write(struct.pack('<'+'I'*302,*(chosen+keys[n:])));f.write(struct.pack('<'+'Q'*300,*minor))
  for key in chosen+keys[n:]:f.write(records[key])

def verify_generic_double_necessity(root,inp,scratch,reuse_completed=False,threads=3):
 st=time.monotonic();root=Path(root);scratch=Path(scratch);scratch.mkdir(parents=True,exist_ok=True);sources=inp['sources'];flags=flint_flags(root)
 def run(command,name):
  with(scratch/(name+'.txt')).open('w')as f:subprocess.run(list(map(str,command)),cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
  print('PASS_DOUBLE_GENERIC_STAGE',name,time.monotonic()-st,flush=True)
 binaries={}
 for key,extra in [('prefix_native',[]),('specializer_native',[]),('integer_native',['-fopenmp'])]:
  p=scratch/key;run(['g++','-std=c++17','-O2',*extra,root/sources[key],*flags,*(['-lz']if key=='integer_native'else[]),'-o',p],key+'_compile');binaries[key]=p
 raw=scratch/'fresh_original.bin';run([sys.executable,root/sources['source_exporter'],raw],'fresh_original_source');source_report=json.load(open(raw.with_suffix('.source_report.json')));assert source_report['status']=='PASS_FRESH_ORIGINAL_ALL1665_SOURCES_TWO_TARGETS_INTEGER_DESCENT_NO_CACHES'and source_report['all_integer_coefficients']==628990
 selected=scratch/'fresh_selected304.bin';prefix=scratch/'prefix';run([binaries['prefix_native'],raw,prefix,'600',root/sources['pivots'],root/sources['selection304'],selected],'all828_exact_QQ_prefix');prefix_report=json.load(open(str(prefix)+'_report.json'));assert prefix_report['status']=='PASS_FRESH_ALL828_QQ_PREFIX_EXPORTED_SELECTED304_SOURCES_AND_TWO_TARGETS'and prefix_report['exact_QQ_monomial_pivots']==828
 selection=json.load(open(root/inp['basis300_selection']));basis=scratch/'fresh_basis300.bin';subset_matrix(selected,basis,selection);assert sha(basis)==inp['basis300_sha256'];special=scratch/'fresh_double_specialized.bin';run([binaries['specializer_native'],basis,special],'exact_double_invariant_specialization');assert sha(special)==inp['specialized_matrix_sha256']
 completed=json.load(open(root/inp['completed_row_certificate']));assert completed['status']=='PASS_BOUND_DOUBLE_SURFACE_TWO_TARGETS_ALL494_INTEGER_ROWS';assert completed['specialized_matrix_sha256']==sha(special)and completed['integer_verifier_source_sha256']==sha(root/sources['integer_native']);assert completed['literal_sha256']=={p:sha(root/p)for p in inp['integer_literals']};rows=completed['native_report']
 if reuse_completed:mode='FRESH_ORIGINAL_SOURCE_PREFIX_AND_SPECIALIZATION_WITH_PINNED_COMPLETED_ALLROW_INTEGER_RUN'
 else:
  proposal=scratch/'proposal_from_pinned_integer_literals.txt'
  with proposal.open('w')as f:
   for index,path in enumerate(inp['integer_literals']):
    d=json.load(gzip.open(root/path,'rt'));assert d['target_key']==[1666,1667][index]and len(d['cleared_residual_source_numerators'])==300;D=d['common_denominator']
    for N in d['cleared_residual_source_numerators']:f.write('('+N+')/('+D+');\n')
  output=scratch/'fresh_integer_rows';run([binaries['integer_native'],special,proposal,output,str(threads)],'all494_two_target_exact_integer_rows');rows=json.load(open(str(output)+'.json'));mode='FRESH_COMPLETE_ALL494_TWO_TARGET_INTEGER_REPLAY'
 assert rows['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and rows['source_functions_per_target']==300 and rows['targets']==2 and rows['all_rows_checked']==494;assert [r['target_key']for r in rows['records']]==[1666,1667]and all(r['all_rows_checked']==494 and r['integer_denominator_degrees'][2]==0 for r in rows['records'])
 counterexamples=verify_tau2_original_counterexamples(root,inp['counterexample_parent_certificate'])
 return {'closed_counterexample_verification':counterexamples,'status':'PASS_GEOMETRIC_GENERIC_DOUBLE_ROOT_ORIGINAL_THREE_LINEAR_NECESSITY','scope':inp['scope'],'fresh_original_source':source_report,'fresh_all828_QQ_prefix':prefix_report,'fresh_basis300_sha256':sha(basis),'fresh_specialized_matrix_sha256':sha(special),'all494_integer_row_proof':rows,'replay_mode':mode,'double_parameter_embedding':'k=r³,tau=T²; x=(k+2)/r,y=(2k+1)/r²','three_linear_conditions_necessary_on_original_Punit_rank6_scheme':True,'reflected_L0_from_original_J_identity_and_r_to_inverse_r':True,'all_closed_coefficients_classified':False,'full_original_double_candidate_exhaustion':False,'double_surface_AS_absence_proved':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}

def verify_tau2_original_counterexamples(root,certificate_path):
 from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
 root=Path(root);old=json.load(open(root/certificate_path));assert old['status']=='PASS_ENTIRE_DOUBLE_MINUSONE_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_CANDIDATES_NON_AS';family=json.load(open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));mod=fmpq_poly([1,0,0,0,1]);xi=fmpq_poly([0,1]);ii=xi*xi;T=(xi-xi**3)%mod;zero=fmpq_poly([]);one=fmpq_poly([1]);out=[]
 for candidate in old['tau2_extra_two_growth']['candidates']:
  V=[fmpq_poly([fmpq(c)for c in cs])for cs in candidate['top12_original_V']];values=[]
  for row in family['linear_rows']:
   value=zero
   for j,text in enumerate(row):
    co=zero
    for ex,c in fmpq_mpoly(text,pc).to_dict().items():co=(co+c*(-1)**int(ex[0]+ex[1])*T**int(ex[2]))%mod
    value=(value+co*V[j])%mod
   values.append(value)
  sign=candidate['kappa_sign'];assert values==[zero,(sign*ii-one)*fmpq(2,3),zero]and candidate['dimensions']=={'3':20,'4':37};out.append({'sign':sign,'L_values_in_QQ_zeta8':[list(map(str,p.coeffs()))for p in values],'original_Punit_rank6_and_H4_37_by_pinned766':True})
 assert len(out)==2;return {'all_closed_original_three_L_extension_false':True,'counterexample_coefficient':'x=y=-1,t²=2','fixed_Nakayama_sign':'+i','counterexamples':out}

"""Fresh original generic first-I necessity and exhaustion.

Default: rebuild the exact native programs, regenerate all original columns,
replay every one of 828 characteristic-zero pivots, then verify ALL 494 rows
of each residual target. Reconstruction is optional and is never proof.
--reuse-pinned-row-certificate reuses the explicitly pinned completed long
integer run only after comparing the fresh selected matrix canonically.
"""
from pathlib import Path
import argparse,hashlib,json,os,shlex,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from global_first_I_matrix_digest import matrix_digest
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion'

def digest(path):
 with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--proposal',type=Path,default=ROOT/'work/4252_global_witness_coefficients.txt');parser.add_argument('--reuse-pinned-row-certificate',action='store_true');parser.add_argument('--work-dir',type=Path,default=ROOT/'work/global_first_I_generic_exact_replay');parser.add_argument('--prepare-only',action='store_true');parser.add_argument('--threads',type=int,default=3);args=parser.parse_args();assert 1<=args.threads<=4;st=time.monotonic();os.chdir(ROOT);ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for key in inp['pinned_paths']:assert digest(ROOT/inp[key])==inp[key+'_sha256'],('PIN_MISMATCH',key)
 proposal=args.proposal.resolve();proposal_before=None
 if not args.prepare_only:
  assert proposal.is_file(),'Rational proposal missing; use --prepare-only and regenerate with the documented optional reconstruction tool';proposal_before=digest(proposal)
  if args.reuse_pinned_row_certificate:assert proposal_before==inp['rational_proposal_sha256'],'Pinned row replay requires the exactly matching proposal'
 scratch=args.work_dir.resolve();scratch.mkdir(parents=True,exist_ok=True)
 def run(command,log):
  with (scratch/log).open('w') as output:subprocess.run(list(map(str,command)),cwd=ROOT,stdout=output,stderr=subprocess.STDOUT,check=True)
  print('PASS_EXACT_STAGE',log,time.monotonic()-st,flush=True)
 include=os.environ.get('AS4_FLINT_INCLUDE',str(ROOT/'work/native_deps/usr/include'));library=os.environ.get('AS4_FLINT_LIBRARY','/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0')
 if Path(include).is_dir() and Path(library).is_file():flint_flags=['-I'+include,library,'-lgmp','-Wl,-rpath,'+str(Path(library).parent)]
 else:flint_flags=shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True))+['-lgmp']
 binaries={}
 for key,flags in [('prefix_native',[]),('integer_native',['-fopenmp'])]:
  binary=scratch/key;run(['g++','-std=c++17','-O2',*flags,ROOT/inp[key],*flint_flags,*(['-lz'] if key=='integer_native' else []),'-o',binary],key+'_compile.txt');binaries[key]=binary
 run([sys.executable,ROOT/inp['integer_controls'],binaries['integer_native'],scratch/'controls'],'integer_controls.txt');control=json.load(open(scratch/'controls/integer_rational_content_controls.json'));assert control['status']=='PASS_NATIVE_INTEGER_RATIONAL_CONTENT_AND_NONMINOR_NEGATIVE_CONTROLS'
 source=scratch/'fresh_original_ZZ.bin';run([sys.executable,ROOT/inp['source_exporter'],source],'fresh_source_export.txt');source_report=json.load(open(source.with_suffix('.source_report.json')));assert source_report['status']=='PASS_FRESH_ORIGINAL_ALL1665_SOURCES_TWO_TARGETS_INTEGER_DESCENT_NO_CACHES' and source_report['all_integer_coefficients']==628990
 selected=scratch/'fresh_selected.bin';prefix=scratch/'fresh_prefix';run([binaries['prefix_native'],source,prefix,'1800',ROOT/inp['pivots'],ROOT/inp['selection'],selected],'fresh_prefix.txt');prefix_report=json.load(open(str(prefix)+'_report.json'));assert prefix_report['status']=='PASS_FRESH_ALL828_QQ_PREFIX_EXPORTED_SELECTED304_SOURCES_AND_TWO_TARGETS' and prefix_report['exact_QQ_monomial_pivots']==828
 canonical=matrix_digest(selected);assert canonical==inp['selected_matrix_canonical_digest'],'Fresh exact selected matrix differs from the completed all-row run'
 if args.prepare_only:
  print('PREPARED_FRESH_EXACT_SELECTED_MATRIX_NOT_MEMBERSHIP_PROOF',selected,flush=True);return
 if args.reuse_pinned_row_certificate:
  bound=json.loads((ROOT/inp['completed_row_certificate']).read_text());assert bound['status']=='PASS_BOUND_COMPLETE_GLOBAL_INTEGER_TWO_TARGET_ALL494_ROWS';assert bound['rational_proposal_sha256']==inp['rational_proposal_sha256'] and bound['selected_matrix_canonical_digest']==canonical and bound['integer_verifier_source_sha256']==digest(ROOT/inp['integer_native']);rows=bound['native_report'];mode='PINNED_COMPLETED_LONG_ALLROW_RUN_WITH_FRESH_SOURCE_PREFIX_AND_CANONICAL_MATRIX_REPLAY'
 else:
  row_prefix=scratch/'exact_rows';run([binaries['integer_native'],selected,proposal,row_prefix,str(args.threads)],'exact_rows.txt');rows=json.load(open(str(row_prefix)+'.json'));mode='FRESH_COMPLETE_ALLROW_INTEGER_REPLAY'
 assert rows['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS' and rows['source_functions_per_target']==304 and rows['targets']==2 and rows['all_rows_checked']==494;assert [r['target_key'] for r in rows['records']]==[1666,1667] and all(r['all_rows_checked']==494 for r in rows['records']);assert digest(proposal)==proposal_before,'Proposal changed during verification'
 parent=json.loads((ROOT/inp['conditional_exhaustion_certificate']).read_text());assert parent['status']=='PASS_CONDITIONAL_GENERIC_FIRST_I_EXHAUSTION_TWELVE_AS_POINTS'
 report={'status':'PASS_UNCONDITIONAL_GENERIC_FIRST_I_NECESSITY_AND_EXHAUSTION_TWELVE_KOSZUL_AS_POINTS','input_sha256':digest(ip),'rational_proposal_sha256':proposal_before,'scope':inp['scope'],'fresh_original_source_and_descent':source_report,'fresh_all828_prefix':prefix_report,'selected_matrix_canonical_digest':canonical,'exact_integer_residual_verification':rows,'replay_mode':mode,'three_linear_conditions_unconditional_over_geometric_generic_field':True,'generic_original_Punit_candidate_scheme_reduced_length':12,'all_candidates_Koszul_AS':True,'full_graded_classes_per_fixed_generic_projection_and_Nak_sign':12,'each_graded_automorphism_group':'Gm','all_closed_coefficients_classified':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()

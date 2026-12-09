"""Allclosed t0 necessity: fresh original sources, exact rank certificate and cover.

Default replays the full integer-polynomial operation certificate.
--reuse-pinned-rank-certificate instead binds a completed exact operation chain
to a freshly reconstructed matrix; it still rechecks all generic target
identities, the integer resultant, finite cover and six-point minor norm.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,os,shlex,shutil,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_original_source import fresh_residual_sources
from first_I_tzero_rank_IO import export_integer_sources,matrix_digest
from first_I_tzero_target_memberships import verify_memberships
from first_I_tzero_exception_cover import verify as verify_cover
from first_I_tzero_split_minor import verify_split_minor
from first_I_tzero_rank_replay_controls import verify_controls
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_all_closed_three_linear_necessity'

def sha(path):
 with Path(path).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--reuse-pinned-rank-certificate',action='store_true');parser.add_argument('--work-dir',type=Path,default=ROOT/'work/tzero_allclosed_three_linear_replay');args=parser.parse_args();st=time.monotonic();os.chdir(ROOT)
 ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert sha(ROOT/path)==expected,('PIN_MISMATCH',path)
 scratch=args.work_dir.resolve();scratch.mkdir(parents=True,exist_ok=True)
 cols=fresh_residual_sources(ROOT);memberships=verify_memberships(ROOT,cols);matrix=scratch/'fresh_original_residual_ZZ.bin';export_integer_sources(cols,matrix);canonical=matrix_digest(matrix);assert canonical==inp['original_matrix_canonical_digest'];del cols
 cover_literal=json.loads(gzip.decompress((ROOT/inp['cover_literal']).read_bytes()));cover=verify_cover(ROOT,cover_literal);minor_literal=json.loads((ROOT/inp['minor_literal']).read_text());split=cover_literal['split_fiber'];assert minor_literal['prime']==split['prime'] and minor_literal['s']==split['s'];assert {(r['q'],r['x'],r['y'])for r in minor_literal['fibers']}=={(r['q'],r['x'],r['y'])for r in split['fibers']};minor=verify_split_minor(matrix,minor_literal)
 include=os.environ.get('AS4_FLINT_INCLUDE',str(ROOT/'work/native_deps/usr/include'));library=os.environ.get('AS4_FLINT_LIBRARY','/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0')
 if Path(include).is_dir()and Path(library).is_file():flags=['-I'+include,library,'-lgmp','-Wl,-rpath,'+str(Path(library).parent)]
 else:flags=shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True))+['-lgmp']
 binary=scratch/'exact_operation_replayer'
 with (scratch/'compile.txt').open('w')as log:subprocess.run(['g++','-std=c++17','-O2','-fopenmp',str(ROOT/inp['native_replayer']),*flags,'-lz','-o',str(binary)],stdout=log,stderr=subprocess.STDOUT,check=True)
 controls=verify_controls(binary,scratch/'controls');operations=scratch/'full_rank_operations.txt'
 with gzip.open(ROOT/inp['rank_operations'],'rb')as source,operations.open('wb')as target:shutil.copyfileobj(source,target)
 assert sha(operations)==inp['rank_operations_decompressed_sha256']
 with operations.open()as f:assert sum(line.startswith('PIVOT\t')for line in f)==78
 if args.reuse_pinned_rank_certificate:
  bound=json.loads((ROOT/inp['completed_rank_certificate']).read_text());assert bound['status']=='PASS_BOUND_COMPLETE_ALL344_TZERO_SOURCES_EXACT_GENERIC_RANK78';assert bound['original_matrix_canonical_digest']==canonical and bound['flattened_operations_sha256']==sha(operations);assert bound['final_replayer_source_sha256']==sha(ROOT/inp['native_replayer'])
  assert bound['prefix_replayer_source_sha256']==sha(ROOT/inp['prefix_replayer_source'])
  segments=bound['verified_segments'];assert len(segments)==2 and sum(r['report']['exact_generic_pivots']for r in segments)==78;remaining=344
  for segment in segments:
   r=segment['report'];assert r['initial_sources']==remaining;remaining=r['nonzero_residual_source_columns'];assert r['status']==('PASS_EXACT_PARTIAL_OPERATION_REPLAY_ONLY_NO_FULL_RANK_UPPER'if remaining else'PASS_EXACT_ALL_SOURCE_COLUMNS_ZERO_OPERATION_CERTIFICATE')
  assert remaining==0 and segments[-1]['report']['remaining_integer_terms']==0
  boundaries=bound['verified_boundary_equalities'];assert len(boundaries)==1 and all(a['all_integer_coefficients_equal']for a in boundaries);assert boundaries[0]['canonical_matrix']['columns']==110 and boundaries[0]['canonical_matrix']['integer_terms']==segments[0]['report']['remaining_integer_terms']==4256248;rank={'mode':'PINNED_COMPLETED_EXACT_CHAIN_BOUND_TO_FRESH_ORIGINAL_MATRIX','bound_certificate':bound}
 else:
  report=scratch/'full_rank_replay_report.json'
  with (scratch/'full_rank_replay.txt').open('w')as log:subprocess.run([str(binary),str(matrix),str(operations),str(report)],stdout=log,stderr=subprocess.STDOUT,check=True)
  r=json.loads(report.read_text());assert r['status']=='PASS_EXACT_ALL_SOURCE_COLUMNS_ZERO_OPERATION_CERTIFICATE'and r['initial_sources']==344 and r['exact_generic_pivots']==78 and r['nonzero_residual_source_columns']==r['remaining_integer_terms']==0;rank={'mode':'FRESH_COMPLETE_ALL344_INTEGER_POLYNOMIAL_OPERATION_REPLAY','report':r}
 report={'status':'PASS_ALL_CLOSED_FIRST_I_T_ZERO_PLANE_THREE_LINEAR_NECESSITY','input_sha256':sha(ip),'scope':inp['scope'],'original_matrix_canonical_digest':canonical,'fresh_generic_target_memberships':memberships,'exact_generic_source_rank':78,'rank_certificate':rank,'native_negative_and_incomplete_controls':controls,'finite_exception_cover':cover,'six_fiber_minor_norm':minor,'all_closed_tzero_three_linear_necessity_proved':True,'closed_AS_sufficiency_or_classification_proved':False,'full_AS4_classification':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

if __name__=='__main__':main()

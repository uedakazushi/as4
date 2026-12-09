from pathlib import Path
import json,runpy,struct,hashlib,subprocess,time
read=runpy.run_path('work/7671_fixed_GF_trace_codec_and_audit.py')['decode_trace'];A=read('/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_module_trace.bin.gz');P='2305843009213693723';prefix='/tmp/as4-research/7701_DAG_branch_check_p'+P;N=json.load(open('work/7694_exact_QQ_unprojected144_export_report.json'))
with open('work/7701_DAG_branch_native.txt','w')as f:
 subprocess.run(['work/7684_reduce_exact_fixed_QQ_matrix_to_GF','/tmp/as4-research/7694_exact_QQ_unprojected144_matrix.bin.gz',P,prefix,N['output_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True);R=json.load(open(prefix+'_report.json'));subprocess.run(['work/7667_fixed_GF_source_image_weak_popov',prefix+'_matrix.bin.gz',prefix+'_module',R['output_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True)
B=read(prefix+'_module_trace.bin.gz');assert len(A['nodes'])==len(B['nodes']);ha=hashlib.sha256();hb=hashlib.sha256()
for a,b in zip(A['nodes'],B['nodes']):
 assert a[:4]==b[:4],(a,b)
 ha.update(struct.pack('<IIII',*a[:4]));hb.update(struct.pack('<IIII',*b[:4]))
assert ha.digest()==hb.digest();r=dict(status='PASS_TWO_INDEPENDENT_MODULAR_RUNS_SAME_RATIONAL_OPERATION_BRANCH_STRUCTURE',primes=[A['prime'],B['prime']],operation_nodes=len(A['nodes']),structure_sha256=ha.hexdigest(),all_operation_types_predecessors_and_monomial_or_SF_indices_equal=True,scope='Structural rational-branch control only. Scalar coefficients differ by residue; no rational coefficient reconstruction or characteristic-zero identity asserted.');Path('work/7701_modular_operation_DAG_branch_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(A['nodes']),flush=True)

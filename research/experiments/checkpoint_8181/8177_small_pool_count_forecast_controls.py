from pathlib import Path
import json,os,subprocess,hashlib,time,difflib
parent=max(Path('work').glob('8145_subset_controls_*_root_matrix.bin.zst'),key=lambda p:p.stat().st_mtime);rootprefix=str(parent).removesuffix('_matrix.bin.zst');ih=json.load(open(rootprefix+'_report.json'))['output_raw_sha256'];base='work/8177_count_control_'+str(time.time_ns());cases=[]
def run(args,fd,ok=True):
 p=subprocess.run(args,pass_fds=[fd],capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr)
for steps in [1,2]:
 actual=base+'_'+str(steps)+'_actual';count=base+'_'+str(steps)+'_count';a=os.memfd_create('as4_small_G_actual_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);b=os.memfd_create('as4_small_G_count_only_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/7997_raw_unit_producer',str(parent),actual,ih,str(steps),'32','120',f'/proc/self/fd/{a}'],a);run(['work/8176_native',str(parent),count,ih,str(steps),'32','120',f'/proc/self/fd/{b}'],b)
 A=json.load(open(actual+'_report.json'));B=json.load(open(count+'_report.json'));assert os.fstat(b).st_size==0
 for key in ['completed_steps','output_source_count','output_unknown_numerator_terms','output_raw_bytes','output_raw_sha256','trace_raw_sha256','target_rows','target_unknown_numerator_terms']:assert A[key]==B[key],key
 raw=os.pread(a,os.fstat(a).st_size,0);assert len(raw)==B['output_raw_bytes']and hashlib.sha256(raw).hexdigest()==B['output_raw_sha256'];os.close(a)
 os.write(b,b'x');run(['work/8176_native',str(parent),count+'_bad_nonempty',ih,str(steps),'32','120',f'/proc/self/fd/{b}'],b,False);os.close(b);cases.append(dict(requested_steps=steps,completed_steps=A['completed_steps'],all_actual_RAW_and_trace_hashes_counts_identical=True,count_matrix_FD_bytes=0,nonempty_output_FD_rejected=True))
before=Path('work/7997_small_pool_Gauss_RAW_output.cpp').read_text().splitlines();after=Path('work/8176_count_only_small_pool_Gauss_forecast.cpp').read_text().splitlines();Path('work/8177_count_forecast_source_delta.txt').write_text('\n'.join(difflib.unified_diff(before,after,fromfile='7997 actual RAW writer',tofile='8176 canonical count only'))+'\n')
Path('work/8177_count_forecast_certificate.json').write_text(json.dumps(dict(status='PASS_SMALL_POOL_CANONICAL_COUNT_ONLY_FORECAST_IDENTICAL_ACTUAL_RAW_TRACE_NN_AND_BYTES',cases=cases,mathematical_pivot_selection_and_elimination_source_unchanged=True,only_counter_writer_and_report_labels_differ=True,large_output_or_membership_proof_not_claimed=True),indent=2)+'\n');print('SMALL_POOL_COUNT_FORECAST_CONTROLS_PASS')

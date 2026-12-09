from pathlib import Path
import gzip,struct,hashlib,subprocess,json,runpy
raw=bytearray(gzip.open('/tmp/as4-research/7668_localized_module_control_matrix.bin.gz','rb').read())
# Independent toy targets: T0, T1, and T1 again. Replace final constant 1 by x-1.
raw=raw[:-12]+struct.pack('<IQQ',2,1008,1)
sha=hashlib.sha256(raw).hexdigest();prefix='/tmp/as4-research/7674_positive_GF_witness_control';matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));solver='work/7667_fixed_GF_source_image_weak_popov';extract='work/7672_extract_fixed_GF_known_unit_witness'
q=subprocess.run([solver,matrix,prefix,sha],capture_output=True,text=True);assert q.returncode==0,q.stderr;r=json.load(open(prefix+'_report.json'));assert all(r['target_membership_over_localized_finite_field'])
q=subprocess.run([extract,prefix+'_trace.bin.gz',prefix,r['trace_raw_sha256'],sha],capture_output=True,text=True);Path('work/7674_control_extract_native.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr
verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];report=verify(matrix,prefix+'_witness.bin.gz');assert report['identities']==6
# Modify actual extracted witness numerator; full identity checker must reject.
w=bytearray(gzip.open(prefix+'_witness.bin.gz','rb').read());w[-8:]=struct.pack('<Q',(struct.unpack('<Q',w[-8:])[0]+1)%1009);bad=prefix+'_changed_witness.bin.gz';Path(bad).write_bytes(gzip.compress(w,mtime=0));rejected=False
try:verify(matrix,bad)
except AssertionError:rejected=True
assert rejected;report['actual_witness_coefficient_change_rejected']=True;report['independent_exact_target_formulas']=['(s1-s2/x)/(x-2)','s2/x','s2/x'];report['status']='PASS_SMALL_EXACT_SOURCE_WITNESS_EXTRACTION_AND_INDEPENDENT_IDENTITY_CONTROLS';Path('work/7674_GF_witness_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)

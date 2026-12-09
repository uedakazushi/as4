from pathlib import Path
import hashlib,json,subprocess,sys,time
started=time.monotonic();matrix,proposal,prefix=sys.argv[1:];positive=json.load(open(proposal.replace('_QQ_proposal.txt','_integer_rows.json')))if '_QQ_proposal.txt'in proposal else None
with open(prefix+'_generate.txt','w')as f:p=subprocess.run([sys.executable,'work/6462_fixed_actual_frame_and_negative.py','negative',matrix,prefix],stdout=f,stderr=subprocess.STDOUT)
assert p.returncode==0;metadata=json.load(open(prefix+'.json'));assert metadata['all_source_bytes_unchanged']
with open(prefix+'_checker.txt','w')as f:p=subprocess.run(['work/6099_curve_exact_integer_rows',prefix+'.bin',proposal,prefix+'_integer_rows','4'],stdout=f,stderr=subprocess.STDOUT)
log=Path(prefix+'_checker.txt').read_text();needle='ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(metadata['row']);assert p.returncode==1 and needle in log,(p.returncode,log[-400:])
metadata.update(status='PASS_REAL_EXISTING_NONMINOR_PLUS_ONE_REJECTED_SAME_WITNESS_ALL_SOURCE_BYTES_UNCHANGED',proposal_sha256=hashlib.sha256(Path(proposal).read_bytes()).hexdigest(),rejected_target=0,rejected_row=metadata['row'],checker_exit_code=p.returncode,seconds=time.monotonic()-started)
Path(prefix+'_checked.json').write_text(json.dumps(metadata,indent=2)+'\n');print(metadata['status'],metadata['rejected_row'],metadata['seconds'],flush=True)

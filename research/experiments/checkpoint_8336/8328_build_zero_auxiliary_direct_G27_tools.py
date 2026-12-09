"""Allow an existing source with an initially absent pivot entry in G27.
All subsequent unit, role, scalar, ZZ, output, hash and resource checks survive.
"""
from pathlib import Path
import subprocess,json,hashlib,time
pairs=[('8005_multi_source_unit_RAW_output.cpp','8328_plain_zero_aux_compound'),('8111_bounded_compressed_compound_Gauss_logical4.cpp','8328_compressed_zero_aux_compound'),('7958_codec_replay_restore_S21_multi_source_AXPY_unit_Gauss.cpp','8328_zero_aux_trace27_replay'),('8006_multi_source_trace27_RAW_restore.cpp','8328_zero_aux_trace27_RAW_restore'),('8111_materialize_trace27_compressed_logical4.cpp','8328_zero_aux_trace27_compressed_restore'),('8105_count_only_compound_Gauss_forecast.cpp','8328_zero_aux_compound_count')];records=[]
for old,new in pairs:
 p=Path('work')/old;s=p.read_text();needle='||!A.count(pr)';assert s.count(needle)==1
 changed=s.replace(needle,'');q=Path('work')/(new+'.cpp');q.write_text(changed)
 assert q.read_text().replace('if(!hasA||B.size()!=donors.size())','if(!hasA||B.size()!=donors.size()||!A.count(pr))').replace('if(!hasa||B.size()!=donors.size())','if(!hasa||B.size()!=donors.size()||!A.count(pr))')==s
 started=time.monotonic();args=['g++','-O2','-std=c++17','-I/workspace/as4-tools/flint-deps/root/usr/include',str(q),'/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0','-lgmp','-lz','-lzstd','-lcrypto','-Wl,-rpath,/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu','-o','work/'+new]
 with open('work/'+new+'_compile.txt','w')as log:subprocess.run(args,check=True,stdout=log,stderr=subprocess.STDOUT,timeout=90)
 records.append(dict(original=str(p),new=str(q),original_sha256=hashlib.sha256(s.encode()).hexdigest(),new_sha256=hashlib.sha256(changed.encode()).hexdigest(),only_change='Removed precondition that the existing actual source A already has a nonzero pivot row; all mathematical and resource checks unchanged',seconds=time.monotonic()-started));print('ZERO_AUX_DIRECT_G27_TOOL_BUILT',new,flush=True)
Path('work/8328_zero_aux_direct_G27_source_diff_certificate.json').write_text(json.dumps(dict(status='PASS_EXACT_SIX_SOURCE_DIFFS_ONLY_NONESSENTIAL_OLD_PIVOT_ENTRY_PRECONDITION_REMOVED',records=records,frozen_headers_changed=False,resource_limits_changed=False,actual_controls_pending=True),indent=2)+'\n')

from pathlib import Path
import json,os,subprocess,importlib
cache=importlib.import_module('8144_nested_candidate_pool_compressed_loader')
parent='work/8237_combined_cost_input.bin.gz';ops='work/8237_combined_cost_preview_accepted_ops.bin.gz';ref=json.load(open('work/8237_combined_cost_actual_E_report.json'));preview=json.load(open('work/8237_combined_cost_preview_report.json'))
ih=ref['input_raw_sha256'];oh=preview['accepted_ops_raw_sha256'];base='work/8254_source_E_compressed_control'
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr)
fd=cache.new_cache();run(['work/8254_native',parent,ops,base,ih,oh,f'/proc/self/fd/{fd}'],[fd]);r=json.load(open(base+'_report.json'))
for key in ['output_raw_sha256','output_RAW_bytes','output_NN','source_AXPY_summands']:assert r[key]==ref[key]
first=cache.seal_and_check(fd,r['output_raw_sha256'],r['output_RAW_bytes'],base+'_P_seal')
with cache.alias(fd)as child:run(['work/7978_source_E',parent,ops,child,base+'_V',ih,oh,r['output_raw_sha256'],'verify'],[fd])
os.close(fd);fd=cache.new_cache();run(['work/8111_materialize_E28_compressed_logical4',parent,ops,f'/proc/self/fd/{fd}',ih,oh,r['output_raw_sha256'],base+'_W.json'],[fd])
second=cache.seal_and_check(fd,r['output_raw_sha256'],r['output_RAW_bytes'],base+'_W_seal');assert second['compressed_sha256']==first['compressed_sha256'];os.close(fd)
bad=cache.new_cache();os.write(bad,b'x');run(['work/8254_native',parent,ops,base+'_nonempty',ih,oh,f'/proc/self/fd/{bad}'],[bad],False);os.close(bad)
source=Path('work/8014_protected_source_E_RAW_output.cpp').read_text();new=Path('work/8254_compressed_source_E_logical4.cpp').read_text();a=source.index('struct RawImageWriter{');b=source.index('\nvoid writecol',a)
assert source[:a]+'#include "8111_compressed_inherited_FD_writer_logical4.hpp"'+source[b:]==new.replace('count()>300','count()>180').replace('60M_768MiB_300sec','60M_768MiB_180sec')
Path('work/8254_compressed_source_E_certificate.json').write_text(json.dumps(dict(status='PASS_SOURCE_E_COMPRESSED_IO_IDENTICAL_PLAIN_RAW_COUNTS_HASH_AND_ALL_NATIVE_V_ACTUAL_CHILD_DELETE_W',arithmetic_and_roles_source_identical_to_8014=True,actual_large_source_E_not_yet_run=True,logical_limit_existing=4*1024**3,physical_limit_existing=1536*1024**2,NN_limit_unchanged=60_000_000,RSS_limit_unchanged_MiB=768,source_E_native_time_seconds=300,previous_plain_time_seconds=180,time_admission_reason='Measured 3.599GB logical input exceeds former plain2GB path; align with existing independent E replay/restoration 300sec bound',filled_output_FD_rejected=True),indent=2)+'\n');print('SOURCE_E_COMPRESSED_IO_CONTROLS_PASS')

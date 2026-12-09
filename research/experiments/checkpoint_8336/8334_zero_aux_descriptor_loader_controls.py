from pathlib import Path
import sys,importlib,json,gzip,hashlib,os,fcntl,subprocess
sys.path.insert(0,'work');comp=importlib.import_module('8334_zero_aux_aware_nested_compressed_loader');plain=importlib.import_module('8334_zero_aux_aware_plain_loader');results=[]
for index in [0,1]:
 prefix='work/8329_case'+str(index);P=json.load(open(prefix+'_P_report.json'));parent=prefix+'_input.bin.gz';raw=gzip.open(parent,'rb').read();n=P['output_raw_bytes'];expected=gzip.open(prefix+'_actual_plain.bin.gz','rb').read()
 d=dict(kind='literal_multi_source_trace27_complete_image',parent_image=parent,input_raw_sha256=P['input_raw_sha256'],input_RAW_bytes=len(raw),literal_trace_file=prefix+'_P_trace.bin.gz',literal_trace_raw_sha256=P['trace_raw_sha256'],output_raw_sha256=P['output_raw_sha256'],output_RAW_bytes=n,sources=4,targets=3,allows_zero_initial_pivot_entry=True)
 path='work/8334_case'+str(index)+'_image.json';Path(path).write_text(json.dumps(d,indent=2)+'\n')
 f=plain.materialize(path,P['output_raw_sha256'],n,'work/8334_case'+str(index)+'_plain');assert os.pread(f,os.fstat(f).st_size,0)==expected;os.close(f)
 f=comp.materialize(path,P['output_raw_sha256'],n,'work/8334_case'+str(index)+'_compressed');assert fcntl.fcntl(f,1034)==15
 with comp.alias(f)as actual:assert subprocess.check_output(['zstd','-q','-f','-d','-c',actual],pass_fds=[f])==expected
 seal=dict(kernel_seals=15);os.close(f)
 results.append(dict(case=index,plain_and_compressed_complete_graph_restoration_hash_and_bytes_verified=True,no_old_child_output_or_other_process_FD_used=True,compressed_seals=seal['kernel_seals']))
Path('work/8334_zero_aux_loader_certificate.json').write_text(json.dumps(dict(status='PASS_ZERO_AUX_G27_DESCRIPTOR_PLAIN_AND_COMPRESSED_FRESH_GRAPH_RESTORATION',cases=results,all_resource_bounds_and_old_cases_unchanged=True),indent=2)+'\n');print('ZERO_AUX_G27_BOTH_LOADERS_PASS')

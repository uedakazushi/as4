from pathlib import Path
import json,os,gzip,subprocess,hashlib
def run(args,fd):
 p=subprocess.run(args,pass_fds=[fd],capture_output=True,text=True,timeout=60);assert p.returncode==0,(args,p.stdout,p.stderr)
cases=[];old='/tmp/as4-research/7959_codec_multi_source_v2'
for count in [1,2,3]:
 parent=old+('_input.gz'if count==2 else'_extra'+str(count)+'_input.gz');ref=old if count==2 else old+'_extra'+str(count);r=json.load(open(ref+'_report.json'))
 raw=None
 for ext in ['_matrix.bin.zst','_matrix.bin.gz']:
  p=Path(ref+ext)
  if p.exists():raw=gzip.open(p,'rb').read()if p.read_bytes()[:2]==b'\x1f\x8b'else subprocess.check_output(['zstd','-q','-d','-c',str(p)]);break
 assert raw is not None
 fd=os.memfd_create('as4_owned_prefix_tiny_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/8260_native',parent,ref+'_trace.bin.gz',f'/proc/self/fd/{fd}','work/8260_tiny_'+str(count),r['input_raw_sha256'],r['trace_raw_sha256'],r['output_raw_sha256'],'restore'],fd)
 assert os.pread(fd,os.fstat(fd).st_size,0)==raw;os.close(fd);cases.append(dict(donors=count,full_tiny_RAW_equal_independent_verified_reference=True))
fd=os.memfd_create('as4_owned_prefix_hard_cap_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);run(['work/8260_cap_control_native',f'/proc/self/fd/{fd}'],fd);assert os.fstat(fd).st_size==256*1024**2
h=hashlib.sha256();ref=hashlib.sha256();os.lseek(fd,0,os.SEEK_SET)
for _ in range(256):h.update(os.read(fd,1048576));ref.update(b'A'*1048576)
assert h.hexdigest()==ref.hexdigest();os.close(fd)
source=Path('work/8111_materialize_trace27_compressed_logical4.cpp').read_text();new=Path('work/8260_materialize_G27_canonical_prefix_diagnostic.cpp').read_text();assert new==source.replace('#include "8111_compressed_inherited_FD_writer_logical4.hpp"','#include "8260_diagnostic_prefix_writer.hpp"')
Path('work/8260_canonical_prefix_diagnostic_certificate.json').write_text(json.dumps(dict(status='PASS_CANONICAL_DIAGNOSTIC_PREFIX_EXACT_THREE_FULL_TINY_REFERENCES_AND_HARD_256M_CAP',cases=cases,hard_256MiB_cap_exact=True,first_256MiB_exact_even_when_next_write_exceeds_cap=True,algebra_and_roles_unchanged=True,large_prefix_never_claimed_a_complete_matrix_or_module_proof=True),indent=2)+'\n');print('CANONICAL_PREFIX_DIAGNOSTIC_CONTROLS_PASS')

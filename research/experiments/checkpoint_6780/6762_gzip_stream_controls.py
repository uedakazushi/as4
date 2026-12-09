from pathlib import Path
import gzip,json,subprocess
exe='work/6761_gzip_unitizer_completion_prefix'
def run(source,prefix,weight=None):
 args=[exe,source,'work/'+prefix,'0'if prefix.endswith('roundtrip')or prefix.endswith('corrupted')else'20','-','compact-only']+([weight]if weight else[])
 with open('work/'+prefix+'.txt','w')as log:r=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
 return r
assert run('work/6757_toy_module_source.bin','6762_gzip_toy_base').returncode==0
assert gzip.decompress(Path('work/6762_gzip_toy_base_factorized.bin.gz').read_bytes())==Path('work/6757_uncompleted_toy_factorized.bin').read_bytes()
assert run('work/6757_toy_module_source.bin','6762_gzip_toy_completed','work/6757_toy_unitizer.txt').returncode==0
assert gzip.decompress(Path('work/6762_gzip_toy_completed_factorized.bin.gz').read_bytes())==Path('work/6757_completed_toy_factorized.bin').read_bytes()
assert run('work/6762_gzip_toy_completed_factorized.bin.gz','6762_gzip_toy_roundtrip').returncode==0
assert gzip.decompress(Path('work/6762_gzip_toy_roundtrip_factorized.bin.gz').read_bytes())==Path('work/6757_completed_toy_factorized.bin').read_bytes()
bad=bytearray(Path('work/6762_gzip_toy_completed_factorized.bin.gz').read_bytes());bad[-8]^=1;Path('work/6762_actual_corrupted_gzip.bin.gz').write_bytes(bad)
assert run('work/6762_actual_corrupted_gzip.bin.gz','6762_gzip_toy_corrupted').returncode!=0
r=dict(status='PASS_GZIP_PLAIN_INPUTS_ALL_ACTUAL_TOY_BYTES_COMPLETION_AND_ZERO_STEP_ROUNDTRIP_CORRUPTED_CRC_REJECTED',gzip_plain_read=True,ordinary_zero_unit_state_bytes_identical=True,completed_single_pivot_state_bytes_identical=True,actual_gzip_zero_step_roundtrip_bytes_identical=True,actual_compressed_stream_CRC_corruption_rejected=True,scope='Lossless stream codec controls only; not classification.')
Path('work/6762_gzip_stream_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])

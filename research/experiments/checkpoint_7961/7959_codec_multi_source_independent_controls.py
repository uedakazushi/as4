from pathlib import Path
import gzip,subprocess,io
original_open=gzip.open
def physical_open(path,mode='rb',*args,**kwargs):
 if mode=='rb' and Path(path).read_bytes()[:4]==bytes.fromhex('28b52ffd'):
  return io.BytesIO(subprocess.run(['zstd','-d','-c',str(path)],capture_output=True,check=True).stdout)
 return original_open(path,mode,*args,**kwargs)
gzip.open=physical_open
s=Path('work/7899_multi_source_AXPY_Gauss_independent_controls.py').read_text()
s=s.replace('/7899_multi_source_v3','/7959_codec_multi_source_v2')
s=s.replace('work/7897_stream_S21_multi_source_AXPY_unit_Gauss','work/7957_codec')
s=s.replace('work/7898_replay_restore_S21_multi_source_AXPY_unit_Gauss','work/7958_codec')
s=s.replace('_matrix.bin.gz','_matrix.bin.zst').replace('work/7899_multi_source_AXPY_Gauss_independent_control_certificate.json','work/7959_codec_independent_control_certificate.json')
s=s.replace("Path(prod+'.cpp')","next(Path('work').glob('7957_codec_*.cpp'))").replace("Path(ver+'.cpp')","next(Path('work').glob('7958_codec_*.cpp'))")
exec(compile(s,'7899_exact_controls_with_physical_codec_adapter','exec'))
encoded=Path(out).read_bytes()
for label,data in [('truncated_zstd',encoded[:-1]),('trailing_zstd',encoded+b'x'),('checksum_corrupt_zstd',encoded[:-1]+bytes([encoded[-1]^1]))]:
 p=base+'_'+label+'.zst';Path(p).write_bytes(data);run(output=p,name=label,ok=False);neg.append(label)
zinput=base+'_zstd_input.zst'
Path(zinput).write_bytes(subprocess.run(['zstd','-9','--long=27','--check','-c'],input=original_open(parent,'rb').read(),capture_output=True,check=True).stdout)
prefix=base+'_from_zstd_input'
subprocess.run([prod,zinput,scalar,prefix,isha,lsha,'10','16'],check=True)
rr=json.load(open(prefix+'_report.json'));assert rr['output_raw_sha256']==osha
subprocess.run([ver,zinput,prefix+'_trace.bin.gz',prefix+'_matrix.bin.zst',prefix+'_verify',isha,rr['trace_raw_sha256'],osha,'verify'],check=True)
p=Path('work/7959_codec_independent_control_certificate.json');cert=json.loads(p.read_text());cert.update(negative_controls=neg,zstd_input_and_output_independently_verified=True,zstd_checksum_truncation_and_trailing_bytes_rejected=True,codec_header_sha256=hashlib.sha256(Path('work/7956_zstd_gzip_physical_codec.hpp').read_bytes()).hexdigest());p.write_text(json.dumps(cert,indent=2)+'\n')

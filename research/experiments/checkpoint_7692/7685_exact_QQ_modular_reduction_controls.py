from pathlib import Path
import json,subprocess,gzip,hashlib,struct
prefix='/tmp/as4-research/7685_QQ_to_GF_control';parent='/tmp/as4-research/7682_exact_QQ_control_matrix.bin.gz';sha=hashlib.sha256(gzip.open(parent,'rb').read()).hexdigest();args=['work/7684_reduce_exact_fixed_QQ_matrix_to_GF',parent,'1009',prefix,sha];q=subprocess.run(args,capture_output=True,text=True);assert q.returncode==0,q.stderr
r=json.load(open(prefix+'_report.json'));expected=json.load(open('work/7664_positive_report.json'));assert r['output_raw_sha256']==expected['output_raw_sha256'];negative=[]
for name,n in [('wrong_SHA',0),('trailer_minus1',1),('trailer_minus8',8)]:
 a=args.copy();a[3]=prefix+'_'+name
 if n:
  path=prefix+'_'+name+'.gz';Path(path).write_bytes(Path(parent).read_bytes()[:-n]);a[1]=path
 else:a[4]='0'*64
 q=subprocess.run(a,capture_output=True,text=True);assert q.returncode!=0;negative.append(name)
a=args.copy();a[2]='1000';a[3]=prefix+'_composite';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode!=0;negative.append('composite_prime')
# Replace the first stored denominator by 1009: known location from independent AS4U_v5 codec.
raw=bytearray(gzip.open(parent,'rb').read());at=28+2*8+6*16+4+48;n=struct.unpack('<I',raw[at:at+4])[0];raw[at:at+4+n]=struct.pack('<I',4)+b'1009';path=prefix+'_bad_denominator.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0));a=args.copy();a[1]=path;a[3]=prefix+'_bad_denominator';a[4]=hashlib.sha256(raw).hexdigest();q=subprocess.run(a,capture_output=True,text=True);assert q.returncode!=0 and 'denominator' in q.stderr;negative.append('inadmissible_rational_denominator')
report=dict(status='PASS_QQ_TO_GF_REDUCTION_INDEPENDENT_DIRECT_GF_FULL_RAW_BYTE_EQUALITY_AND_REJECTIONS',small_matrix_cells=8,full_raw_sha256=r['output_raw_sha256'],negative_controls=negative,scope='Exact small fixture reduction only; actual whole matrix four-prime equality pending.');Path('work/7685_QQ_modular_reduction_control_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)

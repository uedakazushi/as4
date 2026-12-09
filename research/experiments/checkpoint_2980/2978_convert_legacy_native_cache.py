from pathlib import Path
import json,gzip,pickle,re,sys,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from exact_laurent_parameter_polynomial import LaurentParameterPolynomialSpace
from importlib.util import spec_from_file_location,module_from_spec
spec=spec_from_file_location("native_binary", "work/2977_native_polynomial_binary.py");codec=module_from_spec(spec);spec.loader.exec_module(codec)
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in range(12)]+['xi','eta']),ordering='lex');space=LaurentParameterPolynomialSpace(ctx,12);summary=json.loads(Path('work/2968_functional_quartic_module.json').read_text());count=summary['basis_count'];destination=Path('work/2978_native_basis602.binary.gz');temporary=Path(str(destination)+'.tmp');oldpath=Path('work/2968_functional_quartic_cache.json.gz');buffer='';processed=0;total_terms=0
with gzip.open(oldpath,'rt')as source,gzip.open(temporary,'wb',compresslevel=1)as target:
 while '"basis": ['not in buffer:
  part=source.read(1<<20);assert part;buffer+=part
 prefix,buffer=buffer.split('"basis": [',1);source_hash=re.search(r'"source_sha256"\s*:\s*"([0-9a-f]+)"',prefix).group(1);assert source_hash==summary['source_sha256'];header={'format':'AS4_NATIVE_INTEGER_POLYNOMIAL_CACHE_V1','source_sha256':source_hash,'basis_count':count,'summary':summary,'pending_count':0,'legacy_source':str(oldpath)};pickle.dump(header,target,protocol=5)
 for i in range(count):
  buffer=buffer.lstrip(' \n\r\t,')
  while not buffer or'}'not in buffer:
   part=source.read(1<<20);assert part;buffer+=part
  end=buffer.index('}')+1;record=json.loads(buffer[:end]);buffer=buffer[end:];assert set(record)=={'polynomial','xi_shift','eta_shift'}
  element=space.from_record(record);assert '{'not in record['polynomial']and'}'not in record['polynomial'];codec.dump_element(target,element,verify=True);processed+=1;total_terms+=len(element.p)
  if i%25==0:print('BINARY_COMMON_DENOMINATOR_CACHE_ROUNDTRIP_PASS',i,len(element.p),total_terms,time.monotonic()-st,flush=True);target.flush()
 buffer=buffer.lstrip(' \n\r\t,');assert buffer.startswith(']');tail=buffer[1:]+source.read();tail=tail.lstrip(' \n\r\t,');assert tail.startswith('"summary":');loaded=json.loads('{'+tail);assert loaded['summary']==summary
 pickle.dump({'completed_basis_records':processed,'all_polynomial_roundtrips_exact':True,'total_terms':total_terms},target,protocol=5)
temporary.replace(destination);report={'status':'PASS_STREAMED_COMMON_DENOMINATOR_BINARY_CACHE_ALL_EXACT_ROUNDTRIPS','basis_count':processed,'total_terms':total_terms,'legacy_gzip_bytes':oldpath.stat().st_size,'binary_gzip_bytes':destination.stat().st_size,'seconds':time.monotonic()-st};Path('work/2978_binary_cache_conversion.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)

from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
s=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');sel=json.loads(Path('work/3261_one_C49_cubic_source_selection_GF.json').read_text());good={r['C49_index']for r in sel['results']if all(r['individual_five_target_membership'])};reports=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 meta=pickle.load(st)
 for i in range(meta['basis_count']):
  pack,x,e,loc=pickle.load(st);p=codec.unpack_polynomial(pack,ctx)
  if i not in good:continue
  r={'C49_index':i,'terms':len(p),'parameter_total_degree':max(sum(m[-2:])for m in p.monoms()),'coefficient_height_bits':max(max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for c in p.coeffs())};reports.append(r)
reports.sort(key=lambda r:(r['terms']*(1+r['coefficient_height_bits']),r['parameter_total_degree']));print('ONE_CUBIC_TARGET_FIXERS_BY_COMPLEXITY',reports,flush=True);Path('work/3268_C49_single_block_size_diagnostics.json').write_text(json.dumps({'status':'GF_SOURCE_SELECTION_NATIVE_SIZE_AUDIT','candidates':reports,'seconds':time.monotonic()-s},indent=2,default=int)+'\n')

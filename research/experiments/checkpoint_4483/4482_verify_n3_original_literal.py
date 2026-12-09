from pathlib import Path
import sys,json,time,itertools,gzip
sys.path.insert(0,'work')
from importlib import import_module
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
fixed_sources=import_module('4481_fixed_formI_QQ_sources').fixed_sources;st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),ordering='lex');V=list(ctx.gens());data=fixed_sources(Path.cwd(),[fmpq(3),fmpq(3),fmpq(0)],ctx,V);zero=ctx.constant(0);one=ctx.constant(1);lit=json.load(open('work/4480_full_original_n3_PL_literal.json'));keys=lit['source_basis_keys'];sources={key:data['source'](key)for key in keys};print('FRESH_FIXED_QQ_SOURCES',len(sources),time.monotonic()-st,flush=True)
for rec in lit['records']:
 a=rec['target_key']-1665;acc=-data['P']*data['L'][a]
 for key,co in zip(keys,rec['coefficients']):
  if co!='0':acc+=fmpq(co)*sources[key]
 assert not acc,('FRESH_ORIGINAL_PL_REJECTED',a);assert acc+one;print('PASS_FRESH_ORIGINAL_QQ_PL',a,time.monotonic()-st,flush=True)
s=Path('work/4478_n3_threeL_unit_lift.txt').read_text().splitlines();assert not any(l.lstrip().startswith('?')or'ERROR_'in l for l in s) and 'PASS_LITERAL_THREEL_PONE_UNIT_IDENTITY'in s;coeff=s[s.index('UNIT_COEFFICIENTS_BEGIN')+1:s.index('UNIT_COEFFICIENTS_END')];assert len(coeff)==34;F=[data['pf'](tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2)];generators=data['Q']+F+data['L']+[data['P']-one];acc=-one;terms=[]
for i,(z,g)in enumerate(zip(coeff,generators)):
 p=fmpq_mpoly(z,ctx);acc+=p*g;terms.append(len(p.to_dict()))
 if i%5==0:print('UNIT_IDENTITY_PROGRESS',i,'acc_terms',len(acc.to_dict()),time.monotonic()-st,flush=True)
assert not acc;out={'status':'PASS_FRESH_ORIGINAL_N3_QQ_THREE_LINEAR_NECESSITY_AND_LITERAL_UNIT_IDENTITY','PL_source_basis_size':len(keys),'unit_coefficients':coeff,'unit_coefficient_term_counts':terms,'all_QQ_polynomial_coefficients_verified':True,'Pone_model_empty':True,'Punit_model_empty_by_homogeneous_cube_scaling':True,'seconds':time.monotonic()-st};Path('work/4482_n3_original_unit_literal.json.gz').write_bytes(gzip.compress((json.dumps(out,indent=2)+'\n').encode(),mtime=0));Path('work/4482_n3_original_unit_report.json').write_text(json.dumps({k:v for k,v in out.items()if k!='unit_coefficients'},indent=2)+'\n');print(out['status'],out['seconds'],flush=True)

import sys,json,time,hashlib
sys.path.insert(0,'code')
from pathlib import Path
prefix=Path('work/1791_native_PSS_residue_fast.py').read_text().split('P=pf(tuple(range(6)))',1)[0]
# Make the entire physical C matrix integral by a single nonzero rational scalar.
needle='@lru_cache(None)\ndef pf(ix):'
insert='''import math
numeric_scale=1
for row in C:
 for pp in row:
  for co in pp.to_dict().values():numeric_scale=math.lcm(numeric_scale,int(co.denominator))
C=[[pp*numeric_scale for pp in row] for row in C]
print(name,'INTEGER_C_SCALE',numeric_scale,flush=True)
'''
prefix=prefix.replace(needle,insert+needle);exec(prefix)
assert not allowed,'This initial module experiment uses the plain two-parameter chart.'
from scalar_quarter_nonreduced_211_cas import replay
P=pf(tuple(range(6)));sources=[pf(ix) for ix in combinations(range(12),8)];sources=[pp for pp in sources if pp];targets=[P*g for g in gens[:9]]
mons=sorted({mon[:9] for pp in sources+targets for mon in pp.to_dict()});mi={m:j for j,m in enumerate(mons)};pc=fmpq_mpoly_ctx.get(tuple(map(str,params)),ordering='lex')
def blocks(pp,degree):
 dd={}
 for mon,co in pp.to_dict().items():
  assert int(co.denominator)==1 and sum(mon[:9])==degree
  dd.setdefault(mon[:9],{})[mon[9:]]=co
 return dd
def vector(pp):
 dd=blocks(pp,4);output=['0']*len(mons)
 for wm,terms in dd.items():
  value=str(pc.from_dict(terms));assert '/' not in value
  output[mi[wm]]=value
 return '['+','.join(output)+']'
script='ring r=0,('+','.join(map(str,params))+'),(c,dp);short=0;option(redSB);\nmodule M='+','.join(vector(pp) for pp in sources)+';\nmodule T='+','.join(vector(pp) for pp in targets)+';\n'
script+='''module G=std(M);print("PARAM_MODULE_STD_DONE");module O=reduce(M,G);matrix ER=O;int i,j;for(i=1;i<=nrows(ER);i++){for(j=1;j<=ncols(ER);j++){if(ER[i,j]!=0){ERROR("Original module scalar");}}}print("RESIDUE_BEGIN");module RR;vector vv;matrix VV;poly pp;intvec ex;for(j=1;j<=9;j++){RR=reduce(module(T[j]),G);vv=RR[1];VV=vv;for(i=1;i<=nrows(VV);i++){pp=VV[i,1];while(pp!=0){ex=leadexp(pp);print(string(i)+","+string(j)+","+string(numerator(leadcoef(pp)))+","+string(denominator(leadcoef(pp)))+","+string(ex[1])+","+string(ex[2]));pp=pp-lead(pp);}}}print("RESIDUE_END");print("PARAMETER_MODULE_NORMAL_FORM_PASS");quit;\n'''
Path('work/1796_'+name+'_parameter_module.sing').write_text(script)
psdata=[[list(wm),[[list(pm),str(int(co.numerator)),str(int(co.denominator))] for pm,co in terms.items()]] for wm,terms in blocks(P,3).items()]
meta={'name':name,'parameters':list(map(str,params)),'inverted_parameters':[],'w_monomials':[list(m) for m in mons],'PS_coefficients':psdata,'numeric_C_scale':numeric_scale,'source_count':len(sources),'scope':'Exact parameter-module normal forms only; no regularity/exclusion conclusion yet.'}
Path('work/1796_'+name+'_parameter_module_input.json').write_text(json.dumps(meta,indent=2,default=int)+'\n');print(name,'MODULE_INPUT',len(sources),len(mons),'bytes',len(script),flush=True)
record=replay(script,name+'_parameter_module','scalar_quarter_onepoint_graph_discovery','PARAMETER_MODULE_NORMAL_FORM_PASS',timeout=240,return_stdout=True)
stdout=record.pop('stdout');Path('work/1796_'+name+'_parameter_module.stdout').write_text(stdout);meta['exact_CAS_reduction']=record;meta['status']='module_normal_forms_computed';Path('work/1796_'+name+'_parameter_module_result.json').write_text(json.dumps(meta,indent=2,default=int)+'\n');print(name,'MODULE_REDUCTION_PASS','output_bytes',len(stdout),flush=True)

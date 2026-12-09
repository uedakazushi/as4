import sys,json,math,subprocess
sys.path.insert(0,'code')
from pathlib import Path
ns={};exec(Path('work/1955_traceful_chi1_global_module.py').read_text().split('source=[group')[0],ns)
from scalar_quarter_nonreduced_211_cas import replay
raw=ns['raw'];targets=ns['target_polys'];indices=ns['target_indices'];mons=sorted({mon[:12] for pp in raw+targets for mon in pp.monoms()});mi={mon:j for j,mon in enumerate(mons)}

def vector_entries(pp):
 dd=pp.to_dict();den=1
 for co in dd.values():den=math.lcm(den,int(co.denominator))
 out={}
 for mon,co in dd.items():
  value=co*den;assert int(value.denominator)==1;out.setdefault(mi[mon[:12]],[]).append((mon[12],int(value.numerator)))
 def fmt(terms):
  text=''
  for power,value in sorted(terms,reverse=True):
   if not value:continue
   atom=str(abs(value)) if power==0 else ('' if abs(value)==1 else str(abs(value))+'*')+('t' if power==1 else 't^'+str(power))
   text+=('+' if value>0 else '-')+atom
  return text.lstrip('+') or '0'
 return {j:fmt(terms) for j,terms in out.items()},den
lines=['ring r=0,(t),(c,dp);',f'matrix A[{len(mons)}][{len(raw)}];'];scales=[]
for j,pp in enumerate(raw):
 entries,den=vector_entries(pp);scales.append(den)
 for i,co in entries.items():lines.append(f'A[{i+1},{j+1}]={co};')
lines+=['module M=A;kill A;',f'matrix B[{len(mons)}][{len(targets)}];'];target_scales=[]
for j,pp in enumerate(targets):
 entries,den=vector_entries(pp);target_scales.append(den)
 for i,co in entries.items():lines.append(f'B[{i+1},{j+1}]={co};')
lines+=['module T=B;kill B;module G=std(M);print("MODULE_GB_READY");matrix RI=matrix(reduce(M,G));for(int ii=1;ii<=nrows(RI);ii++){for(int jj=1;jj<=ncols(RI);jj++){if(RI[ii,jj]!=0){ERROR("Original source");}}}kill RI;',
 'poly f=t*(t-1)*(t+1);module R=reduce(T,G);int power;int allzero;matrix RM;for(power=0;power<=16;power++){RM=matrix(R);allzero=1;for(ii=1;ii<=nrows(RM);ii++){for(jj=1;jj<=ncols(RM);jj++){if(RM[ii,jj]!=0){allzero=0;}}}print("MODULE_POWER");print(power);if(allzero){break;}R=reduce(f*R,G);}',
 'print("MODULE_FINAL_POWER");print(power);RM=matrix(R);for(jj=1;jj<=ncols(RM);jj++){allzero=1;for(ii=1;ii<=nrows(RM);ii++){if(RM[ii,jj]!=0){allzero=0;}}if(allzero){print("MEMBER_COLUMN");print(jj);}}',
 'print("UNIVARIATE_LOCALIZED_MODULE_CAS_PASS");quit;']
script='\n'.join(lines)+'\n';Path('work/1962_univariate_module_source.sing').write_text(script);print('SOURCE_READY',len(mons),len(raw),'bytes',len(script),flush=True)
try:
 rec=replay(script,'traceful_chi1_univariate_module','scalar_quarter_Kronecker_samples_discovery','UNIVARIATE_LOCALIZED_MODULE_CAS_PASS',timeout=120,return_stdout=True);out=rec.pop('stdout');print(out,flush=True);rec.update({'target_indices':indices,'source_constant_scales':scales,'target_constant_scales':target_scales,'source_count':len(raw),'coefficient_components':len(mons),'stdout':out,'scope':'StrictQQ[t]polynomialmodulewithknownunitf=t(t²-1),exactcoordinatecoefficientmembershiponly;notfullASexclusionunlessallnecessarytargetsandrank6contradictionproved.'})
except Exception as error:
 rec={'unresolved':type(error).__name__+':'+str(error)[-500:]};print('MODULE_CAS_UNRESOLVED',rec,flush=True)
Path('work/1962_traceful_chi1_univariate_module_CAS.json').write_text(json.dumps(rec,indent=2)+'\n')

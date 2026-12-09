import sys,json,math
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
r=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in r['kernel']]);h=[1,-1,1,-1,-1,1,1,-1,-1,-1,-1,1];ch=[h[PAIRS[j][0]]*h[PAIRS[j][1]] for j in r['free_rows']];odd=[j for j,c in enumerate(ch) if c==-1];even=[j for j,c in enumerate(ch) if c==1];assert len(odd)==7
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert h[i]*h[j]==ch[col]
for j in even:N[:,j]=s.zeros(66,1)
data=native_pfaffians(N,(t,),());assert data['unit_denominator_exponents']==[0];raw=[pp for ix,pp in data['sources'] if pp];P=data['SS'];v=data['context'].gens();hvar=s.Symbol('h');variables=[s.Symbol('v'+str(j)) for j in odd]+[t,hvar]
def fmt(pp):
 dd=pp.to_dict();den=math.lcm(*[int(c.denominator) for c in dd.values()]);return str(pp*den)
polys={}
for pp in raw:
 co=next(iter(pp.to_dict().values()));monic=pp/co;polys[str(monic)]=pp
script='ring scalarQuarterRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in polys.values())+',h*t*('+fmt(P)+')-1;\n'
script+='ideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("SQUARED_FODD_GLOBAL_QQ_DISCOVERY_PASS");quit;\n'
Path('work/2093_squared_Fodd_global_CAS.sing').write_text(script);print('SQUARED_FODD_SOURCE',odd,even,len(polys),len(script),flush=True)
try:
 r=replay(script,'squared_Fodd_global_QQ','scalar_quarter_Kronecker_samples_discovery','SQUARED_FODD_GLOBAL_QQ_DISCOVERY_PASS',timeout=60,return_stdout=True);out=r.pop('stdout');r['computed_unit']='IS_UNIT' in out
 if not r['computed_unit']:r['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 print('SQUARED_FODD_GLOBAL_QQ_RESULT',r['computed_unit'],r.get('GB','')[-1200:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-600:]};print(r,flush=True)
r['scope']='EntireFoddsubspaceofq=c²+t*d²+a²,t!=0;rank6only,ASclaimonlyafterexactexclusion/analysis';Path('work/2093_squared_Fodd_global_CAS.json').write_text(json.dumps(r,indent=2)+'\n')

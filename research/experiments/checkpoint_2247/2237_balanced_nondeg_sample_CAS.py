import sys,json,itertools,math
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
records=[]
for name,vals in [('vzero',(0,0)),('vzero',(1,1)),('vone',(1,2,1,2))]:
 rec=json.load(open('work/2234_balanced_nondeg_'+name+'_compact.json'));par=s.symbols(' '.join(rec['parameters']),real=True);ll=dict(zip(rec['parameters'],par));N=s.Matrix([[s.sympify(co,locals=ll).subs(dict(zip(par,vals)))for co in row]for row in rec['kernel']]);dummy=s.Symbol('dummy',real=True);data=native_pfaffians(N,(dummy,),())
 def fmt(pp):
  if not pp:return'0'
  den=math.lcm(*[int(co.denominator)for co in pp.to_dict().values()]);return str(pp*den)
 raw=[data['pfaffian'](tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2)];P=data['SS'];key=name+'_'+'_'.join(map(str,vals));vs=['v'+str(j)for j in range(12)]+['h'];base='ring balancedSampleRing=CHAR,('+','.join(vs)+'),dp;\nideal I='+','.join(fmt(pp)for pp in raw if pp)+',h*('+fmt(P)+')-1;\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("IS_PROPER");}print("BALANCED_NONDEG_SAMPLE_CAS_DISCOVERY_PASS");quit;\n'
 for char,limit in [(1009,20),(0,40)]:
  print('SAMPLE_CAS_START',key,char,flush=True);script=base.replace('CHAR',str(char));Path('work/2237_'+key+'_'+str(char)+'.sing').write_text(script)
  try:
   rr=replay(script,'balanced_nondeg_'+key+'_'+str(char),'scalar_quarter_Kronecker_samples_discovery','BALANCED_NONDEG_SAMPLE_CAS_DISCOVERY_PASS',timeout=limit,return_stdout=True);txt=rr.pop('stdout');rr['unit']='IS_UNIT'in txt;rr['output']=txt;print('SAMPLE_CAS_RESULT',key,char,rr['unit'],flush=True)
  except Exception as er:rr={'status':'UNRESOLVED','reason':type(er).__name__+':'+str(er)[-250:]};print(rr,flush=True)
  rr['qchart']=key;rr['characteristic']=char;records.append(rr);Path('work/2237_balanced_nondeg_sample_CAS.json').write_text(json.dumps(records,indent=2)+'\n')
  if char and not rr.get('unit'):break

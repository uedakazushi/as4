import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_nonreduced_211_cas import replay
a,b,c,d=Y;cases=[('boundary11',c*d+a*b+a*c),('main10',c*c+d*d+a*b),('main01',c*c+d*d+a*c),('main11',c*c+d*d+a*b+a*c)];out=[]
for name,q in cases:
 D=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,q]);v=D['symbols'];h=s.Symbol('h');variables=list(v)+[h]
 def fmt(pp):return s.sstr(s.Poly(pp.as_expr() if hasattr(pp,'as_expr') else pp,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
 raw=[D['pfaffian_function'](tuple(range(6))+(j,k)) for j,k in itertools.combinations(range(6,12),2)];script='ring scalarQuarterRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in raw if pp)+','+fmt(h*D['SS_Pfaffian']-1)+';\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("DOUBLE_FINITE_SCHUR_DISCOVERY_PASS");quit;\n'
 Path(f'work/2144_double_{name}_Schur.sing').write_text(script);print('DOUBLE_FINITE_START',name,len(script),flush=True)
 try:
  r=replay(script,'double_'+name+'_Schur_QQ','scalar_quarter_Kronecker_samples_discovery','DOUBLE_FINITE_SCHUR_DISCOVERY_PASS',timeout=30,return_stdout=True);txt=r.pop('stdout');r['unit']='IS_UNIT' in txt;r['output']=txt;print('DOUBLE_FINITE_RESULT',name,txt[-2600:],flush=True)
 except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-300:]};print(r,flush=True)
 r['name']=name;out.append(r);Path('work/2144_double_finite_Schur_discovery.json').write_text(json.dumps(out,indent=2)+'\n')

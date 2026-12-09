import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
for name in ['C_sd_010','C_sc_w1']:
 r=json.loads(Path('work/350_'+name+'_pf.json').read_text());C=s.Matrix(r['Cr']);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.expand);print(name)
 print('H',list(map(lambda e:s.factor(s.sympify(e)),r['H'])))
 for j in range(11):print('COL',j,[(k,s.factor(e))for k,e in enumerate(F[:,j])if e])
 Path('work/350_'+name+'_rad.sing').write_text(Path('work/350_'+name+'_data.sing').read_text()+'ideal GG=std(I); ideal T=xi0,xi1,xi2,xi3,xi4,xi5,xi6;int j,e;for(j=1;j<=7;j++){for(e=1;e<=6;e++){if(reduce(T[j]^e,GG)==0){print("NIL "+string(j)+" "+string(e));break;}}} print("SAT"); ideal S=sat(I,H);S;quit;')
for name,sub in [('C_sb_010',{'z0':0}),('C_sb_000',{'z0':0}),('C_sd_110',{'z2':0,'z3':0})]:
 r=json.loads(Path('work/350_'+name+'_full.json').read_text());print(name,'direct square',all(s.sympify(h).subs(sub)==0 for h in r['H']))

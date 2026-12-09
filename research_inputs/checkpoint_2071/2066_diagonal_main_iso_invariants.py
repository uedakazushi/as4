import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_rankone_diagonal_main_native import build_model
D=build_model();K=D['K'];u,A,B,tau=D['u'],D['A'],D['B'],D['tau'];Delta=D['Delta'];H=D['H'];r=json.load(open('work/2065_diagonal_main_full_actions.json'));loc={'u':u,'A':A,'B':B};actions={x['action']:(K(s.sympify(x['Anew'],locals=loc)),K(s.sympify(x['Bnew'],locals=loc))) for x in r};report=[]
for name,(av,bv) in actions.items():
 tv=K(tau if name=='J' else 1/tau);dp=tv**3+tv*(av+bv)-av*bv;hp=av*bv+av+bv+tv*tv;ap=av+tv*tv;row={'action':name,'Delta_new':str(s.factor(K.to_sympy(dp))),'H_new':str(s.factor(K.to_sympy(hp))),'Aplus_new':str(s.factor(K.to_sympy(ap)))};report.append(row);print('MAIN_OPEN_DOMAIN_ACTION',row,flush=True)
J_A=actions['J'][0];num=s.factor(K.to_sympy(J_A-K(A)));print('J_FIXED_A_DIFF',num,flush=True);print('J_FIXED_MINUS',s.factor(num.subs(B,-tau)),flush=True)
Path('work/2066_diagonal_main_iso_invariants.json').write_text(json.dumps(report,indent=2)+'\n')

import json,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
x=s.symbols('x:12');v=s.symbols('v:15');r,t=s.symbols('r s');lv=dict(zip(map(str,v),v));lx=dict(zip(map(str,x),x));orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());forms=[]
for sign in(-1,1):forms+=json.loads(Path('work/1416_lambda3_Dzero_S2_Plinear_'+str(sign)+'_D9_report.json').read_text())['candidates']
su={v[0]:1,v[1]:r,v[6]:t,v[7]:-v[2]};image={q:s.expand(s.sympify(text,locals=lv).subs(su,simultaneous=True))for q,text in zip(x,orig['new_coordinates'])};polys=[s.factor(s.sympify(q,locals=lx).subs(image,simultaneous=True))for q in forms];odd=[v[j]for j in(2,3,4,5,8,9,10,13)];K=s.QQ.frac_field(r,t);M=s.Matrix([[s.diff(q,z)for z in odd]for q in polys]);assert(M*s.Matrix(odd)-s.Matrix(polys)).applyfunc(s.expand)==s.zeros(6,1);start=time.monotonic();E,piv=DM.from_Matrix(M).convert_to(K).rref(method='FF');EM=E.to_Matrix();basis=[s.factor(sum(EM[j,k]*odd[k]for k in range(8)))for j in range(len(piv))];print('D9_LINEAR_MODULE_RANK',len(piv),'PIVOTS',piv,'SECONDS',time.monotonic()-start,flush=True)
for j,q in enumerate(basis):print('D9_LINEAR_BASIS',j,q,flush=True)
Path('work/1419_lambda3_D9_linear_module_report.json').write_text(json.dumps({'scope':'QQ(r,s)necessarylinearconditionsfromsixfullQQidentities;denominatorboundariesstillopen','original_forms':list(map(str,polys)),'rank':len(piv),'pivot_original_indices':[list((2,3,4,5,8,9,10,13))[j]for j in piv],'basis':list(map(str,basis))},indent=2)+'\n')

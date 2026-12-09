import json,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,l=s.symbols('r ell');lv=dict(zip(map(str,v),v));lv['r']=r;data=json.loads(Path('work/1418_lambda3_onezero_rank4_data.json').read_text());B=[[s.sympify(q,locals=lv)for q in row]for row in data['radical_cross']];odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];out=[]
for name,lam in [('finite_generic',l),('plus',r),('minus',-r),('infinity',None)]:
 K=s.QQ.frac_field(r,l)if name=='finite_generic'else s.QQ.frac_field(r);lines=[B[1][j]-lam*B[0][j]if lam is not None else B[0][j]for j in range(6)];M=s.Matrix([[s.diff(q,x)for x in odd]for q in lines]);E,piv=DM.from_Matrix(M).convert_to(K).rref(method='FF');EM=E.to_Matrix();free=[j for j in range(9)if j not in piv];sol={str(odd[idx]):str(s.factor(-sum(EM[row,j]*odd[j]for j in free)))for row,idx in enumerate(piv)};print('ONEZERO_CROSS_ATLAS',name,'RANK',len(piv),'FREE',[str(odd[j])for j in free],flush=True)
 for key,q in sol.items():print('CROSS_SOL',key,q,flush=True)
 out.append({'case':name,'free':[str(odd[j])for j in free],'solutions':sol,'scope':'Genericcoefficientfield;denominatorboundariesneedchecking'})
Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').write_text(json.dumps({'cases':out},indent=2)+'\n')

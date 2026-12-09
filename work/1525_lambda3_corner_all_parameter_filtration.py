import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration,QuadraticFunctionField
u,t=s.symbols('u T');K=s.QQ_I.frac_field(u);F=QuadraticFunctionField(s.Poly(t*t-(8*u*u-2),t,domain=K));inp=json.loads(Path('work/1519_lambda3_corner_uniform_filtration_inputs.json').read_text());loc={'u':u,'T':t};old=[s.Matrix([s.sympify(text,locals=loc)for text in row])for row in inp['points']];keys=inp['point_indices'];points=[]
for key,point in zip(keys,old):
 if key in(4,5,7,8):
  scal=F.from_sympy(point[3]);point=s.Matrix([s.cancel(F.to_sympy(F.from_sympy(co)/scal))for co in point])
 points.append(point)
 print('DCHART_POINT',key,[str(s.factor(co))for co in point],flush=True)
spaces={}
for text,rows in inp['subspaces'].items():
 j=int(text)
 if j==0:spaces[j]=s.zeros(0,4);continue
 if j==inp['full']:spaces[j]=s.eye(4);continue
 new=[]
 for row in rows:
  vec=s.Matrix([s.sympify(c,locals=loc)for c in row]);idx=next(idx for idx,point in enumerate(old)if point==vec);new.append(list(points[idx]))
 spaces[j]=s.Matrix(new)
spaces[108]=s.Matrix([list(points[0]),list(points[5]),list(points[1])]);spaces[114]=s.Matrix([list(points[0]),list(points[5]),list(points[2])]);D=build_model(False,'simple3_lambda3');v=D['symbols'];data=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());su={v[int(key[1:])]:s.sympify(text,locals={'u':u})for key,text in data['values'].items()};C=D['matrix'].subs(su,simultaneous=True);W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);table={int(j):tuple(row)for j,row in inp['filtration'].items()};table[114]=(17,5,283);base=u*(4*u*u+1);fixture={'scope':'Proposedglobaldchartfiltration,onlyTbranchandtruePfzerosinverted','localization':str(base),'points':[[str(c)for c in p]for p in points],'subspaces':{j:[[str(c)for c in row]for row in S.tolist()]for j,S in spaces.items()},'filtration':table,'full':inp['full'],'L':'8*u^2-2'};Path('work/1525_lambda3_corner_all_parameter_filtration_inputs.json').write_text(json.dumps(fixture,indent=2)+'\n');report=certify_quadratic_cover_filtration(list(W),u,t,8*u*u-2,spaces,points,table,inp['full'],base,sample_n=1,sample_t=s.Integer(39),sample_prime=101,sample_i=10);Path('work/1525_lambda3_corner_all_parameter_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('CORNER_ALL_PARAMETER_FILTRATION_PASS',flush=True)

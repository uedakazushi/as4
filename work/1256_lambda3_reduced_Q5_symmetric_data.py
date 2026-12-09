import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];data=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());x=s.symbols('x:12');R,*rv=ring(list(x),s.QQ);locx={str(q):q for q in x};locv={str(q):q for q in v};free=data['free_original_indices'];V=[R.from_expr(s.sympify(q,locals=locx))for q in data['old_free_coordinates']];images=dict(zip(free,V));oldR=D['ring']
def transform(p):
 out=R.zero
 for mon,co in p.terms():
  pp=R(co)
  for j,e in enumerate(mon):
   if e:pp*=images[j]**e
  out+=pp
 return out
H=8*rv[0]*rv[1]*rv[2];rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());numerators={j:images[j]*H for j in free}
for name,p in rec['high_solutions'].items():
 expr=s.cancel(s.sympify(p,locals=locv)*8*v[0]*v[1]*v[6]);assert expr.as_numer_denom()[1]==1;numerators[int(name[1:])]=transform(oldR.from_expr(expr))
Q=[]
for name in('odd_quadratics','even_quadratics'):
 report=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text())
 for p in report['quadratic_polynomials']:
  pp=oldR.from_expr(s.sympify(p,locals=locv));out=R.zero
  for mon,co in pp.terms():
   term=R(co)
   for j,e in enumerate(mon):
    if e:term*=numerators[j]**e
   out+=term
  out=out.exquo(H);Q.append(out)
O=[images[2]+images[7],images[10]-images[8]/2,images[5]-images[4]/2];e2=O[0]*O[1]+O[1]*O[2]+O[2]*O[0];e3=O[0]*O[1]*O[2]
def act(p,a):
 dd={}
 for mon,co in p.terms():
  mm=[0]*12;sgn=1
  for j,e in enumerate(mon):mm[a['maps'][j]]+=e;sgn*=a['signs'][j]**e
  dd[tuple(mm)]=co*sgn
 return R.from_dict(dd)
for a in data['actions']:
 assert all(act(p,a)in O for p in O);assert act(e2,a)==e2 and act(e3,a)==e3
print('REDUCED_Q5',[{'degree':max(map(sum,p.monoms())),'odd_degrees':sorted({sum(m[3:])for m in p.monoms()}),'terms':len(p)}for p in Q],flush=True);print('OFFDIAGONAL_COLUMN_SUMS',list(map(str,O)),flush=True);report={'reduced_Q5':list(map(str,Q)),'Q5_denominator':'8*x0*x1*x2','O':list(map(str,O)),'e2':str(e2),'e3':str(e3),'Schur_constraints':data['Schur_constraints'],'actions':data['actions'],'source_note':'Q5 necessary by exactQQP-saturationcertificates;after substitutionH*Q arethegivenpolynomials,validonlowproduct!=0/P!=0.'};Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').write_text(json.dumps(report,indent=2)+'\n')

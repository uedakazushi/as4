import sys,json,re,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
name=sys.argv[1];u,z=s.symbols('u z');K=s.QQ.frac_field(u);data=json.loads(Path('work/1455_lambda3_onezero_curve_'+name+'_data.json').read_text());free=s.symbols(' '.join(data['free']));loc={str(q):q for q in[u,z]+list(free)};text=Path('work/1455_lambda3_onezero_curve_'+name+'.out').read_text();gs=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in text.splitlines()if re.match(r'G\[\d+\]=',line)];assert len(gs)==5;univ=[q for q in gs if not(q.free_symbols&set(free))];assert len(univ)==1;zp=s.Poly(univ[0],z,domain=K);assert set(zp.monoms())=={(2,),(0,)};Z2=K.from_sympy(s.cancel(-zp.coeff_monomial(1)/zp.coeff_monomial(z*z)));lines=[q for q in gs if q not in univ];M=DM.from_Matrix(s.Matrix([[s.diff(q,v)for v in free]for q in lines])).convert_to(K);rhs=DM.from_Matrix(s.Matrix([-s.diff(q,z)for q in lines])).convert_to(K);alpha=(M.inv()*rhs).to_list();alpha=[q[0]for q in alpha];print('CURVE_ODD_SCALE',name,'Z2',s.factor(K.to_sympy(Z2)),'COEFFS',[str(s.factor(K.to_sympy(q)))for q in alpha],flush=True);S,*_=ring(list(free),K)
def eval4(q,parity):
 out=K.zero
 for mon,co in q.terms():
  deg=sum(mon);assert deg%2==parity;term=co*Z2**((deg-parity)//2)
  for q,e in zip(alpha,mon):
   if e:term*=q**e
  out+=term
 return out
for q in data['constraints']:
 qq=S.from_expr(s.sympify(q,locals=loc))
 if qq:
  val=eval4(qq,max(map(sum,qq.monoms()))%2)
  if val:print('FAILED_INPUT_EQUATION',str(s.factor(K.to_sympy(val))),flush=True)
  assert not val
P=S.from_expr(s.sympify(data['P'],locals=loc));assert not(Z2*eval4(P,1)-K.one);print('CURVE_ALL_NECESSARY_EQ_AND_P_INVERSE_PASS',name,flush=True);sys.exit(0);D=build_model(False,'simple3_lambda3');v=D['symbols'];r,l=s.symbols('r ell');lv=dict(zip(map(str,v),v));lv.update({'r':r,'ell':l});rloc={'u':u};rf=s.sympify(data['r'],locals=rloc);lf=s.sympify(data['ell'],locals=rloc);lowmap={r:rf,l:lf};atlas=json.loads(Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').read_text())['cases'][0];amap=dict(zip(free,[K.to_sympy(q)for q in alpha]));values={0:K.zero,1:K.one,6:K.from_sympy(rf)};values.update({int(str(q)[1:]):a for q,a in zip(free,alpha)})
for key,q in atlas['solutions'].items():
 expr=s.sympify(q,locals=lv).subs(lowmap,simultaneous=True).subs(amap,simultaneous=True);values[int(key[1:])]=K.from_sympy(s.cancel(expr))
old=json.loads(Path('work/1418_lambda3_onezero_rank4_data.json').read_text());odd=[2,3,4,5,7,8,9,10,13];F=s.QQ.frac_field(r);RO,*_=ring([v[j]for j in odd],F)
for key,q in old['high_solutions'].items():
 out=K.zero
 for mon,co in RO.from_expr(s.sympify(q,locals=lv)).terms():
  deg=sum(mon);assert deg%2==0;term=K.from_sympy(s.cancel(F.to_sympy(co).subs(r,rf)))*Z2**(deg//2)
  for idx,e in zip(odd,mon):
   if e:term*=values[idx]**e
  out+=term
 values[int(key[1:])]=out
RC,*_=ring(list(v),s.QQ_I)
def evaluate(q,parity):
 out=K.zero
 for mon,co in q.terms():
  deg=sum(mon[j]for j in odd);assert deg%2==parity;term=K.convert(co,s.QQ_I)*Z2**((deg-parity)//2)
  for idx,e in enumerate(mon):
   if e:term*=values[idx]**e
  out+=term
 return out
RR=D['frame']*D['matrix'][:,:6];R=[]
for word in range(16):
 row=[];count=int(word//4==3)+int(word%4==3)
 for col in range(6):
  colpar=int(col>=3);parity=(count+colpar)%2;row.append(evaluate(RC.from_expr(s.expand(RR[word,col])),parity)*Z2**((parity-count-colpar)//2))
 R.append(row)
RM=DM.from_list(R,K);RR,piv=RM.transpose().rref();assert len(piv)==6;R=RR.to_list();relations=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in R];dims,stages=hilbert(relations,K,3);print('ONEZERO_CURVE_H_A3',name,dims,flush=True)
if dims[-1]==20:dims,stages=hilbert(relations,K,4);print('ONEZERO_CURVE_H_A4',name,dims,flush=True)
report={'scope':'ExactQQI(u)genericcurvefamily;allfinitelowdenominatorboundariesremainopen','curve':name,'r':str(rf),'ell':str(lf),'scale_squared':str(s.factor(K.to_sympy(Z2))),'odd_coordinates_over_scale':{str(v[j]):str(s.factor(K.to_sympy(values[j])))for j in odd},'high_coordinates':{str(v[j]):str(s.factor(K.to_sympy(values[j])))for j in(11,12,14)},'all_input_equations_and_P_inverse_checked':True,'H_A':dims,'stages':stages,'relations':[[str(K.to_sympy(c))for c in row]for row in R]};Path('work/1456_lambda3_onezero_curve_'+name+'_hilbert_report.json').write_text(json.dumps(report,indent=2)+'\n')

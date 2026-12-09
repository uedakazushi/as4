from pathlib import Path
import json,sys,sympy as sp,time
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
src=Path('work/3679_axis_filtration_setup.py').read_text();exec(compile(src[:src.index('prime=1009')],'generic_original_axis_relations','exec'))
from exact_multivariate_hilbert import hilbert
oldH,oldF=H,F;records=[]
for kval in[4,-4]:
 alpha_expr=sp.real_root(-2,3);generators=[sp.I,alpha_expr]if kval==4 else[sp.I,alpha_expr,sp.sqrt(47)];K=sp.QQ.algebraic_field(*generators);alpha=K.from_sympy(alpha_expr);ki=K.from_sympy(sp.I);fv=alpha if kval==4 else ki*K.from_sympy(sp.sqrt(47))*alpha/K.convert(17)
 def base_eval(c):
  def ev(q):return sum((K.convert(sp.Rational(str(co)))*alpha**int(m[0])for m,co in q.to_dict().items()),K.zero)
  de=ev(c.den);assert de;return(ev(c.real)+ki*ev(c.imag))/de
 def heval(c):return base_eval(c.a)+K.convert(kval)*base_eval(c.b)
 def feval(c):return heval(c.a)+fv*heval(c.b)
 assert alpha**3==K.convert(-2);assert fv*fv==heval(oldF.square)
 rr=[[feval(c)for c in row]for row in R];RM=DM(rr,(16,6),K);assert RM.rank()==6
 rels=[[(i,j,rr[4*i+j][k])for i in range(4)for j in range(4)if rr[4*i+j][k]]for k in range(6)];HD,rep=hilbert(rels,K,3);record={'k':kval,'field_degree':int(K.mod.degree()),'s':str(K.to_sympy(heval(ss))),'A_dimensions':HD,'degree3_report':rep};records.append(record);print('CLOSED_CHART_POLE_DEGREE3',record,flush=True)
Path('work/3743_chart_pole_closed_degree3.json').write_text(json.dumps({'status':'EXACT_CLOSED_GROWTH_DIAGNOSIS_NOT_POSITIVE_AS_PROOF','q':'-27/2','h_relation':'h³=-2','records':records},indent=2)+'\n')

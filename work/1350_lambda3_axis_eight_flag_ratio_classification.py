import sympy as s,json,time
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,t=s.symbols('r s');a=s.Symbol('a');U,V=s.symbols('U V');b,p,c,h,j=s.symbols('b p c h j');xx=[j,p,h,b,c];loc=dict(zip(map(str,v),v));K=s.QQ.frac_field(r,t);KK=s.QQ_I.frac_field(r,t);rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());axis={v[0]:1,v[1]:r,v[6]:t,v[2]:a*b,v[3]:a*p,v[4]:a*(2*c+1),v[5]:a*c,v[7]:-a*b,v[8]:2*a*h,v[9]:a*(h+j+c+s.Rational(1,4)),v[10]:a*h,v[13]:a*j};polys=[s.Poly(s.expand(s.sympify(q,locals=loc).subs(axis,simultaneous=True)),a,domain=s.QQ.frac_field(r,t,*xx))for q in rec['constraints']];gg=[q.coeff_monomial(a*a)for q in polys];cc=[q.coeff_monomial(1)for q in polys];assert all(q.degree()<=2 for q in polys);ci=next(i for i,x in enumerate(cc)if x!=0);pairs=[(1+2*(r-t)*b+4*j,-1+2*(r+t)*b-4*h-4*c),(2*r*h-(t-1)*p,r+2*r*j+2*r*c-(t+1)*p),((r-2*t+3)+4*(r+1)*(h+j)+4*(r-2*t+1)*c,(r+2*t-3)+4*(r-2*t-1)*h+4*(r+2*t-1)*j+4*(r-1)*c)];report=[];start=time.monotonic()
for flags in product((0,1),repeat=3):
 lines=[pairs[k][f]for k,f in enumerate(flags)];M=s.Matrix([[s.diff(q,x)for x in xx]+[q.subs(dict.fromkeys(xx,0))]for q in lines]);EE,piv=DM.from_Matrix(M).convert_to(K).rref();E=EE.to_Matrix();row={'flags':flags,'linear_pivots':piv,'linear_rank':len(piv)}
 if 5 in piv:
  row['status']='genericlinearunit';report.append(row);print('FLAG',flags,'LINEAR_UNIT',flush=True);continue
 free=[i for i in range(5)if i not in piv];assert len(free)==2;su={xx[free[0]]:U,xx[free[1]]:V}
 for k,idx in enumerate(piv):su[xx[idx]]=s.cancel(-E[k,5]-E[k,free[0]]*U-E[k,free[1]]*V)
 gs=[s.cancel(q.subs(su,simultaneous=True))for q in gg];conics=[s.cancel(cc[ci]*q-co*gs[ci])for q,co in zip(gs,cc)];conics=[q for q in conics if q!=0];print('FLAG',flags,'CONICS_READY',len(conics),'SECONDS',round(time.monotonic()-start,2),flush=True);GB=s.groebner(conics,U,V,order='lex',domain=KK);basis=[str(s.factor(q.as_expr(),extension=s.I))for q in GB.polys];row.update({'solutions_ratio':{str(k):str(v)for k,v in su.items()},'ratio_basis':basis,'zero_dimensional':GB.is_zero_dimensional,'a_squared':str(s.factor(-cc[ci]/gs[ci])),'scale_denominator_remainder':str(s.factor(GB.reduce(gs[ci])[1])),'status':'ratioGB'});univ=[q for q in GB.polys if not q.as_expr().has(U)]
 if univ and univ[0].degree(V)==2:row['discriminant']=str(s.factor(s.discriminant(univ[0].as_expr(),V),extension=s.I))
 print('FLAG',flags,'GB',basis,'SECONDS',round(time.monotonic()-start,2),flush=True);report.append(row);Path('work/1350_lambda3_axis_eight_flag_ratio_classification_report.json').write_text(json.dumps({'scope':'ConditionalaxisAactive,C=D=Ezero;genericr,sONLY,allpivotboundariesopen.','cases':report},indent=2)+'\n')
print('EIGHT_FLAG_GENERIC_RATIO_ENUMERATION_DONE',flush=True)

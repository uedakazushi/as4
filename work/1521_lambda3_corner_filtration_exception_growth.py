import sys,json,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
case=sys.argv[1];u=s.Symbol('u');a={'T0':s.Rational(1,2),'eight':s.I*s.sqrt(2)/4,'quartic':s.sqrt((1+s.I)/8)}[case];K=s.QQ_I if case=='T0'else s.QQ.algebraic_field(s.I,a);rec=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());rows=[]
for row in rec['relations']:
 rr=[]
 for text in row:rr.append(K.from_sympy(s.cancel(s.sympify(text,locals={'u':u}).subs(u,a))))
 rows.append(rr)
R=DM(rows,(6,16),K);E,piv=R.rref();assert len(piv)==6;rel=[[(word//4,word%4,c)for word,c in enumerate(row)if c]for row in E.to_list()];dims,stages=hilbert(rel,K,6);print('CORNER_EXCEPTION_H_A',case,dims,flush=True);N=R.nullspace().to_list();dual=[[(word//4,word%4,c)for word,c in enumerate(row)if c]for row in N];dd,ds=hilbert(dual,K,5);Path('work/1521_lambda3_corner_exception_'+case+'_growth_report.json').write_text(json.dumps({'scope':'Exactrepresentativeexception;allrootsneedexplicitGalois/dnegcoverage','case':case,'u':str(a),'H_A':dims,'H_dual':dd,'stages':stages,'dual_stages':ds},indent=2)+'\n')

"""One explicit AS-regular lambda3 candidate, with an exact Koszul filtration."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
ROOT=Path(__file__).resolve().parents[1];rec=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_special_candidate.json').read_text());D=build_model(True,'simple3_lambda3');v=D['symbols'];h=s.Symbol('h');L=s.sympify(rec['h_squared']);K=s.QQ_I;loc=dict(zip(map(str,v),v));loc['h']=h;su={loc[q]:s.sympify(p,locals=loc)for q,p in rec['coordinates'].items()}
assert set(su)==set(v) and L!=0 and [su[v[j]]for j in(0,1,6)]==[1,2,3]
def red(p):
 pp=s.Poly(s.expand(p),h,domain=K);return s.expand(sum(c*L**(m[0]//2)*h**(m[0]%2)for m,c in pp.terms()))
C=D['matrix'].subs(su,simultaneous=True).applyfunc(red);X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];A=C.extract(X,X);assert not any(p.has(h)for p in A);AI=DM.from_Matrix(A).convert_to(K).inv().to_Matrix();assert(A*AI-s.eye(6)).applyfunc(s.expand)==s.zeros(6);assert(C.extract(Y,Y)-C.extract(Y,X)*AI*C.extract(X,Y)).applyfunc(red)==s.zeros(6);P=red(D['pfaffian'].as_expr().subs(su,simultaneous=True));assert P!=0 and red(P*P)!=0;assert s.expand(P-P.coeff(h,1)*h)==0 and P.coeff(h,1)!=0
WW=(D['frame']*C*D['frame'].T).applyfunc(s.expand);W=s.zeros(16,16)
for row,col in product(range(16),repeat=2):
 count=sum(q==3 for q in(row//4,row%4,col//4,col%4));power=count%2;co=WW[row,col].coeff(h,power);assert s.expand(WW[row,col]-co*h**power)==0;W[row,col]=s.expand(co*L**((power-count)//2)/s.Integer(rec['generator_d_scale_denominator'])**count)
w=list(W)
for word in product(range(4),repeat=4):
 index=lambda q:sum(c*4**(3-j)for j,c in enumerate(q));assert s.expand(w[index(word)]+s.I*w[index(word[1:]+word[:1])])==0
E=DM.from_Matrix(W).convert_to(K);assert E.rank()==6;N=E.transpose().nullspace().to_Matrix();assert N.shape==(10,16);rels=[[(j//4,j%4,K.from_sympy(N[k,j]))for j in range(16)if N[k,j]!=0]for k in range(10)];dims,stages=hilbert(rels,K,5);assert dims==[1,4,6,4,1,0]
t=s.Symbol('T');n=s.Symbol('n');lp={'T':t};points=[s.Matrix([s.sympify(c,locals=lp)for c in row])for row in rec['points']];spaces={int(j):s.Matrix([[s.sympify(c,locals=lp)for c in row]for row in rows])if rows else s.zeros(0,4)for j,rows in rec['subspaces'].items()};table={int(j):tuple(row)for j,row in rec['filtration'].items()};fil=certify_quadratic_cover_filtration(w,n,t,s.sympify(rec['point_cover_square']),spaces,points,table,rec['full'],s.Integer(1),sample_n=0,sample_t=s.Integer(rec['sample_T']),sample_prime=rec['sample_prime'],sample_i=rec['sample_i']);report={'status':'PASS','scope':'Oneexplicitlambda3rank-sixcandidateisKoszulASregular4withH=(1-t)^(-4)andNakiI;notwholefamilyorclassification.','eta_squared':str(L),'original_coordinates':rec['coordinates'],'Schur_rank_six_all_roots':True,'PfSS':str(P),'twisted_cyclicity_all_256':True,'quadratic_dual_dimensions':dims,'quadratic_dual_stages':stages,'exact_filtration':fil,'proof_transfer':'QuadraticdualidentifiedwithfiniteapolarFrobeniusalgebrabyallrankanddimensionchecks;exactKoszulfiltration=>dualKoszul=>originalKoszulASregular4.','limitations':['No fullr,sfamilycoverage/regularity orisoAutclaim.','Finite-threecompletedcount30/31;globalclassification,independentaudit,andnoveltysearchopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_special_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:explicitlambda3candidateKoszulASregular4/NakiIbyexactconstantquadraticcoverfiltration',flush=True)

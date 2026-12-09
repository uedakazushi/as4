"""Exact QQ cubic column-sum obstruction on the whole nonzero-low-product locus."""
import json
from pathlib import Path
from functools import lru_cache
import sympy as s
import verify_scalar_quarter_finite_three_simple_lambda3_grassmann_reduction as base
from scalar_quarter_finite_three_simple_lambda3_relative import derive
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];data=derive(base.D,base.Q);R=data['ring'];v=data['variables'];Q=data['constraints'];P=data['Pnum'];O=data['O'];actions=data['actions'];rec=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_column_product_identity.json').read_text());assert rec['case']=='e3_D9'and rec['status']=='QQfullidentityPASS';target=P*O[0]*O[1]*O[2]
def actmon(m,a):
 mm=[0]*12;sgn=1
 for j,e in enumerate(m):mm[a['maps'][j]]+=e;sgn*=a['signs'][j]**e
 return tuple(mm),sgn

def act(p,a):
 dd={}
 for m,c in p.terms():mm,sgn=actmon(m,a);dd[mm]=c*sgn
 return R.from_dict(dd)
for a in actions:
 assert all(act(p,a)in O for p in O);assert act(P,a)==a['character_sign']*P
@lru_cache(maxsize=100000)
def canonical(m):
 ims=[(actmon(m,a),a['character_sign'])for a in actions];small=min(p[0][0]for p in ims);return small,sum(p[0][1]*p[1]for p in ims if p[0][0]==small)
def compressed(p):
 dd={}
 for m,c in p.terms():
  mm,w=canonical(m)
  if w:dd[mm]=dd.get(mm,R.domain.zero)+c*w
 return R.from_dict(dd)
def projection(p):
 out=R.zero
 for a in actions:out+=a['character_sign']*act(p,a)
 return out

def rawsource(lab):
 p=Q[lab['constraint']]
 for j in lab['multiplier']:p*=v[j]
 return p
labels=rec['source_labels'];sources=[compressed(rawsource(lab)).quo_ground(R.domain.convert(s.Rational(lab['scale'])))for lab in labels];ct=compressed(target).quo_ground(R.domain(6));assert verify_polynomial_span(sources,[ct],rec['exact_certificate']);print('COLUMN_PRODUCT_COMPRESSED_QQ_PASS',flush=True);answer=R.zero
for item in rec['exact_certificate']['identities'][0]:
 lab=labels[item['source']];answer+=R.domain.convert(s.Rational(item['coefficient']))*projection(rawsource(lab)).quo_ground(R.domain.convert(s.Rational(lab['scale'])))
assert answer==target;report={'status':'PASS','scope':'Alllambda111rank-sixtopswithPfSS!=0andv0*v1*v6!=0satisfy(v2+v7)(v8−2v10)(v4−2v5)=0;S3normalizesto v7=-v2.','proof':'ExactQQidentity Pnum*Oa*Ob*Oc=sumQQ*signReynolds(Schur_num*monomial,reducedQ5*monomial). Allsourceequationsnecessaryonthislocus.','low_block_Pfaffian':'v0*v1*v6/2','high_eliminated':['v11','v12','v14'],'relative_constraints':12,'column_sums':list(map(str,O)),'full_QQ_identity_verified':True,'limitations':['Lowproductzero andremainingrelativequadraticclassification/regularity/fullisoAutareopen.','Finite-threecompletedcountremains30/31;globalclassification,independentaudit,andnoveltysearchremainopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_column_product_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholelowproductopenlambda3cubiccolumnobstructionandS3onecolumnzeroatlas',flush=True)

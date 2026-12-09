"""All 792 five-weight supports: exact global parameter unit identities."""
import json,re
from fractions import Fraction
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1];base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS'
z=s.symbols('z0:18');h,g=s.symbols('h g');N=s.Matrix([[s.sympify(v)for v in row]for row in base['kernel']]);C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),combinations(range(12),2)):C[j,k]=val;C[k,j]=-val
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([a for a in range(6)if a not in[j,k]]);adj[k,j]=-adj[j,k]
B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand);vs=[z[j]for j in[4,5,8,10,11,14]];weights=[tuple(w)for w in base['weights']];lookup={w:j for j,w in enumerate(weights)};seen=set()
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_six_weights_nontriangle_witness.json').read_text())
def parse_expanded(expr,PR,variables):
 names={str(v):j for j,v in enumerate(variables)};terms={}
 for term in re.findall(r'[+-]?[^+-]+',expr.replace(' ','')):
  co=Fraction(1);powers=[0]*len(variables)
  if term.startswith('-'):co=-co;term=term[1:]
  elif term.startswith('+'):term=term[1:]
  for factor in term.split('*'):
   if '^'in factor:name,exp=factor.split('^');powers[names[name]]+=int(exp)
   elif factor in names:powers[names[factor]]+=1
   else:co*=Fraction(factor.strip('()'))
  mon=tuple(powers);terms[mon]=terms.get(mon,PR.domain.zero)+PR.domain(co.numerator,co.denominator)
 return PR.from_dict(terms)
for rec in proof['records']:
 rep=rec['representative'];assert len(rep)==6;basis=[rep[k]for k in s.Matrix([weights[j]for j in rep]).T.rref()[1]];assert basis==rec['basis'];pars=[z[j]for j in rep if j not in basis];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in basis});sub.update({zz:zz for zz in pars+vs});actual=[s.expand(4*E[j,k].subs(sub))for j,k in combinations(range(6),2)];actual=[e for e in actual if e!=0];pv=s.expand(p.subs(sub));variables0=vs+pars;PP=s.Poly(pv,*variables0);units=pars+[v for v in vs if min(ex[variables0.index(v)]for ex,co in PP.terms())>0];reduced=[]
 for e in actual:
  poly=s.Poly(e,*variables0);mon=s.prod(v**min(ex[variables0.index(v)]for ex,co in poly.terms())for v in units);reduced.append(s.cancel(e/mon))
 actual=reduced+[h*pv-1,g*s.prod(pars)-1];variables=vs+pars+[h,g];PR,*_=ring(variables,s.QQ);ns={str(v):v for v in variables};pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
 assert [pol(str(v))for v in actual]==list(map(pol,rec['generators']))
 qq=list(map(pol,rec['generators']));ll=[parse_expanded(e,PR,variables)for e in rec['lift']];assert len(qq)==len(ll)and sum(a*b for a,b in zip(qq,ll))==PR.one
 orbit={tuple(sorted(lookup[tuple(weights[j][pp[k]]for k in range(4))]for j in rep))for pp in permutations(range(4))};assert not seen&orbit;seen|=orbit
 print('EXACT_UNIT_PASS',rec['case'],flush=True)
ri=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];excluded=(0,1,7,12,16,17);exorbit={tuple(sorted(lookup[tuple(weights[j][pp[k]]for k in range(4))]for j in excluded))for pp in permutations(range(4))};assert seen==set(combinations(ri,6))-exorbit and len(seen)==920 and len(proof['records'])==47
assert json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_four_weights_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written;independent audit pending;novelty unsearched','scope':'Scalar +/-i,c0,four independent base points,exactly six repeated multidegrees,excluding the complete directed triangle orbit.','six_weight_supports_excluded':920,'support_orbits_excluded':47,'remaining_orbit':list(excluded),'remaining_supports':len(exorbit),'method':'47 exact rational polynomial unit identities;all nonzero parameters and Pfaffian inverted.','limitations':['The complete directed triangle orbit and seven or more repeated weights are not classified.','Other base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_six_weights_nontriangle_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all920 nontriangle six-weight supports,47 exact global unit identities')

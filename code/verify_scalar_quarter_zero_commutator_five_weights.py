"""All 792 five-weight supports: exact global parameter unit identities."""
import json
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
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_five_weights_witness.json').read_text())
for rec in proof['records']:
 rep=rec['representative'];assert len(rep)==5;basis=[rep[k]for k in s.Matrix([weights[j]for j in rep]).T.rref()[1]];assert basis==rec['basis'];pars=[z[j]for j in rep if j not in basis];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in basis});sub.update({zz:zz for zz in pars+vs});actual=[s.expand(4*E[j,k].subs(sub))for j,k in combinations(range(6),2)];actual=[e for e in actual if e!=0];pv=s.expand(p.subs(sub));variables0=vs+pars;PP=s.Poly(pv,*variables0);units=pars+[v for v in vs if min(ex[variables0.index(v)]for ex,co in PP.terms())>0];reduced=[]
 for e in actual:
  poly=s.Poly(e,*variables0);mon=s.prod(v**min(ex[variables0.index(v)]for ex,co in poly.terms())for v in units);reduced.append(s.cancel(e/mon))
 actual=reduced+[h*pv-1,g*s.prod(pars)-1];variables=vs+pars+[h,g];PR,*_=ring(variables,s.QQ);ns={str(v):v for v in variables};pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
 assert [pol(str(v))for v in actual]==list(map(pol,rec['generators']))
 qq=list(map(pol,rec['generators']));ll=list(map(pol,rec['lift']));assert len(qq)==len(ll)and sum(a*b for a,b in zip(qq,ll))==PR.one
 orbit={tuple(sorted(lookup[tuple(weights[j][pp[k]]for k in range(4))]for j in rep))for pp in permutations(range(4))};assert not seen&orbit;seen|=orbit
 print('EXACT_UNIT_PASS',rec['case'],flush=True)
ri=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];assert seen==set(combinations(ri,5))and len(seen)==792 and len(proof['records'])==38
assert json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_four_weights_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written;independent audit pending;novelty unsearched','scope':'Scalar Nakayama +/-i,c0,four independent base points,at most five repeated multidegrees.','five_weight_supports':792,'support_orbits':38,'exact_unit_identities':38,'method':'Independent weight normalization,all remaining parameters nonzero via inverse product;inverse Pfaffian;every unit identity expanded over Q.','conclusion':'Exactly five repeated multidegrees impossible;at most five classified by scalar quantum,B_m,H_alpha.','limitations':['Six or more repeated weights,other base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_five_weights_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all792 five-weight supports,38 exact global unit identities;at-most-five classification')

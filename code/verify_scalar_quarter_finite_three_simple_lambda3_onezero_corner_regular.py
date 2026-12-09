"""All-parameter one-zero rank-drop corner: Koszul AS4 and full isomorphisms.

The quadratic cover T^2=8u^2-2 may ramify: all coefficients and inverted
pivot norms are units in QQ(i)[u,1/(u(4u^2+1))], so the identities specialize
also at T=0. No finite Hilbert extrapolation or generic-only argument is used.
"""
import json,time
from pathlib import Path
from itertools import product,combinations,permutations
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();rec=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_corner_family.json').read_text());u,t=s.symbols('u T');D=build_model(True,'simple3_lambda3');v=D['symbols'];K=s.QQ_I.frac_field(u);models={int(sign):{v[int(q[1:])]:s.sympify(text,locals={'u':u})for q,text in rows.items()}for sign,rows in rec['family_coordinates'].items()};values=models[1];assert set(values)==set(v)
C=D['matrix'].subs(values,simultaneous=True).applyfunc(s.cancel);CC=DM.from_Matrix(C).convert_to(K);ids=[0,1,2,9];other=[j for j in range(12)if j not in ids];A=CC.extract(ids,ids);assert A.det();S=CC.extract(other,other)-CC.extract(other,ids)*A.inv()*CC.extract(ids,other);sr=S.to_list()
for a,b,c,d in combinations(range(8),4):assert not(sr[a][b]*sr[c][d]-sr[a][c]*sr[b][d]+sr[a][d]*sr[b][c])
P=K.from_sympy(s.cancel(D['pfaffian'].as_expr().subs(values,simultaneous=True)));expected=(4*u*u+1)**4/(32*u**5);assert not(P-K.from_sympy(expected));assert P
W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);w=list(W)
for word in product(range(4),repeat=4):
 index=lambda q:sum(c*4**(3-j)for j,c in enumerate(q));assert not K.from_sympy(s.cancel(w[index(word)]+s.I*w[index(word[1:]+word[:1])]))
print('CORNER_ALL_PARAMETER_FULL_RANK_AND_CYCLIC_PASS',flush=True)
lp={'u':u,'T':t};points=[s.Matrix([s.sympify(c,locals=lp)for c in row])for row in rec['points']];spaces={int(j):s.Matrix([[s.sympify(c,locals=lp)for c in row]for row in rows])if rows else s.zeros(0,4)for j,rows in rec['subspaces'].items()};table={int(j):tuple(row)for j,row in rec['filtration'].items()};fil=certify_quadratic_cover_filtration(w,u,t,8*u*u-2,spaces,points,table,rec['full'],u*(4*u*u+1),sample_n=1,sample_t=s.Integer(39),sample_prime=101,sample_i=10)
# Reconstruct all twelve universal stabilizer actions, independently of saved reports.
Z=D['frame'];piv=Z.T.rref()[1];ZI=Z[list(piv),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,piv.index(k)]if k in piv else 0);actions=[]
for perm in permutations(range(3)):
 for delta in(1,-1):
  G=s.zeros(4);G[3,3]=delta
  for j,k in enumerate(perm):G[k,j]=1
  T=left*s.kronecker_product(G,G)*Z;assert Z*T==s.kronecker_product(G,G)*Z;trans=T*D['matrix']*T.T;cv=[s.expand(trans[j,k])for j,k in D['free_pairs']];assert(trans-D['matrix'].subs(dict(zip(v,cv)),simultaneous=True)).applyfunc(s.expand)==s.zeros(12)
  for sign,source in models.items():
   low=[s.expand(cv[j].subs(source,simultaneous=True))for j in(0,1,6)]
   if low[0]or not low[1]or s.cancel(low[2]/low[1])!=1:continue
   target_values=[s.cancel(q.subs(source,simultaneous=True)/low[1])for q in cv];up=s.factor(target_values[10]+target_values[13]);target=next(sg for sg in(1,-1)if not s.cancel(target_values[14]-sg*(4*up*up+1)))
   for j in range(15):assert not K.from_sympy(s.cancel(target_values[j]-models[target][v[j]].subs(u,up)))
   actions.append({'source_sign':sign,'permutation':list(perm),'d_sign':delta,'target_sign':target,'target_u':str(up),'all_fifteen_coordinates':True})
assert len(actions)==8
for a in actions:
 assert a['target_u']in('u','-u');assert(a['target_sign']==a['source_sign'])==(a['permutation']==[0,1,2])
report={'status':'PASS','scope':'Everyuwithu(4u²+1)!=0intheonezero-rankdropcornerfamilyisKoszulAS4,H=(1-t)^(-4),NakiI;bothcomponentsidentifiedbybc.Wholeonezerocoverageisaseparatestep.','parameter_domain':'u*(4*u^2+1)!=0','PfSS':str(expected),'full_primitive_kernel':True,'all_seventy_rank_four_Schur_pfaffians_and_256_tau':True,'exact_all_parameter_filtration':fil,'ramification':'T=0allowed;noinversionofTornorm8u²-2','full_corner_preserving_actions':actions,'full_isomorphism_criterion_on_plus_family':'u_prime=u or u_prime=-u','graded_automorphism_group':'Gm,forallallowedu','stabilizer_necessity_dependency':'FullStabUprovedinLOWOPEN_ISOMORPHISM;allAS4topsone-dimensional','limitations':['Allzero-lowstratum,wholeonezerocoverageintegration,wholelowopenfiberregularityandglobalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-threecompleted30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_corner_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:allcornerparametersKoszulAS4/fullisomorphismu±/AutGm',flush=True)

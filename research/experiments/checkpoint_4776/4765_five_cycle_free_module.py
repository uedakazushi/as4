from pathlib import Path
import sympy as s,json,time
import itertools
st=time.monotonic();c,d,e,u,v=s.symbols('c d e u v');a=2*u-v+c+2*d+3*e;b=v-u-2*c-3*d-4*e;relations=[a*c,a*d,b*d,b*e,c*e];domain=s.QQ.frac_field(u,v);G=s.groebner(relations,c,d,e,order='grevlex',domain=domain);polys=[]
for p in G.polys:
 q=p.as_expr();assert all(s.denom(s.cancel(co)).free_symbols==set() for co in p.coeffs());polys.append(str(q));print(q,flush=True)
membership=[]
allvars=[c,d,e,u,v]
for index,p in enumerate(G.polys):
 target=s.Poly(p.as_expr(),*allvars);degree=target.total_degree();weights=[s.Integer(1)] if degree==2 else allvars;terms=[s.expand(a*b) for a in relations for b in weights];monomials=sorted(set(target.monoms()).union(*(s.Poly(a,*allvars).monoms() for a in terms)));AA=s.Matrix([[s.Poly(a,*allvars).coeff_monomial(mon) for a in terms] for mon in monomials]);bb=s.Matrix([target.coeff_monomial(mon) for mon in monomials]);sol,free=AA.gauss_jordan_solve(bb);sol=sol.subs({a:0 for a in free});assert s.expand(sum((sol[k]*terms[k] for k in range(len(terms))),s.Integer(0))-p.as_expr())==0;membership.append([str(sum((sol[i*len(weights)+j]*weights[j] for j in range(len(weights))),s.Integer(0))) for i in range(5)])
for i,j in itertools.combinations(range(len(G.polys)),2):
 P,Q=G.polys[i],G.polys[j];aa=P.LM(order=G.order).exponents;bb=Q.LM(order=G.order).exponents;ex=tuple(max(a,b) for a,b in zip(aa,bb));ma=s.prod(w**(k-a) for w,k,a in zip([c,d,e],ex,aa));mb=s.prod(w**(k-b) for w,k,b in zip([c,d,e],ex,bb));quot,rem=G.reduce(s.expand(ma*P.as_expr()-mb*Q.as_expr()));assert rem==0 and all(not s.denom(s.cancel(co)).free_symbols for q in quot for co in s.Poly(q,c,d,e).coeffs())
for a in relations:assert G.reduce(s.expand(a))[1]==0
mons=[p.monoms()[0] for p in G.polys] # Poly monoms default lex; use ordered leading terms explicitly below.
leading=[tuple(p.LM(order=G.order).exponents) for p in G.polys];standard=[]
import itertools
for degree in range(8):
 for w in itertools.combinations_with_replacement(range(3),degree):
  ex=tuple(w.count(i) for i in range(3))
  if not any(all(ex[i]>=a[i] for i in range(3)) for a in leading):standard.append(ex)
assert len(standard)==5 and sorted(sum(ex) for ex in standard)==[0,1,1,1,2]
# All coefficients lie in QQ[u,v] and all leading coefficients equal1: the Buchberger reductions over the fraction field already take place over QQ[u,v].
assert all(p.LC(order=G.order)==1 for p in G.polys)
report={'status':'PASS_FIVE_CYCLE_MONOMIAL_RING_FINITE_FREE_RANK_FIVE_OVER_TWO_LINEAR_PARAMETERS','cycle_variables':['a','b','c','d','e'],'cycle_edges':['a*c','a*d','b*d','b*e','c*e'],'parameters':{'u':'a+b+c+d+e','v':'a+2*b+3*c+4*d+5*e'},'eliminated_variables':{'a':str(a),'b':str(b)},'monic_groebner_polynomials_over_QQ_u_v':polys,'explicit_membership_in_five_original_relations':membership,'all15_Buchberger_pairs_zero_over_QQ_u_v':True,'order':'grevlex(c,d,e), coefficients QQ[u,v]','leading_monomials':leading,'free_standard_basis_exponents':standard,'graded_free_basis_degrees':[0,1,1,1,2],'Hilbert_numerator':'1+3*t+t^2','seconds':time.monotonic()-st};Path('work/4765_five_cycle_free_module.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

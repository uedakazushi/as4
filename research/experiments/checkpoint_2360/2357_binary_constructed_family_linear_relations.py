import sympy as s,json
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
src=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json'));t=s.Symbol('t',real=True);T=s.Symbol('T');K=s.QQ.frac_field(t)
def row(label,co):
 odd=label in src['odd_labels'];par=[1,0,1,0]if odd else[0,1,0,1];return[s.cancel(s.sympify(c,locals={'T':T}).subs(T,t*t)*t**e)for c,e in zip(co,par)]
Arows=[row('v'+str(j),src['old_coefficients']['v'+str(j)])for j in [0,4,7]]+[[1,0,0,0]];Drows=[row('v'+str(j)+'Z',src['natural_coefficients']['v'+str(j)+'Z'])for j in [3,5,6,10]];Brow=[[s.Rational(1,4),0,-s.Rational(1,4),0],[-t*(t*t-6)/4,-(t*t-6),0,0],[s.Rational(1,8),0,s.Rational(3,8),0],[0,1,0,0]];out=[]
for name,rows,indices in [('A',Arows,[0,4,7,11]),('B',Brow,[1,2,8,9]),('D',Drows,[3,5,6,10])]:
 M=DM.from_Matrix(s.Matrix(rows)).convert_to(K);null=M.transpose().nullspace();relations=[]
 for rr in null.to_list():
  pp=[s.cancel(K.to_sympy(c))for c in rr];den=s.lcm([s.fraction(c)[1]for c in pp]);pp=[s.cancel(c*den)for c in pp];ig=s.ilcm(*[c.q for p in pp for mon,c in s.Poly(p,t).terms()]);pp=[s.expand(p*ig)for p in pp];g=s.gcd_list(pp);pp=[s.cancel(p/g)for p in pp];relations.append(list(map(str,pp)))
 print('EXACT_CONSTRUCTED_FAMILY_LINEAR_RELATIONS',name,'RANK',M.rank(),'INDICES',indices,'RELATIONS',relations,flush=True);out.append({'block':name,'indices':indices,'rank':M.rank(),'relations':relations})
Path('work/2357_binary_constructed_family_linear_relations.json').write_text(json.dumps({'scope':'ExactlinearrelationsWITHINconstructedfamily;ambientnecessitynotyetproved','blocks':out},indent=2)+'\n')

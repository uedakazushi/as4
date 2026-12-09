"""Exclude supports with 1,2,3 active vertices, each having all three arrows.
All coefficients and exceptional lambda values retained. Audit pending.
"""
from pathlib import Path
from itertools import permutations,combinations
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination

GROUPS=[[1,3,4],[6,10,13],[7,16,18],[12,17,19]]
EDGES={(0,3):1,(0,2):3,(0,1):4,(1,3):6,(1,2):10,(1,0):13,(2,3):7,(2,1):16,(2,0):18,(3,2):12,(3,1):17,(3,0):19}

def isunit(e,allowed):
 if not e:return False
 factors=[]
 for a in allowed:
  for n in s.fraction(s.cancel(a)):
   factors.extend(f for f,k in s.factor_list(n)[1])
 return all(any(not s.cancel(f/a).free_symbols for a in factors) for n in s.fraction(s.cancel(e)) for f,k in s.factor_list(n)[1])

def unit_match(eqs,target,allowed):
 for e in eqs:
  ratio=s.cancel(e/target)
  if isunit(ratio,allowed):return str(ratio)
 raise AssertionError(('missing unit multiple',target))

def permutation_coverage(data):
 lam,x,g,U,Km,A,B,C,J,D,R=data;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 positions=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(3,0),(3,1),(3,2),(3,3),(4,0),(4,1),(4,2),(3,4),(4,4),(5,0),(5,1),(5,2),(5,3),(4,5),(5,5)];records=[]
 for perm in permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;scale=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale);assert isunit(scale,[lam,lam+1])
  BP=(S*B*Kp.T/scale).applyfunc(s.cancel);co={x[j]:BP[pos] for j,pos in enumerate(positions)};assert all(s.cancel(e)==0 for e in B.subs(co,simultaneous=True)-BP)
  assert all(s.cancel(e)==0 for e in AA/scale-A.subs(lam,lp));CG=(Kp*(C+g*J)*Kp.T/scale).applyfunc(s.cancel);gp=CG[0,5];assert all(s.cancel(e)==0 for e in CG-C.subs(lam,lp)-gp*J)
  weights={}
  for (i,j),k in EDGES.items():
   target=EDGES[(perm[i],perm[j])];ratio=s.cancel(co[x[target]]/x[k]);assert isunit(ratio,[lam,lam+1]);weights[str(k)]={'target':target,'unit':str(ratio)}
  records.append({'permutation':perm,'lambda_prime':str(lp),'shared_edges':weights})
 return records

def main():
 root=Path(__file__).resolve().parents[1];data=setup();lam,x,g,U,Km,A,B,C,J,D,R=data;report={'permutations':permutation_coverage(data)}
 def run(k,extra=None):
  ini={x[i]:1 for i in GROUPS[0]};ini.update({x[i]:0 for group in GROUPS[k:] for i in group});ini.update(extra or {});units=[x[i] for group in GROUPS[1:k] for i in group]
  base,es,tr=elimination(D,ini,lam,extra_units=units)
  return base,es,{'initial':{str(k):str(v) for k,v in ini.items()},'trace':tr,'residuals':list(map(str,es))}
 allowed=[lam,lam+1]
 base,es,rec=run(1);rec['contradiction_unit']=unit_match(es,1,allowed);report['one_active']=rec;print('one active vertex excluded',flush=True)
 base,es,rec=run(2);r=-x[10]*x[9]+x[13]*x[6];units=allowed+[x[6],x[10],x[13]]
 rec['product_units']=[unit_match(es,x[9]*r,units),unit_match(es,r*(x[10]*r+x[13]**2),units)]
 # If r!=0 the first factor forces x9=0 and the second then x13^2=0.
 bb,ee,rr=run(2,{x[9]:x[13]*x[6]/x[10]});rr['contradiction_unit']=unit_match(ee,1,allowed);rec['r_zero']=rr;report['two_active']=rec;print('two active vertices excluded',flush=True)
 base,es,rec=run(3);A0=(lam+1)*(x[0]-1)*x[15]-x[6]+x[8];units=allowed+[x[6],x[13],base[x[10]]]
 rec['product_units']=[unit_match(es,x[8]*A0,units),unit_match(es,(x[8]-x[15])*A0,units),unit_match(es,(x[8]-x[11])*base[x[16]]*A0,units)]
 # For A0!=0 the first two force x8=x15=0; x16!=0 forces x11=0.
 bb,ee,rr=run(3,{x[8]:0,x[15]:0,x[11]:0});rr['contradiction_unit']=unit_match(ee,1,allowed);rec['A_nonzero']=rr;print('three active, A nonzero excluded',flush=True)
 initial={x[8]:x[6]-(lam+1)*(x[0]-1)*x[15]};ba,ea,ra=run(3,initial)
 F=lam*(lam+1)*x[15]+(lam+1)*x[11]*x[2]-lam*x[7]
 ra['split_unit']=unit_match(ea,(x[0]+x[2]-2)*F,allowed)
 bb,ee,rr=run(3,{**initial,x[7]:(lam+1)*x[15]+(lam+1)*x[11]*x[2]/lam});rr['contradiction_unit']=unit_match(ee,1,allowed);ra['F_zero']=rr;print('three active, F zero excluded',flush=True)
 bp,ep,rp=run(3,{**initial,x[2]:2-x[0]});p,a,b,v,t,V,sat=s.symbols('p alpha beta v tau V sat')
 sub={x[0]:p,x[15]:v*(a-1)/lam,x[11]:v*b,x[7]:(lam+1)*v*(a+(1-p)*b)/lam,x[9]:v*v*(lam+1)**2*t/lam**2}
 vals={k:s.factor(s.cancel(e.subs(sub,simultaneous=True))) for k,e in bp.items()};vals.update(sub);eqs=[s.factor(s.cancel(e.subs(sub,simultaneous=True))) for e in ep]
 assert vals[x[10]]==v and s.cancel(vals[x[13]]-v*v*(lam+1)**2/lam**2)==0
 U0=a*p-p+1;W=a+(1-p)*b
 assert s.cancel(vals[x[6]]-v*(lam+1)*U0/lam)==0 and s.cancel(vals[x[16]]-v*(a-b)/lam)==0
 assert vals[x[5]]==vals[x[14]]==vals[x[20]]==0
 assert not(set().union(*(e.free_symbols for e in eqs))-{lam,p,a,b,v,t})
 # Nonzero x10 makes this change of coordinates invertible.
 cores=[];amps=[]
 for e in eqs:
  nn=s.together(e).as_numer_denom()[0];poly=s.Poly(nn,v)
  if len(poly.terms())==1:cores.append(s.factor(poly.LC()))
  else:
   assert set(m[0] for m,c in poly.terms())=={0,2};amps.append(s.expand(nn).subs(v*v,V))
 assert len(cores)==5 and len(amps)==2 and all(s.degree(e,t)==1 for e in cores)
 out=[s.factor(s.resultant(cores[i],cores[j],t)) for i,j in combinations(range(5),2)]
 amp_result=s.factor(s.resultant(*amps,V));extra=s.cancel(amp_result/(-16*lam**3*U0));assert s.denom(extra)==1 and s.degree(extra,t)==1
 rr=[s.factor(s.resultant(e,extra,t)) for e in cores];F0=a-b*lam-1
 P=s.cancel(out[7]/(4*lam*(lam+1)*F0*U0));Q=s.cancel(out[8]/(-4*lam*(a-b)*(lam+1)**2*F0*U0));H=s.cancel(out[9]/(-4*lam*(lam+1)*F0*U0));L=s.cancel(rr[3]/(-2*lam**2*(lam+1)*F0*U0))
 for e in [P,Q,H,L]:assert s.denom(e)==1 and not(e.free_symbols-{a,b,lam})
 assert s.Poly(L,a,b).total_degree()==1
 H1=a*lam-b*lam-1;H2=a*lam**2+2*a*lam-b*lam**2-2*b*lam+2*lam+1
 assert s.cancel(rr[2]+2*lam*(lam+1)**2*F0*U0*H1*H2)==0
 # F0=0: four t-independent necessary equations already contradict the units.
 ss={a:b*lam+1};pol=[s.factor(e.subs(ss)) for e in cores+[extra]];small=[e for e in pol if t not in e.free_symbols];assert len(small)==4
 units=s.factor((lam*(lam+1)*U0*(a-b)*W).subs(ss));G0=s.groebner(small+[sat*units-1],sat,p,b,lam,domain=s.QQ);assert list(G0)==[1]
 # F0!=0: H1=0 or H2=0, retaining every exceptional lambda by saturation.
 units=lam*(lam+1)*(a-b)*F0;G1=s.groebner([P,Q,H,L,H1,sat*units-1],sat,a,b,lam,domain=s.QQ);T1=s.groebner([lam*a+lam+1,lam*b+lam+2,sat*units-1],sat,a,b,lam,domain=s.QQ);assert G1==T1
 G2=s.groebner([P,Q,H,L,H2,sat*units-1],sat,a,b,lam,domain=s.QQ);T2=s.groebner([2*a-lam-1,2*b+lam-1,lam*lam+lam+1,sat*units-1],sat,a,b,lam,domain=s.QQ);assert G2==T2
 one=[s.factor(s.cancel(e.subs({a:-(lam+1)/lam,b:-(lam+2)/lam},simultaneous=True))) for e in eqs]
 differences=[s.cancel(e-f) for e,f in combinations(one,2)];contradiction=unit_match(differences,1,allowed)
 # The remaining quadratic extension has no point with U0 nonzero.
 domain=s.QQ.frac_field(p,t,v);two=[]
 for e in eqs:
  e=s.cancel(e.subs({a:(lam+1)/2,b:(1-lam)/2},simultaneous=True));nn,dd=s.fraction(e);nn=s.rem(nn,lam*lam+lam+1,lam,domain=domain);dd=s.rem(dd,lam*lam+lam+1,lam,domain=domain);assert dd!=0;two.append(s.factor(s.cancel(nn/dd)))
 pol=[]
 for e in two:
  pp=s.Poly(s.together(e).as_numer_denom()[0],v)
  if len(pp.terms())==1:pol.append(pp.LC())
 final=s.groebner(pol+[lam*lam+lam+1,sat*lam*(lam+1)*(lam*p-p+2)-1],sat,t,p,lam,domain=s.QQ);assert list(final)==[1]
 rp.update(scaled_substitution={str(k):str(v) for k,v in sub.items()},scaled_residuals=list(map(str,eqs)),scaled_base={str(k):str(v) for k,v in vals.items()},cores=list(map(str,cores)),amplitude_equations=list(map(str,amps)),amplitude_resultant=str(amp_result),extra_core=str(extra),core_resultants=list(map(str,out)),extra_resultants=list(map(str,rr)),PQR_L=list(map(str,[P,Q,H,L])),F_zero_basis=list(map(str,G0)),first_basis=list(map(str,G1)),second_basis=list(map(str,G2)),first_final_contradiction_unit=contradiction,second_final_basis=list(map(str,final)))
 ra['p_plus_q_two']=rp;rec['A_zero']=ra;report['three_active']=rec
 final_report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Every shared-support digraph with at least one arrow, outdegree only0 or3, and an inactive vertex','result':'No full D=0 solution. Combined with prior charts, the remaining support has all twelve arrows nonzero.','verification':report,'limitations':['Full twelve-arrow chart and all algebraic parameters of T remain open.','Independent audit, novelty search and global classification incomplete.']}
 (root/'certificates/cy_zero_commutators_four_simple_inactive_shared_vertex_excluded_certificate.json').write_text(json.dumps(final_report,ensure_ascii=False,indent=2)+'\n');print('PASS: all one-, two- and three-active shared supports excluded, including all lambda specializations')

if __name__=='__main__':main()

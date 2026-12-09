"""All full-shared candidates with two rank-one vertex blocks reduce to P(r=1).
Every such candidate is excluded by verifier245, including all special lambda.
"""
from pathlib import Path
from itertools import combinations
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit,unit_match

def numerator(e):return s.together(e).as_numer_denom()[0]
def core(e,units):
 n=s.factor(s.cancel(e)).as_numer_denom()[0]
 if not n:return s.S.Zero
 return s.expand(s.prod(f**k for f,k in s.factor_list(n)[1] if not isunit(f,units)))
def square_coordinate(es,u,q,units):
 out=[]
 for e in es:
  n=core(e,units)
  if not n:continue
  p=s.Poly(n,u);assert all(m[0]%2==0 for m,c in p.terms())
  out.append(s.expand(sum(c*q**(m[0]//2) for m,c in p.terms())))
 return out

def amplitude_resultant(nums,q,units):
 hom=[n for n in nums if not n.has(q)];lin=[n for n in nums if n.has(q)]
 assert len(lin)==2 and all(s.degree(n,q)==1 for n in lin)
 rr=core(s.resultant(*lin,q),units)
 if rr:hom.append(rr)
 return hom

def build(data):
 lam,x,g,U,Km,A,B,C,J,D,R=data;u,t,V,W,b,c=s.symbols('u t V W b c');a=lam**2*u*t/(lam+1)**2
 ini={x[i]:1 for i in range(6)};ini.update({x[9]:-x[6]**2,x[13]:-x[6]*x[10],x[14]:-x[10]**2});units=[x[i] for i in [6,7,10,12,16,17,18,19]]
 base,es,tr=elimination(D,ini,lam,retain=[x[i] for i in [6,7,8,10,11,12]],extra_units=units)
 assert set().union(*(e.free_symbols for e in es))<={lam,*[x[i] for i in [6,7,8,10,11,12]]}
 ss={x[6]:u,x[7]:u*V,x[8]:u*W,x[10]:a,x[11]:a*b,x[12]:a*c};new=[s.factor(e.subs(ss,simultaneous=True)) for e in es]
 assert all(s.cancel(e.subs(base,simultaneous=True))==0 for e in D[:3,:3])
 return (u,t,V,W,b,c),base,es,tr,ss,new

def minus_one(data,params,base,ss,new):
 lam,x,g,U,Km,A,B,C,J,D,R=data;u,t,V,W,b,c=params;bs=2*lam+1;am=64*lam**2*u*u+(lam+1)**2;q=s.symbols('q');qv=-(lam+1)**2/(64*lam**2);sat=s.symbols('sat');out={}
 e0=[s.factor(e.subs(t,-1)) for e in new]
 unit_match(e0,(b-1)*(V+bs),[lam,lam+1,u]);unit_match(e0,(W-1)*(c-bs),[lam,lam+1,u])
 for tag in ['00','01','10','11']:
  ini={t:-1};ini.update({b:1} if tag[0]=='0' else {V:-bs});ini.update({W:1} if tag[1]=='0' else {c:bs})
  small,rest,tr=elimination(s.Matrix(new),ini,lam,extra_units=[u,V,c]);rep={'unit_elimination':tr}
  if tag=='00':
   assert s.cancel(small[V]+c)==0;unit_match(rest,c-bs,[lam,lam+1,u,c]);left=[s.factor(e.subs(c,bs)) for e in rest];unit_match(left,am,[lam,lam+1,u]);GG=s.groebner([am],u,domain=s.QQ.frac_field(lam));assert all(GG.reduce(numerator(e))[1]==0 for e in left);rep['consequence']='c=2lambda+1, V=-c, amplitude=0'
  else:
   # Here c or V is a nonzero multiple of 2lambda+1, so this is a unit.
   if tag in ['01','10']:unit_match(rest,am,[lam,lam+1,u])
   nums=square_coordinate(rest,u,q,[lam,lam+1,u,bs,c])
   if tag in ['01','10']:nums=[numerator(s.factor(e.subs(q,qv))) for e in nums if s.cancel(e.subs(q,qv))!=0]
   vs=sorted(set().union(*(e.free_symbols for e in nums))-{lam},key=str);GG=s.groebner(nums+[sat*lam*(lam+1)*bs-1],sat,*vs,lam,domain=s.QQ,order='grevlex')
   if tag=='01':assert GG.reduce(W-1)[1]==0
   if tag=='10':assert GG.reduce(b-1)[1]==GG.reduce(c-bs)[1]==0
   if tag=='11':assert GG.reduce(W-1)[1]==GG.reduce(b-1)[1]==GG.reduce(64*lam**2*q+(lam+1)**2)[1]==0
   rep.update({'polynomials':list(map(str,nums)),'saturation':'lambda(lambda+1)(2lambda+1)','groebner':list(map(str,GG))})
  out[tag]=rep
 # All four branches give the same normal; recover every coefficient, not just N.
 norm={t:-1,V:-bs,W:1,b:1,c:bs}
 vals={k:s.factor(v.subs(ss,simultaneous=True).subs(norm,simultaneous=True)) for k,v in {**{v:v for v in [g,*x]},**base}.items()}
 for eta in [-1,1]:
  target=normal(lam,s.S.One,x,g,eta);uu=eta*s.I*(lam+1)/(8*lam)
  assert all(s.cancel(vals[k].subs(u,uu)-target[k])==0 for k in [g,*x])
 print('two-star t=-1 all four branches covered',flush=True);return out

def open_branch(data,params,base,ss,new):
 lam,x,g,U,Km,A,B,C,J,D,R=data;u,t,V,W,b,c=params;bs=2*lam+1;q=s.symbols('q');sat=s.symbols('sat')
 # Two original homogeneous equations force both denominators to be units.
 E1=t*b*(V+bs)-V*t*(lam+2)-V*(lam+1)-lam*t+lam+1
 E2=c*(W+lam*t+lam-1)-W*bs-lam*t+lam+1
 unit_match(new,E1,[lam,lam+1,u]);unit_match(new,E2,[lam,lam+1,u,t])
 assert s.factor(E1.subs(V,-bs))==2*(lam+1)**2*(t+1)
 assert s.factor(E2.subs(c,bs))==2*lam**2*(t+1)
 sub={b:(V*t*(lam+2)+V*(lam+1)+lam*t-lam-1)/(t*(V+bs)),W:(c*(lam*t+lam-1)-lam*t+lam+1)/(bs-c)}
 assert s.cancel(E1.subs(sub,simultaneous=True))==s.cancel(E2.subs(sub,simultaneous=True))==0
 units=[lam,lam+1,u,t,V,c,t+1,V+bs,c-bs];nums=square_coordinate([e.subs(sub,simultaneous=True) for e in new],u,q,units)
 F=V*c-(lam+1)*V+lam*c;G=V+c;report={'forced_unit_equations':list(map(str,[E1,E2])),'linear_substitution':{str(k):str(v) for k,v in sub.items()},'open_polynomials':list(map(str,nums))}
 # F=0, G=0, and F*G!=0 cover all points; overlaps are harmless.
 for tag in ['F','G','big']:
  un=list(units)
  if tag=='F':
   assert s.expand(F.subs(V,-lam)-lam*(lam+1))==0
   extra={c:(lam+1)*V/(V+lam)};un.append(V+lam)
  elif tag=='G':extra={c:-V}
  else:extra={};un.extend([F,G])
  ns=[core(e.subs(extra,simultaneous=True),un) for e in nums];ns=[e for e in ns if e!=0];hom=amplitude_resultant(ns,q,un)
  if tag=='F':
   H=s.groebner(hom+[sat*lam*(lam+1)*V*t*(t+1)*(V+bs)*(V+lam)-1],sat,V,t,lam,domain=s.QQ,order='grevlex');assert list(H)==[1];report[tag]={'polynomials':list(map(str,hom)),'saturated_basis':['1']};print('two-star open Fzero excluded',flush=True)
  elif tag=='G':
   H=s.groebner(hom+[sat*lam*(lam+1)*V*t*(t+1)*(V+bs)-1],sat,V,t,lam,domain=s.QQ,order='grevlex')
   quartic=2*lam**4+4*lam**3+6*lam**2+4*lam+1;assert H.reduce(quartic**2)[1]==0
   HH=s.groebner(list(H)+[quartic],sat,V,t,lam,domain=s.QQ);pv=4*lam**3+6*lam**2+8*lam+3;assert HH.reduce(V-pv)[1]==HH.reduce(t+pv)[1]==0
   sol={V:pv,t:-pv};mod=s.groebner([quartic],lam,domain=s.QQ.poly_ring(q));eq=[s.factor(mod.reduce(numerator(e.subs(sol,simultaneous=True)))[1]) for e in ns];unit_match(eq,32*q-1,[lam,lam+1])
   coefsol={**sol,c:-pv};coefsol.update({k:s.cancel(v.subs(coefsol,simultaneous=True)) for k,v in sub.items()});vv={k:s.cancel(v.subs(ss,simultaneous=True).subs(coefsol,simultaneous=True)) for k,v in {**{v:v for v in [g,*x]},**base}.items()};red=s.groebner([quartic,u*u-s.Rational(1,32)],u,lam,domain=s.QQ)
   for i in [16,17,18,19]:assert red.reduce(numerator(vv[x[i]]))[1]==0
   report[tag]={'polynomials':list(map(str,hom)),'saturated_basis':list(map(str,H)),'field_point_radical':str(quartic),'radical_basis':list(map(str,HH)),'amplitude_residuals':list(map(str,eq)),'contradiction':'x16=x17=x18=x19=0'};print('two-star open Gzero exceptional quartic excluded by support',flush=True)
  else:
   small,rest,tr=elimination(s.Matrix(hom),{},lam,extra_units=un);assert set(small)=={V};f=s.factor(F.subs(small,simultaneous=True));g0=s.factor(G.subs(small,simultaneous=True));un2=[lam,lam+1,t,t+1,c,c-bs,f,g0];polys=[core(e,un2) for e in rest];polys=[p for p in polys if p!=0]
   ordered=sorted(polys,key=s.count_ops);assert len(ordered)==4;h=s.factor(s.gcd(ordered[1],ordered[2]));assert s.Poly(h,c).degree()==3
   two=[s.cancel(e/h) for e in ordered[1:3]];assert all(e.is_polynomial(c,t,lam) for e in two);branches={}
   for hzero in [True,False]:
    add=[h] if hzero else two;H=s.groebner(polys+add+[sat*lam*(lam+1)*t*(t+1)*c*(c-bs)-1],sat,c,t,lam,domain=s.QQ,order='grevlex');assert list(H)==[1];branches[str(hzero)]=['1']
   report[tag]={'linear_elimination':tr,'nonzero_factor_images':[str(f),str(g0)],'reduced_polynomials':list(map(str,polys)),'common_factor':str(h),'saturated_final_branches':branches};print('two-star open F,G nonzero both H branches excluded',flush=True)
 return report

def main():
 data=setup();params,base,es,tr,ss,new=build(data);report={'initial_unit_elimination':tr,'initial_residuals':list(map(str,es)),'ratio_substitution':{str(k):str(v) for k,v in ss.items()}}
 report['t_minus_one']=minus_one(data,params,base,ss,new);report['t_nonminusone']=open_branch(data,params,base,ss,new)
 cert=Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_four_simple_full_shared_boundary_excluded_certificate.json';assert json.loads(cert.read_text())['status']=='PASS'
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All12sharednonzero, at least two vertex principal 3x3 B blocks rank1; no all-other-stars-singular assumption','normalization':'Move the two vertices to a,b; diagonal-normalize x1=x3=x4=1. Rank1 at a forces x0=x2=x5=1, and rank1 at b forces x9=-x6^2,x13=-x6*x10,x14=-x10^2.','coverage':report,'conclusion':'Every D=0 candidate in this chart is a monomial transform of P_eta(lambda,1). Verifier245 excludes every such algebra by degree-five dimension>=58>56.','limitations':['Exactly one rank1 vertex and all-rank2 singular blocks are separate unfinished coverage tasks.','All algebraic regularity of invertible P and T, other global strata, independent audit, novelty search and full classification remain open.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_four_simple_two_rank_one_blocks_excluded_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: two rank-one vertex blocks, complete candidate reduction and universal exclusion')

if __name__=='__main__':main()

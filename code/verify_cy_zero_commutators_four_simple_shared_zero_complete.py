"""Complete the shared-vertex-zero mixed stratum of the four-simple CY projection.
Includes quantum boundary exclusion, one-coupling strata, and zero-diagonal
limits of the Sklyanin chart. Independent audit pending; novelty unsearched.
"""
from pathlib import Path
from itertools import combinations,permutations,product
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_double_simple_nonzero_complete import flag_regularity
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_triple31_subregular import normalizer,add,scale
from exact_multivariate_hilbert import hilbert,FractionField

def pair_boundary_lemma():
 pairs=list(combinations(range(4),2));pp=s.symbols('p:6');coeff=dict(zip(pairs,pp));rules={(j,i):{(i,j):p} for (i,j),p in coeff.items()};normal,red=normalizer(rules)
 for i,j,k in combinations(range(4),3):
  word=(k,j,i);assert add(red(word,0),scale(red(word,1),-1))=={}
 dual={(i,i):{} for i in range(4)};dual.update({(i,j):{(j,i):-p} for (i,j),p in coeff.items()});norm,_=normalizer(dual);top=(3,2,1,0)
 M=s.Matrix([[norm({(i,)+tuple(k for k in reversed(range(4)) if k!=j):1}).get(top,0) for j in range(4)] for i in range(4)])
 assert s.expand(M.det()-s.prod(pp))==0
 counts={'nondegenerate':0,'acyclic':0,'cyclic':0};cert=[]
 for state in product([-1,0,1],repeat=6):
  edges={(i,j) if z==1 else (j,i) for (i,j),z in zip(pairs,state) if z}
  if not edges:counts['nondegenerate']+=1;continue
  orders=[o for o in permutations(range(4)) if all(o.index(i)>o.index(j) for i,j in edges)]
  if orders:counts['acyclic']+=1;cert.append({'zero_edges':sorted(edges),'PBW_order':orders[0]})
  else:
   word=next(w for w in product(range(4),repeat=5) if all((w[i],w[i+1]) in edges for i in range(4)))
   counts['cyclic']+=1;cert.append({'zero_edges':sorted(edges),'actual_relation_path':word})
 assert counts=={'nondegenerate':1,'acyclic':542,'cyclic':186}
 return {'counts':counts,'dual_degree1_degree3_pairing':str(M),'determinant':str(s.prod(pp)),'all_zero_coefficient_patterns':cert}

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();a,b,c=s.symbols('a b c');shared=[1,3,4,6,7,10,12,13,16,17,18,19];di=[0,2,5,9,14,20]
 init={**dict.fromkeys([x[i] for i in shared],0),x[8]:a,x[11]:b,x[15]:c};DD=D.subs(init,simultaneous=True)
 expected_diag=[-4*x[0]*c,-4*x[2]*b/lam,4*x[5]*a/(lam+1),4*x[9]*(b-c)/(lam+1),-4*x[14]*(a-c)/lam,-4*x[20]*(a-b)]
 for i in range(6):assert s.cancel(DD[i,i]-expected_diag[i])==0
 p0,p1,p2=x[0]*x[20],x[2]*x[14],x[5]*x[9]
 assert s.cancel(lam*DD[1,4]+(lam+1)*DD[2,3]-DD[0,5]-2*(p0-p1+p2))==0
 F=a*b+lam*a*c-(lam+1)*b*c-lam*(lam+1)/16
 quantum={**dict.fromkeys(x,0),x[8]:a,x[11]:b,x[15]:c,g:2*c*(a-b)}
 dq=D.subs(quantum,simultaneous=True);target=s.zeros(6);target[1,4]=target[4,1]=-2*F/lam;target[2,3]=target[3,2]=2*F/(lam+1)
 assert (dq-target).applyfunc(s.cancel)==s.zeros(6)
 # Every coefficient of the six two-word relations must be nonzero.
 theta=(1-16*c*c)*(lam*lam-16*b*b)*((lam+1)**2-16*a*a)*((lam+1)**2-16*(b-c)**2)*(lam*lam-16*(a-c)**2)*(1-16*(a-b)**2)
 Rq=R.subs(quantum,simultaneous=True);qp={};pairlist=list(combinations(range(4),2))
 for j,(u,v) in enumerate(pairlist):
  assert all(Rq[i,j]==0 for i in range(16) if i not in [4*u+v,4*v+u])
  qp[u,v]=s.cancel(-Rq[4*v+u,j]/Rq[4*u+v,j])
  assert s.cancel(qp[u,v]-1)!=0
 GF=s.groebner([F],lam,a,b,c,domain=s.QQ)
 for i in range(4):
  row=s.prod(qp[i,j] if i<j else 1/qp[j,i] for j in range(4) if i!=j)
  assert GF.reduce(s.together(row-1).as_numer_denom()[0])[1]==0
 defaults={**dict.fromkeys(x,0),g:0}
 normals={'boundary0':{**defaults,x[2]:1,x[5]:1,x[9]:lam*(lam+1)/16,x[14]:lam*(lam+1)/16},
 'boundary1':{**defaults,x[2]:1,x[5]:1,x[9]:lam*(lam+1)/16,x[14]:lam*(lam+1)/16,x[20]:1},
 'single':{**defaults,x[0]:1,x[8]:a,x[11]:lam*(lam+1)/(16*a)}}
 regular={}
 for name,vals in normals.items():
  assert D.subs(vals,simultaneous=True).applyfunc(s.cancel)==s.zeros(6)
  RR=R.subs(vals,simultaneous=True)
  if name.startswith('boundary'):
   P=s.eye(4)[:,[0,2,1,3]];RR=s.kronecker_product(P,P)*RR;allowed=[lam,lam+1]
  else:allowed=[a,lam,lam+1,4*a-lam,4*a+lam,4*a-lam-1,4*a+lam+1]
  K=s.QQ.frac_field(lam,a);report=flag_regularity(RR,K,allowed,'acbd');linear=UnitLinear(K,allowed)
  for pairing in report['Frobenius_pairings']:
   det=s.factor(s.sympify(pairing['determinant']));assert linear.isunit(K.from_sympy(det));pairing['determinant']=str(det)
  report['allowed_units']=list(map(str,allowed));report['basis_change']='swap b,c' if name.startswith('boundary') else 'identity';regular[name]=report
 bad=[]
 for sign in [-1,1]:
  for offset in [0,1]:
   vals={key:s.cancel(s.sympify(value).subs(a,sign*(lam+offset)/4)) for key,value in normals['single'].items()}
   assert D.subs(vals,simultaneous=True).applyfunc(s.cancel)==s.zeros(6);RR=R.subs(vals,simultaneous=True);K=FractionField([lam])
   rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,rep=hilbert(rels,K,3);assert dims==[1,4,10,21]
   bad.append({'a':str(sign*(lam+offset)/4),'dimensions':dims,'scope':'all lambda !=0,-1 by generic full-word rank bound'})
 # All monomial source transformations, including every exceptional value.
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 actions={'quantum':[],'single':[],'boundary0':[],'boundary1':[]}
 for perm in permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km;AA=S*A*S.T;sc=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc)
  def transformed(vals):return (S*B.subs(vals,simultaneous=True)*K.T/sc).applyfunc(s.cancel)
  BQ=transformed(quantum);ap,bp,cp=BQ[3,2],BQ[4,1],BQ[5,0]
  assert (BQ-B.subs({**quantum,x[8]:ap,x[11]:bp,x[15]:cp},simultaneous=True)).applyfunc(s.cancel)==s.zeros(6)
  Fp=F.subs({lam:lp,a:ap,b:bp,c:cp},simultaneous=True);assert GF.reduce(s.together(Fp).as_numer_denom()[0])[1]==0
  actions['quantum'].append({'permutation':list(perm),'lambda':str(lp),'a':str(ap),'b':str(bp),'c':str(cp)})
  for name,vals in normals.items():
   BP=transformed(vals);source_support=[i for i in range(6) if BP[i,i]!=0];target_support=[i for i in range(6) if B.subs(vals)[i,i]!=0]
   if source_support!=target_support:continue
   d1,d2,d3=s.symbols('d1 d2 d3');domain=s.QQ.frac_field(lam,a);bdiag=list(BP.diagonal())
   if name=='single':
    ap,bp=BP[3,2],BP[4,1];targetB=B.subs({**vals,x[8]:ap,x[11]:bp},simultaneous=True);d1=d2*d3/BP[0,0];eqs=[];ringvars=[d2,d3]
    assert s.cancel(ap*bp-lp*(lp+1)/16)==0
   else:
    targetB=B.subs(vals,simultaneous=True).subs(lam,lp);d2=d1*d3/bdiag[1];eqs=[d1*d1-bdiag[1]*bdiag[2]]
    if name=='boundary1':eqs.append(d3*d3-bdiag[1]/bdiag[5])
    ringvars=[d1,d3]
   T=s.diag(1,d1,d2,d3);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;normalized=(ST*BP*KT.T/(d1*d2*d3)).applyfunc(s.cancel)
   if eqs:
    G=s.groebner(eqs,*ringvars,domain=domain);assert all(G.reduce(s.together(f).as_numer_denom()[0])[1]==0 for f in normalized-targetB)
   else:assert (normalized-targetB).applyfunc(s.cancel)==s.zeros(6)
   item={'permutation':list(perm),'lambda_prime':str(lp),'permuted_B':str(BP),'normalizing_equations':list(map(str,eqs))}
   if name=='single':item.update(a_prime=str(ap),b_prime=str(bp),diagonal='diag(1,d2*d3/Bsigma00,d2,d3); d2,d3 arbitrary nonzero')
   elif name=='boundary0':item['diagonal']='diag(1,d1,d1*d3/b1,d3); d1^2=b1*b2; d3 arbitrary nonzero'
   else:item['diagonal']='diag(1,d1,d1*d3/b1,d3); d1^2=b1*b2,d3^2=b1/b5'
   actions[name].append(item)
 assert len(actions['quantum'])==24 and len(actions['single'])==4 and len(actions['boundary0'])==8 and len(actions['boundary1'])==4
 for name in ['boundary0','boundary1']:assert set(item['lambda_prime'] for item in actions[name])=={'lam','-lam - 1'}
 # In the single-coupling family the parameter action is the independent
 # reflection lambda -> -lambda-1 and interchange of a,b.
 bs=lam*(lam+1)/(16*a);pairs={(v['lambda_prime'],v['a_prime'],v['b_prime']) for v in actions['single']}
 targetpairs={(str(ll),str(s.cancel(aa)),str(s.cancel(bb))) for ll in [lam,-lam-1] for aa,bb in [(a,bs),(bs,a)]};assert pairs==targetpairs
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire invariant shared-vertex-zero stratum of the1111 projection, combined with verifier230. Shared-vertex-nonzero strata remain open.','shared_zero_decomposition':{'diagonal_constraints':list(map(str,expected_diag)),'complement_product_relation':'x0*x20-x2*x14+x5*x9=0','quantum_equation':str(F),'quantum_nonzero_coefficient_condition':str(theta),'one_coupling_condition':'a !=0, lambda !=0,-1, (16*a^2-lambda^2)*(16*a^2-(lambda+1)^2) !=0'},'quantum_q':{str(k):str(v) for k,v in qp.items()},'quantum_zero_boundary_lemma':pair_boundary_lemma(),'normal_forms':{name:{str(k):str(v) for k,v in vals.items()} for name,vals in normals.items()},'regularity':regular,'one_coupling_excluded_curves':bad,'full_isomorphisms':actions,'automorphisms':{'quantum':'Gm^4 semidirect all source permutations fixing(lambda,a,b,c)','single':'Gm^3 identity component; components1 generically,2 if exactly one of lambda=-1/2 or a=b holds,4 at their intersection; all matrices in action table','boundary0':'Gm^2 identity component,8 components unless lambda=-1/2, then16','boundary1':'Gm identity component,8 components unless lambda=-1/2, then16'},'separation':'The number of nonzero diagonal mixed coefficients is0,1,4,5,6 respectively for quantum,single,boundary0,boundary1,the230open stratum; invariant under the full monomial group.','limitations':['Shared-vertex-nonzero1111, CI(2,3),CI(2,4), independent audit, novelty search and global classification remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_shared_zero_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all shared-vertex-zero strata; full boundary coverage, quantum zero-coefficient obstruction, all regularity and monomial isomorphisms')
if __name__=='__main__':main()

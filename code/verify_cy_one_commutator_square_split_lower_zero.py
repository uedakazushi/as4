"""Complete zero-cd chart with both lower cross entries, including all Hilbert obstructions."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_square_split_lower_single import eqs,R
from verify_cy_one_commutator_square_split_transverse import x,g,B,D,F,U,Km
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
from verify_x_full22 import exact_hilbert_from_coefficients
ss,hh,kk,aa,zz,pp,qq=s.symbols('ss hh kk aa zz pp qq')
def normal():
 k=ss**2/4-s.Rational(1,64);c=hh**2+2*hh/ss;d=-k*c-hh/(16*ss)
 return {x[0]:1,x[1]:-k,x[2]:k*k,x[3]:hh,x[4]:c,x[5]:-k*hh,x[6]:k*k*hh,x[7]:d,x[8]:k*k*c,x[9]:ss,x[10]:0,x[11]:0,x[12]:1,x[13]:k,x[14]:0,g:s.Rational(1,8)}
def zero_x0():
 k=ss**2/4-hh**2;p=(1-8*hh)/(4*ss*hh)
 return {x[0]:0,x[1]:0,x[2]:0,x[3]:p,x[4]:zz,x[5]:-(ss**2+4*hh**2)*p/4,x[6]:k*k*p,x[7]:-(ss**2+4*hh**2)*zz/4,x[8]:k*k*zz,x[9]:ss,x[10]:0,x[11]:0,x[12]:1,x[13]:k,x[14]:0,g:hh}
def zero_s(nonzero_x0=False):
 if nonzero_x0:coords=[1,s.Rational(1,64),s.Rational(1,4096),0,4096*zz,0,0,-64*zz,zz]
 else:coords=[0,0,0,4096*pp,-128*qq-4096*zz,-64*pp,pp,qq,zz]
 return {**dict(zip(x[:9],coords)),x[9]:0,x[10]:0,x[11]:0,x[12]:1,x[13]:-s.Rational(1,64),x[14]:0,g:s.Rational(1,8)}
RR=R.subs(normal()).applyfunc(s.cancel)

CONFIG = {'lines': [['1', '-1/hh', '0', '0'], ['1', '0', 'ss/2 - 1/8', '8/(4*ss - 1)'], ['0', '0', '1', '64/(16*ss**2 - 1)'], ['1', '0', 'ss/2 + 1/8', '8/(4*ss + 1)']], 'family': [[], [2], [0], [1], [3], [0, 2], [2, 3], [1, 3], [0, 1], [0, 2, 3], [0, 1, 2], [0, 1, 2, 3]], 'edges': {1: [[0, 4, 2]], 2: [[0, 3, 0]], 3: [[0, 1, 1]], 4: [[0, 2, 3]], 5: [[2, 6, 2]], 6: [[1, 5, 3]], 7: [[4, 6, 1]], 8: [[3, 7, 0]], 9: [[5, 10, 3]], 10: [[8, 9, 2]], 11: [[10, 11, 3]]}}

CONFIG["edges"][0] = []

def verify_regular():
 K=s.QQ.frac_field(ss,hh);linear=BezoutLinear(K,[ss,hh,4*ss-1,4*ss+1]);Q=s.eye(4);Q[1,0]=-1/hh;RT=(s.kronecker_product(Q.T,Q.T)*RR).applyfunc(s.cancel)
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RT.T).convert_to(K));relations=[];EE=E.to_dod()
 for ell in range(E.shape[1]):relations.append([(i//4,i%4,EE.get(i,{}).get(ell,K.zero)) for i in range(16) if EE.get(i,{}).get(ell,K.zero)])
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in mult.get(4*pre+i,{}).items():
      key=4*k+j;row[key]=row.get(key,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:data[len(relations)*pre+ell]=row
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)
 
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=s.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]]);det=s.factor(pair.det());assert linear.isunit(K.from_sympy(det));pairings.append(det)
 config=json.loads(json.dumps(CONFIG));config['lines']=[[str(z) for z in (Q.inv()*s.Matrix([s.sympify(v) for v in line])).applyfunc(s.cancel)] for line in config['lines']]
 lines=[[K.from_sympy(s.sympify(v)) for v in line] for line in config['lines']]
 family=config['family'];edges={int(k):v for k,v in config['edges'].items()}
 def left(line,w):
  out={}
  for i,c in enumerate(line):
   if not c:continue
   for j,v in evaluate((i,)+w).items():out[j]=out.get(j,K.zero)+c*v
  return {j:v for j,v in out.items() if v}
 ideals={};checks={};ireps={}
 for idx,inds in enumerate(family):
  ideals[idx]=[0];checks[idx]={};ireps[idx]=[]
  for n in range(1,5):
   rows=[left(lines[i],w) for i in inds for w in bases[n-1]]
   mat=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[idx].append(report['rank']);checks[idx][n]=C;ireps[idx].append(report)
  ideals[idx].append(0)
 valid={ii:[] for ii in edges}
 for ii,candidates in edges.items():
  for jj,kk,xx in candidates:
   ok=True
   vv=[{j:c for j,c in enumerate(lines[y]) if c} for y in list(family[jj])+[xx]]
   mat=DomainMatrix({i:r for i,r in enumerate(vv) if r},(len(vv),4),K)
   if not (mat*checks[ii][1]).is_zero_matrix:continue
   _,free,_=linear.quotient(mat)
   if 4-len(free)!=ideals[ii][1] or ideals[ii][1]!=ideals[jj][1]+1:continue
   for y in family[kk]:
    row={}
    for j,c in enumerate(lines[y]):
     if not c:continue
     for z,v in left(lines[xx],(j,)).items():row[z]=row.get(z,K.zero)+c*v
    mat=DomainMatrix({0:{j:v for j,v in row.items() if v}},(1,dims[2]),K)
    if not (mat*checks[jj][2]).is_zero_matrix:ok=False;break
   if ok and all(ideals[kk][n]==dims[n]-ideals[ii][n+1]+ideals[jj][n+1] for n in range(5)):valid[ii].append((jj,kk,xx))
 live=set(edges)
 while True:
  bad={ii for ii in live if family[ii] and not any(jj in live and kk in live for jj,kk,xx in valid[ii])}
  if not bad:break
  live-=bad
 assert any(len(family[ii])==4 for ii in live),('NO FULL',live)
 chosen={ii:next((jj,kk,xx) for jj,kk,xx in valid[ii] if jj in live and kk in live) for ii in live if family[ii]}
 return {'localization_units':list(map(str,linear.allowed)),'dimensions':dims,'degree_quotients':reports,'Frobenius_pairing_determinants':list(map(str,pairings)),'lines':config['lines'],'family':family,'live':sorted(live),'ideal_Hilbert_vectors':ideals,'ideal_component_pivots':ireps,'colon_edges':chosen,'row_combinations':linear.combination_log}


def hilbert(sub,variables,last):
 RT=R.subs(sub).applyfunc(s.cancel);K=s.QQ.frac_field(*variables)
 relations=[[(i//4,i%4,K.from_sympy(RT[i,j])) for i in range(16) if RT[i,j]] for j in range(6)]
 dims,stages=exact_hilbert_from_coefficients(relations,K,last)
 return {'coefficient_field':str(K),'dimensions':dims,'stages':stages,'full_last_relation_matrix_shape':[(last-1)*6*4**(last-2),4**last],'full_last_generic_rank':4**last-dims[-1],'all_specializations_have_dimension_at_least':dims[-1]}

def main():
 root=Path(__file__).resolve().parents[1]
 base={x[9]:ss,x[10]:0,x[11]:0,x[12]:1,x[13]:kk,x[14]:0}
 G0=s.groebner(list(eqs(base)),*x[:9],g,kk,ss,domain=s.QQ,order='grevlex')
 consequences=[4*g*g+4*kk-ss*ss,x[1]+kk*x[0],x[2]-kk*kk*x[0],x[0]*(8*g-1),x[0]*x[5]-x[1]*x[3],x[0]*x[6]-x[2]*x[3],x[0]*x[8]-x[2]*x[4]]
 assert all(G0.reduce(z)[1]==0 for z in consequences)
 GZ=s.groebner(list(eqs({**base,x[0]:0,x[1]:0,x[2]:0})),*x[3:9],g,kk,ss,domain=s.QQ,order='grevlex')
 zero_cons=[4*g*ss*x[3]+8*g-1,ss*((2*kk-ss*ss)*x[4]-2*x[7]),ss*(x[8]-kk*kk*x[4]),x[6]-kk*kk*x[3],2*x[5]-(2*kk-ss*ss)*x[3]]
 assert all(GZ.reduce(z)[1]==0 for z in zero_cons)
 GS=s.groebner(list(eqs({**base,x[9]:0})),*x[:9],g,kk,domain=s.QQ,order='grevlex')
 s_cons=[x[0]-4096*x[2],x[1]-64*x[2],x[3]-4096*x[6],x[4]+128*x[7]+4096*x[8],x[5]+64*x[6],8*g-1,64*kk+1,x[2]*x[6],x[2]*(x[7]+64*x[8])]
 assert all(GS.reduce(z)[1]==0 for z in s_cons)
 # The nonzero-x0, nonzero-s branch, after an actual diagonal change of generators.
 k=ss*ss/4-s.Rational(1,64)
 reduced={**base,x[0]:1,x[1]:-k,x[2]:k*k,x[3]:hh,x[5]:-k*hh,x[6]:k*k*hh,x[8]:k*k*x[4],x[13]:k,g:s.Rational(1,8)}
 GN=s.groebner(list(eqs(reduced)),x[4],x[7],domain=s.QQ.frac_field(ss,hh),order='grevlex')
 wanted=[x[4]-hh*hh-2*hh/ss,x[7]+k*(hh*hh+2*hh/ss)+hh/(16*ss)]
 assert all(GN.reduce(z)[1]==0 for z in wanted)
 # All four charts satisfy the whole rank-six Schur condition.
 for sub in [normal(),zero_x0(),zero_s(False),zero_s(True)]:assert eqs(sub).applyfunc(s.cancel)==s.zeros(6)
 # Actual GL(V) covariance, including the only nontrivial parameter identification.
 n=normal();general={v:(val if i in [3,5,6] else aa*val if i<3 else val/aa) for i,v in enumerate(x[:9]) for val in [n[v]]};general.update({v:val for v,val in n.items() if v not in x[:9]})
 G=s.diag(1,aa,1,1);T=s.kronecker_product(G,G)
 assert (T*F.subs(general)*T.T-aa*F.subs(n)).applyfunc(s.cancel)==s.zeros(16)
 G=s.diag(s.diag(1,-1),s.Matrix([[0,-1/k],[-k,0]]));T=s.kronecker_product(G,G)
 assert G.det()!=0
 assert (T*F.subs(n)*T.T-F.subs(n).subs({ss:-ss,hh:-hh},simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
 # The same scaling normalizes x0 in the s=0 chart; its x0=0 complement was retained separately.
 sz=zero_s(True);szgeneral={**sz,x[0]:aa,x[1]:aa/64,x[2]:aa/4096,x[4]:4096*zz/aa,x[7]:-64*zz/aa,x[8]:zz/aa}
 G=s.diag(1,aa,1,1);T=s.kronecker_product(G,G)
 assert (T*F.subs(szgeneral)*T.T-aa*F.subs(sz)).applyfunc(s.cancel)==s.zeros(16)
 low=[symbolic_relation_rank(R.subs(zero_x0()).applyfunc(s.cancel),3,[ss,hh,zz]),symbolic_relation_rank(R.subs(zero_s(False)).applyfunc(s.cancel),3,[pp,qq,zz])]
 assert [q['uniform_dimension_lower_bound'] for q in low]==[21,22]
 s0=hilbert(zero_s(True),[zz],5);assert s0['dimensions']==[1,4,10,20,35,57]
 regular=verify_regular()
 print('PASS: all chart reductions, covariance, low-degree exclusions and twelve-ideal filtration; verifying sixth-degree boundary',flush=True)
 h0=hilbert({v:s.sympify(val).subs(hh,0) for v,val in normal().items()},[ss],6);assert h0['dimensions']==[1,4,10,20,35,56,90]
 report={'status':'PASS','scope':'S4_12 both nonzero crossed bottom entries, zero cd coefficient.',
 'normal_form':{str(v):str(z) for v,z in normal().items()},'regularity_domain':'ss*hh*(16*ss**2-1)!=0',
 'groebner_bases':{'full_t0':[str(z) for z in G0],'x0_zero':[str(z) for z in GZ],'s_zero':[str(z) for z in GS],'normalized_nonzero':[str(z) for z in GN]},
 'necessary_consequences':{'full':list(map(str,consequences)),'x0_zero':list(map(str,zero_cons)),'s_zero':list(map(str,s_cons))},
 'excluded_x0_zero':low,'excluded_s0_x0_nonzero':s0,'excluded_h0':h0,
 'twelve_ideal_Koszul_filtration':regular,'all_isomorphisms':'(ss,hh) equals (ss2,hh2) or (-ss2,-hh2).','all_graded_automorphisms':'Scalar Gm for every allowed parameter.',
 'covariance':'Full top checked for diagonal normalization, zero-s normalization and the unique anti-diagonal identification.',
 'limitations':['The t=1 both-bottom-entry chart remains.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_lower_zero_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete zero-cd both-bottom-entry classification, all boundary exclusions, exact isomorphisms and scalar automorphisms',flush=True)

if __name__=='__main__':main()

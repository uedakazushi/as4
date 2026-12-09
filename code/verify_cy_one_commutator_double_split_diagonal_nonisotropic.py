"""S4_22 diagonal crossed support: gamma-zero nondecomposable commutator chart."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_external_both import x,g,A,B,D,U,K,Km,F
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
ss,tt,kk=s.symbols('ss tt kk')
chart={x[9]:ss,x[10]:1,x[11]:0,x[12]:0,x[13]:kk,x[14]:tt}
b=B[4,:].subs(chart);DD=D.subs(chart)
Q=(DD-b.T*DD[1,:]-DD[:,1]*b+DD[1,1]*b.T*b).applyfunc(s.expand)
eqs=sorted(set(v for v in Q if v!=0),key=str)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,1])
def normal(ep=1):
 k=-ss**2+ep*s.I*ss/4
 return {**{xx:0 for xx in x},x[9]:ss,x[10]:1,x[13]:k,x[14]:-ss,g:0,x[0]:1/ss,x[2]:1,x[4]:s.Rational(1,16),x[5]:ss,x[8]:-k*k/ss}
RR=R.subs(normal()).applyfunc(s.cancel)

CONFIG={'lines': [['1', '0', '0', '0'], ['0', '1', '0', '0'], ['0', '0', '1', '0'], ['0', '0', '0', '1']], 'family': [[], [0], [1], [3], [0, 1], [1, 2], [2, 3], [0, 1, 3], [1, 2, 3], [0, 1, 2, 3]], 'edges': {0: [], 1: [[0, 1, 0]], 2: [[0, 2, 1]], 3: [[0, 3, 3]], 4: [[1, 5, 1]], 5: [[2, 6, 2]], 6: [[3, 5, 2]], 7: [[4, 8, 3]], 8: [[6, 7, 1]], 9: [[8, 9, 0]]}}
def verify_regular():
 K=s.QQ_I.frac_field(ss);linear=BezoutLinear(K,[ss,4*ss-s.I]);Q=s.eye(4);RT=RR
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


def main():
 root=Path(__file__).resolve().parents[1]
 assert s.expand(tt**2*Q[0,0]+ss**2*Q[5,5]-2*ss*tt*Q[0,5]+2*g*ss*tt-4*kk*(ss+tt)**2)==0
 assert s.expand(Q[0,0].subs(ss,0)-4*kk)==0
 assert s.expand(Q[5,5].subs(tt,0)-4*kk)==0
 ee=sorted(set(s.expand(v.subs({tt:-ss,g:0})) for v in eqs),key=str)
 GB=s.groebner(ee,*x[:9],ss,kk,domain=s.QQ,order='grevlex')
 nonzero=kk+ss**2;cons=[nonzero*x[j] for j in [1,3,6,7]]
 assert all(GB.reduce(v)[1]==0 for v in cons)
 rz={x[j]:0 for j in [1,3,6,7]};er=sorted(set(s.expand(v.subs(rz)) for v in ee),key=str)
 GN=s.groebner(er,x[0],x[2],x[4],x[5],x[8],ss,kk,domain=s.QQ,order='grevlex')
 wanted=[nonzero*(ss*x[0]-1),nonzero*(kk**2+ss*x[8]),
  (x[5]-ss)*((x[5]-ss)**2-s.Rational(1,16)),x[2]*(x[5]-ss),x[4]*(x[5]-ss),
  x[2]*x[4]+(x[5]-ss)**2-s.Rational(1,16)]
 assert all(GN.reduce(v)[1]==0 for v in wanted)
 # The off-center roots force the excluded decomposable locus k+s^2=0.
 off=[]
 for ep in [1,-1]:
  sub={x[0]:1/ss,x[2]:0,x[4]:0,x[5]:ss+s.Rational(ep,4),x[8]:-kk**2/ss}
  residual=[s.factor(v.subs(sub)) for v in er]
  assert any(s.cancel(v/(-2*nonzero**2/ss))==1 for v in residual)
  off.append(list(map(str,residual)))
 center={x[0]:1/ss,x[4]:1/(16*x[2]),x[5]:ss,x[8]:-kk**2/ss}
 residual=[s.factor(v.subs(center)) for v in er];curve=16*nonzero**2+ss**2
 assert all(s.cancel(v/curve).as_numer_denom()[1].free_symbols <= {ss} for v in residual)
 assert any(s.cancel(v/(curve/(8*ss)))==1 for v in residual)
 for ep in [1,-1]:
  sub=normal(ep)
  assert Q.subs({tt:-ss,kk:sub[x[13]]}).subs(sub).applyfunc(s.cancel)==s.zeros(6)
 sub=normal();FF=F.subs(sub);k=sub[x[13]]
 flat=s.Matrix(4,64,list(FF));assert s.cancel(flat[:,[4,7,9,17]].det()-s.I*ss**2/16)==0
 lam=s.symbols('lam',nonzero=True);G=s.diag(lam,1,1,lam);Z=s.kronecker_product(G,G)
 source=F.subs({**sub,x[2]:1/lam**2,x[4]:lam**2/16})
 assert (Z*source*Z.T-lam**2*FF).applyfunc(s.cancel)==s.zeros(16)
 target=F.subs(normal(-1)).subs(ss,-ss).applyfunc(s.cancel)
 P=s.Matrix([[0,4/k],[1,0]]);Q0=s.Matrix([[0,1/k],[4,0]]);H=s.diag(P,Q0);Z=s.kronecker_product(H,H)
 assert (Z*FF*Z.T-16/k**2*target).applyfunc(s.cancel)==s.zeros(16)
 S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 G=s.diag(4*s.I,-1,1,-4*s.I)*S;Z=s.kronecker_product(G,G)
 assert (Z*FF*Z.T+16*target).applyfunc(s.cancel)==s.zeros(16)
 M=s.Matrix([[0,0,0,-1],[0,0,s.I*k,0],[0,-s.I,0,0],[k,0,0,0]]);E=s.diag(-1,1,1,-1)
 assert M*M==k*E and M*E==E*M
 assert (H.inv()*G-M).applyfunc(s.cancel)==s.zeros(4)
 for mat,scale in [(s.eye(4),1),(E,1),(M,-k*k),(E*M,-k*k)]:
  Z=s.kronecker_product(mat,mat);assert (Z*FF*Z.T-scale*FF).applyfunc(s.cancel)==s.zeros(16)
 regular=verify_regular()
 report={'status':'PASS','scope':'S4_22 diagonal crossed support b=s[ab]+[ac]+k[bd]+t[cd], k!=0, gamma=0, Pfaffian s*t-k!=0.',
 'structural_identity':'t^2 Q00+s^2 Q55-2st Q05 = -2 gamma st+4k(s+t)^2; hence s,t nonzero and t=-s.',
 'sum_zero_groebner_basis':list(map(str,GB)),'nondecomposable_forced_zero':list(map(str,cons)),
 'reduced_groebner_basis':list(map(str,GN)),'reduced_necessary_consequences':list(map(str,wanted)),
 'excluded_off_center_residuals':off,'center_residuals':list(map(str,residual)),
 'normal_form':{str(k):str(v) for k,v in sub.items()},'all_parameters':'s != 0, I/4; k=-s^2+I*s/4.',
 'ten_ideal_Koszul_filtration':regular,'all_isomorphisms':'Exact s in the epsilon=+1 representative. The epsilon signs are identified only via (s,epsilon)->(-s,-epsilon).',
 'full_automorphism_components':[str(v) for v in [s.eye(4),E,M,E*M]],
 'abstract_automorphism_group':'Gm x C4; M^2=k*diag(-1,1,1,-1), and dividing M by a square root of k gives a generator of C4.',
 'limitations':['The gamma-zero decomposable locus and all gamma-nonzero diagonal charts remain.','Crossed supports of size three and four, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_diagonal_nonisotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_22 gamma-zero nondecomposable diagonal support; complete one-parameter family, ten-ideal Koszul filtration, full Gm x C4 automorphisms',flush=True)
if __name__=='__main__':main()

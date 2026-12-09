"""Complete S4_12 one-nonzero-bottom-entry classification, including a degree-seven obstruction."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_cy_one_commutator_square_split_transverse import x,g,A,B,D,U,K,Km,F
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
from verify_x_full22 import exact_hilbert_from_coefficients
ss,vv,ww,ee,aa=s.symbols('ss vv ww ee aa')
def eqs(sub):
 b=B[4,:].subs(sub);DD=D.subs(sub)
 return (DD-b.T*DD[3,:]-DD[:,3]*b+DD[3,3]*b.T*b).applyfunc(s.expand)

def finite(ep):
 vv=s.Rational(ep,4);T=ww*(ww+32)*ee-1
 return {x[0]:ww*(ww+32)*T/16,x[1]:(ww+32)*T/16,x[2]:ee*(ww+32)**2/16,x[3]:vv*ww*T,x[4]:ww*ww*ee-1,x[5]:vv*T,x[6]:vv*ee*(ww+32),x[7]:ww*ee,x[8]:ee,x[9]:-vv,x[10]:0,x[11]:vv,x[12]:1,x[13]:0,x[14]:1,g:s.Rational(1,8)}
def infinity(ep):
 vv=s.Rational(ep,4)
 return {**{xx:0 for xx in x},x[0]:aa,x[2]:s.Rational(1,16),x[9]:-vv,x[11]:vv,x[12]:1,x[14]:1,g:s.Rational(1,8)}
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,3])

BOUNDARY_CONFIGS = {-16: {'w': -16, 'lines': [['0', '0', '0', '1'], ['0', '0', '1', '0'], ['0', '0', '1', '16'], ['0', '1', '0', '0'], ['0', '1', '0', '1'], ['1', '-4', '-1/4', '-4'], ['1', '-4', '0', '0'], ['1', '0', '0', '0']], 'family': [[], [1], [2], [3], [4], [5], [6], [3, 0], [4, 1], [6, 0], [7, 3], [3, 1, 0], [6, 1, 0], [7, 3, 0], [7, 4, 1], [7, 3, 1, 0]], 'edges': {0: [], 1: [[0, 1, 1]], 2: [[0, 4, 2]], 3: [[0, 3, 3]], 4: [[0, 6, 4]], 5: [[0, 2, 5]], 6: [[0, 5, 6]], 7: [[3, 9, 0]], 8: [[1, 10, 4]], 9: [[6, 9, 0]], 10: [[6, 10, 7]], 11: [[7, 14, 1]], 12: [[9, 11, 1]], 13: [[10, 12, 0]], 14: [[8, 12, 7]], 15: [[13, 15, 1]]}}, -32: {'w': -32, 'lines': [['0', '0', '0', '1'], ['0', '0', '1', '0'], ['0', '0', '1', '32'], ['0', '1', '0', '0'], ['0', '1', '0', '1'], ['1', '-4', '-1/4', '-4'], ['1', '0', '0', '0'], ['1', '-4', '0', '0']], 'family': [[], [1], [2], [3], [4], [5], [6], [1, 0], [3, 0], [4, 1], [6, 0], [6, 3], [3, 1, 0], [7, 1, 0], [6, 1, 0], [6, 3, 0], [6, 3, 2], [6, 4, 1], [6, 3, 1, 0]], 'edges': {0: [], 1: [[0, 1, 1]], 2: [[0, 4, 2]], 3: [[0, 3, 3]], 4: [[0, 6, 4]], 5: [[0, 2, 5]], 6: [[0, 5, 6]], 7: [[1, 8, 0]], 8: [[3, 10, 0]], 9: [[1, 11, 4]], 10: [[6, 10, 0]], 11: [[6, 11, 3]], 12: [[8, 17, 1]], 13: [[7, 16, 7]], 14: [[10, 12, 1]], 15: [[11, 14, 0]], 16: [[11, 12, 2]], 17: [[9, 13, 6]], 18: [[15, 18, 1]]}}}

def verify_generic():
 K=s.QQ.frac_field(ww,ee);linear=BezoutLinear(K,[ee,ee*(ww+16)**2-1,ww,ww+16,ww+32]);RR=R.subs(finite(1))
 Q=s.eye(4);Q[1,0]=-(ww+32)/4
 RR=(s.kronecker_product(Q.T,Q.T)*RR).applyfunc(s.cancel)
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RR.T).convert_to(K));relations=[];EE=E.to_dod()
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
 I=s.eye(4);lines=[I[:,0],I[:,1],I[:,2],I[:,3],s.Matrix([1,(ww+16)/4,-s.Rational(1,4),-4]),s.Matrix([0,0,1,-ww]),s.Matrix([0,1,0,1])]
 lines=[[K.from_sympy(v) for v in line] for line in lines]
 family=[(),(0,),(4,),(5,),(6,),(1,),(2,),(0,1),(0,3),(1,3),(2,3),(2,6),(0,1,3),(0,2,3),(1,2,3),(2,4,6),(2,3,4),(0,1,5),(0,1,2,3)]
 edges={1:(0,2,0),2:(0,3,4),3:(0,4,5),4:(0,1,6),5:(0,5,1),6:(0,6,2),7:(1,7,1),8:(1,8,3),9:(5,8,3),10:(6,9,3),11:(4,11,2),12:(7,13,3),13:(8,14,2),14:(9,15,2),15:(11,16,4),16:(10,17,4),17:(7,14,5),18:(12,18,2)}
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
 for ii,(jj,kk,xx) in edges.items():
  for y in family[kk]:
   row={}
   for j,c in enumerate(lines[y]):
    if not c:continue
    for z,v in left(lines[xx],(j,)).items():row[z]=row.get(z,K.zero)+c*v
   mat=DomainMatrix({0:{j:v for j,v in row.items() if v}},(1,dims[2]),K)
   assert (mat*checks[jj][2]).is_zero_matrix,(ii,jj,kk,xx,y)
  for n in range(5):assert ideals[kk][n]==dims[n]-ideals[ii][n+1]+ideals[jj][n+1],(ii,n)
 return {'localization_units':['ee','ee*(ww+16)**2-1','ww','ww+16','ww+32'],'orthogonal_relations':rep,'dimensions':dims,'degree_quotients':reports,'bases':{n:[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'Frobenius_pairing_determinants':list(map(str,pairings)),'linear_forms':['alpha','b','c','d','alpha+(ww+16)*b/4-c/4-4d','c-ww*d','b+d'],'ideal_generators':family,'ideal_Hilbert_vectors':ideals,'ideal_component_pivots':ireps,'colon_edges':{ii:{'J':jj,'K':kk,'x_index':xx} for ii,(jj,kk,xx) in edges.items()},'all_colon_inclusions_and_dimensions':True}



def verify_slice(w0):
 K=s.QQ.frac_field(ee);linear=BezoutLinear(K,[ee] if w0==-16 else [ee,256*ee-1]);RR=R.subs(finite(1)).subs(ww,w0)
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RR.T).convert_to(K));relations=[];EE=E.to_dod()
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
 config=BOUNDARY_CONFIGS[w0]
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
 assert any(len(family[ii])==4 for ii in live),('NO FULL',w0,live)
 chosen={ii:next((jj,kk,xx) for jj,kk,xx in valid[ii] if jj in live and kk in live) for ii in live if family[ii]}
 return {'w':w0,'localization_units':['ee'] if w0==-16 else ['ee','256*ee-1'],'dimensions':dims,'degree_quotients':reports,'Frobenius_pairing_determinants':list(map(str,pairings)),'lines':config['lines'],'family':family,'live':sorted(live),'ideal_Hilbert_vectors':ideals,'ideal_component_pivots':ireps,'colon_edges':chosen,'row_combinations':linear.combination_log}

def hilbert(RR,variables,last):
 K0=s.QQ.frac_field(*variables);RR=RR.applyfunc(s.cancel)
 rels=[[(i//4,i%4,K0.from_sympy(z)) for i,z in enumerate(RR[:,j]) if z] for j in range(6)]
 dims,stages=exact_hilbert_from_coefficients(rels,K0,last)
 return {'field':str(K0),'dimensions':dims,'incremental_stages':stages,'full_matrix_shape':[(last-1)*6*4**(last-2),4**last],'full_generic_rank':4**last-dims[last]}

def main():
 root=Path(__file__).resolve().parents[1]
 # All normalized bottom-row positions, with exact complete Groebner reductions.
 base0={x[9]:ss,x[10]:0,x[11]:0,x[12]:1,x[13]:0,x[14]:0}
 G0=s.groebner(list(eqs(base0)),g,*x[:9],ss,domain=s.QQ,order='grevlex')
 for pp in [g*g-ss*ss/4,x[0]*(16*ss*ss-1),x[0]*(8*g-1),x[0]*x[5],ss*ss*x[3]+ss*x[0]*x[7]+2*x[5],g-2*ss*ss+2*ss*x[5],16*g-16*ss*ss+16*x[5]**2-1]:assert G0.reduce(pp)[1]==0
 Gs=s.groebner(list(eqs({**base0,x[9]:0,x[11]:vv,x[14]:1})),g,*x[:9],vv,domain=s.QQ,order='grevlex');assert list(Gs)==[1]
 openbase={**base0,x[11]:vv,x[14]:1,g:-2*ss*vv}
 DD=D.subs(openbase);assert DD[0,0]==0 and DD[0,5]==-2*ss*vv and DD[5,5]==-4*vv
 GO=s.groebner(list(eqs(openbase)),*x[:9],ss,vv,domain=s.QQ,order='grevlex')
 for pp in [16*vv*vv-1,ss+vv,x[1]-vv*x[3]-2*x[4]-64*x[7],16*x[2]-x[4]-64*x[7]-1024*x[8]-1,x[5]-vv*(x[4]+32*x[7]),x[6]-vv*(x[7]+32*x[8]),(x[4]+1)*x[8]-x[7]**2,x[3]*x[8]-vv*x[7]*(x[4]+32*x[7]),x[0]*x[8]-vv*x[3]*(x[7]+32*x[8]),x[0]*x[4]-x[3]**2+32*vv*x[3],x[3]*x[7]-vv*(x[4]+1)*(x[4]+32*x[7]),x[0]*x[7]-(vv*x[3]+2*x[4]+64*x[7])*(x[4]+1)]:assert GO.reduce(pp)[1]==0
 # Complete t=0 charts, all uniformly excluded.
 bb=s.symbols('bb');excluded=[]
 for ep in [1,-1]:
  for kind in ['generic','exceptional']:
   sub={**{xx:0 for xx in x},x[9]:ss,x[12]:1,g:ep*ss/2,x[5]:ss-s.Rational(ep,4),x[3]:-2*(ss-s.Rational(ep,4))/ss**2,x[4]:-2*bb/ss**2,x[7]:bb}
   if kind=='exceptional':sub.update({x[9]:s.Rational(ep,4),g:s.Rational(1,8),x[0]:aa,x[3]:-4*ep*aa*bb,x[4]:16*aa*bb**2-32*bb,x[5]:0})
   assert eqs(sub).applyfunc(s.cancel)==s.zeros(6)
   degree=3 if kind=='generic' else 4;rep=symbolic_relation_rank(R.subs(sub).applyfunc(s.cancel),degree,[ss,aa,bb])
   assert rep['uniform_dimension_lower_bound']==(21 if degree==3 else 37)
   excluded.append({'kind':'t0_'+kind,'sign':ep,**rep})
 for ep in [1,-1]:
  for sub in [finite(ep),infinity(ep)]:assert eqs(sub).applyfunc(s.cancel)==s.zeros(6)
 # The two inequivalent signs are opposite algebras, so regularity transfers.
 reverse=s.zeros(16)
 for i in range(4):
  for j in range(4):reverse[4*i+j,4*j+i]=1
 GG=s.kronecker_product(s.diag(1,-1,-1,-1),s.diag(1,-1,-1,-1))
 for chart in [finite,infinity]:
  plus=F.subs(chart(1));minus=F.subs(chart(-1))
  assert (GG*reverse*plus*reverse*GG.T+minus).applyfunc(s.expand)==s.zeros(16)
 # Boundary exclusions use polynomial full relation matrices, hence include all specializations.
 rb=R.subs(infinity(1)).applyfunc(s.cancel);inf=hilbert(rb,[aa],5);assert inf['dimensions']==[1,4,10,20,35,57]
 e0=hilbert(R.subs(finite(1)).subs(ee,0),[ww],4);assert e0['dimensions']==[1,4,10,20,37]
 zz=s.symbols('zz');rb=R.subs(finite(1)).subs({ww:1/zz-16,ee:zz*zz},simultaneous=True).applyfunc(s.cancel)
 assert all(not s.denom(z).free_symbols for z in rb)
 factor=symbolic_relation_rank(rb,4,[zz]);assert factor['uniform_dimension_lower_bound']==37
 generic=verify_generic();slices=[verify_slice(w0) for w0 in [-16,-32]]
 print('PASS: reductions, all filtration charts, infinity/e0/F0; verifying seventh-degree w=0 obstruction',flush=True)
 w0=hilbert(R.subs(finite(1)).subs(ww,0),[ee],7);assert w0['dimensions']==[1,4,10,20,35,56,84,121]
 report={'status':'PASS','scope':'S4_12 with exactly one nonzero entry in the crossed bottom row.',
 'normalized_commutators':'b=-epsilon*ab/4+epsilon*ad/4+bc+cd, epsilon=+/-1; gamma=1/8.',
 'groebner_bases':{'t0':[str(pp) for pp in G0],'s0_t1':['1'],'t1':[str(pp) for pp in GO]},
 't0_exclusions':excluded,'finite_charts':{str(ep):{str(k):str(v) for k,v in finite(ep).items()} for ep in [1,-1]},
 'infinity_charts':{str(ep):{str(k):str(v) for k,v in infinity(ep).items()} for ep in [1,-1]},
 'excluded_infinity':inf,'excluded_e0':e0,'excluded_F0':factor,'excluded_w0':w0,
 'regularity_iff':'w*e*(e*(w+16)^2-1)!=0; w=-16 and w=-32 are included when this condition holds.',
 'generic_nineteen_ideal_filtration':generic,'special_slice_filtrations':slices,
 'all_isomorphisms':'Exact equality of epsilon,w,e. No other identifications.','all_graded_automorphisms':'Scalar Gm for every allowed point.',
 'opposite_relation':'The two signs at identical w,e are opposite algebras, verified by pair reversal and diag(1,-1,-1,-1). This is not an isomorphism assertion.',
 'limitations':['The crossed bottom row with both entries nonzero remains in S4_12.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_lower_single_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete single-bottom-entry classification; two exact-parameter regular families, all special slices, and seventh-degree boundary exclusion')

if __name__=='__main__':main()


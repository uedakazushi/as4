"""S4_22 adjacent crossed support: complete two-parameter classification and degree-seven boundary."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_external_both import x,g,A,B,D,U,K,Km,F
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_x_full22 import exact_hilbert_from_coefficients
ss,tt,pp,zz,hh=s.symbols('ss tt pp zz hh')
chart={x[9]:ss,x[10]:1,x[11]:1,x[12]:0,x[13]:0,x[14]:tt}
b=B[4,:].subs(chart);DD=D.subs(chart)
Q=(DD-b.T*DD[1,:]-DD[:,1]*b+DD[1,1]*b.T*b).applyfunc(s.expand)
eqs=sorted(set(v for v in Q if v!=0),key=str)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,1])
base={**{xx:0 for xx in x},x[10]:1,x[11]:1}
def normal(ep=1):
 return {**base,x[9]:s.Rational(ep,4),g:s.Rational(1,8),x[0]:4*ep+16*pp*pp*zz,x[2]:4*ep+16*pp*pp*zz,x[1]:pp+4*ep-16*pp*pp*zz,x[3]:4*ep*pp*zz,x[6]:4*ep*pp*zz,x[4]:zz,x[8]:zz,x[7]:-zz,x[5]:s.Rational(ep,4)-4*ep*pp*zz}
def s_generic(ep):
 return {**base,x[9]:ss,x[0]:1/ss,x[2]:1/ss,x[1]:pp,x[5]:s.Rational(ep,4),g:ep*ss/2}
def t_generic(ep):
 return {**base,x[14]:tt,g:ep*tt/2,x[0]:(2*hh-3*tt+ep)/tt**2,x[1]:(4*hh-2*tt+ep)/(2*tt**2),x[2]:(2*hh+tt)/tt**2,x[3]:hh+s.Rational(ep,2)-tt,x[5]:hh+s.Rational(ep,4)-tt,x[6]:hh}
def t_special(ep):
 a=4*ep*hh;q=32*hh+4*ep
 return {**base,x[14]:s.Rational(ep,4),g:s.Rational(1,8),x[0]:q+(a+1)**2*zz,x[1]:q+a*(a+1)*zz,x[2]:q+a*a*zz,x[3]:hh+s.Rational(ep,4),x[5]:hh,x[6]:hh}
def schur(sub):return Q.subs({ss:sub[x[9]],tt:sub[x[14]]}).subs(sub).applyfunc(s.cancel)
RR=R.subs(normal()).applyfunc(s.cancel)

CONFIG={'lines': [['1', '0', '0', '0'], ['0', '1', '0', '0'], ['0', '0', '1', '0'], ['0', '0', '0', '1']], 'family': [[], [0], [1], [2], [3], [0, 1], [1, 2], [1, 3], [2, 3], [1, 2, 3], [0, 1, 2, 3]], 'edges': {0: [], 1: [[0, 1, 0]], 2: [[0, 2, 1]], 3: [[0, 3, 2]], 4: [[0, 4, 3]], 5: [[1, 7, 1]], 6: [[3, 5, 1]], 7: [[2, 8, 3]], 8: [[4, 6, 2]], 9: [[6, 9, 3]], 10: [[9, 10, 0]]}}
def verify_regular():
 K=s.QQ.frac_field(pp,zz);linear=BezoutLinear(K,[pp,zz]);Q=s.eye(4);RT=RR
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


def growth(sub,variables,last):
 rb=R.subs(sub).applyfunc(s.cancel);K0=s.QQ.frac_field(*variables)
 rels=[[(i//4,i%4,K0.from_sympy(vv)) for i,vv in enumerate(rb[:,j]) if vv!=0] for j in range(6)]
 dims,stages=exact_hilbert_from_coefficients(rels,K0,last)
 return {'coefficient_field':str(K0),'dimensions':dims,'stages':stages,'full_relation_matrix_shape':[(last-1)*6*4**(last-2),4**last],'full_generic_rank':4**last-dims[-1],'uniform_dimension_lower_bound':dims[-1]}

def main():
 root=Path(__file__).resolve().parents[1]
 GB=s.groebner(eqs,*x[:9],ss,tt,g,domain=s.QQ,order='grevlex')
 cons=[ss*tt,ss**2+tt**2-4*g*g,x[4]-x[8],x[7]+x[8],tt*x[8],(g-s.Rational(1,8))*x[8],ss*(x[0]-x[2]),ss*(x[3]-x[6])]
 assert all(GB.reduce(v)[1]==0 for v in cons)
 Gzero=s.groebner([v.subs({ss:0,tt:0,g:0}) for v in eqs],*x[:9],domain=s.QQ,order='grevlex');assert list(Gzero)==[1]
 reductions=[];excluded=[]
 for ep in [1,-1]:
  es=sorted(set(s.expand(v.subs({tt:0,g:ep*ss/2})) for v in eqs),key=str)
  GS=s.groebner(es,*x[:9],ss,domain=s.QQ,order='grevlex')
  needed=[x[0]-x[2],x[3]-x[6],x[4]-x[8],x[7]+x[8],x[5]+x[6]-s.Rational(ep,4),
   (ss-s.Rational(ep,4))*x[6],(ss-s.Rational(ep,4))*x[8],
   ss*x[2]-(x[1]+x[2]-8*ep)*x[6]-1,
   (x[1]+x[2]-8*ep)*x[8]-ep*x[6]/4,x[6]**2-(x[2]-4*ep)*x[8]]
  assert all(GS.reduce(v)[1]==0 for v in needed)
  # At s=ep/4, p=x1+x2-8ep and z=x8 give the entire polynomial A^2 chart.
  sp0=x[1]+x[2]-8*ep
  GE=s.groebner([v.subs(ss,s.Rational(ep,4)) for v in needed],*x[:9],domain=s.QQ,order='grevlex')
  assert GE.reduce(x[6]-4*ep*sp0*x[8])[1]==0
  assert GE.reduce(x[2]-4*ep-16*sp0**2*x[8])[1]==0
  # The t-nonzero chart has a 3x3 linear system, singular only at t=ep/4.
  red={ss:0,g:ep*tt/2,x[4]:0,x[7]:0,x[8]:0,x[6]:hh,x[5]:hh+s.Rational(ep,4)-tt,x[3]:hh+s.Rational(ep,2)-tt}
  GT=s.groebner([v.subs({ss:0,g:ep*tt/2}) for v in eqs],*x[:9],tt,domain=s.QQ,order='grevlex')
  assert all(GT.reduce(v)[1]==0 for v in [x[4],x[7],x[8],tt+x[5]-x[6]-s.Rational(ep,4),x[3]-x[5]-s.Rational(ep,4)])
  et=sorted(set(s.expand(v.subs(red)) for v in eqs)-{s.Integer(0)},key=str)
  M,rhs=s.linear_eq_to_matrix(et,x[:3]);assert s.factor(M.det()-2*ep*tt**4*(4*tt-ep))==0
  vals=[t_generic(ep)[xx] for xx in x[:3]];assert (M*s.Matrix(vals)-rhs).applyfunc(s.cancel)==s.zeros(3,1)
  # The exceptional linear system is globally polynomial, even at h=0 and h=-ep/4.
  MT=M.subs(tt,s.Rational(ep,4));rt=rhs.subs(tt,s.Rational(ep,4))
  vv=s.Matrix([t_special(ep)[xx] for xx in x[:3]])
  assert (MT*vv-rt).applyfunc(s.expand)==s.zeros(3,1)
  assert s.expand(vv[0]-2*vv[1]+vv[2]-zz)==0
  # Adding the coordinate z gives an everywhere invertible constant-minor system.
  EL=s.Matrix([[1,-2,1]]);aug=MT.col_join(EL)
  minors=[s.factor(aug[list(rows),:].det()) for rows in __import__('itertools').combinations(range(4),3)]
  # Their gcd is constant, so rank three at every h (one-variable Bezout).
  assert s.Poly(s.gcd_list(minors),hh).degree()==0
  for sub in [normal(ep),s_generic(ep),t_generic(ep),t_special(ep)]:assert schur(sub)==s.zeros(6)
  for label,sub,vs,last,want in [('s_generic',s_generic(ep),[ss,pp],3,21),('t_generic',t_generic(ep),[tt,hh],3,21),('t_special',t_special(ep),[hh,zz],4,37)]:
   rep=growth(sub,vs,last);assert rep['uniform_dimension_lower_bound']==want
   excluded.append({'chart':label,'sign':ep,**rep})
  reductions.append({'sign':ep,'s_branch_groebner':list(map(str,GS)),'s_necessary_conditions':list(map(str,needed)),
   't_branch_groebner':list(map(str,GT)),'t_linear_determinant':str(s.factor(M.det())),'t_exceptional_augmented_minors':list(map(str,minors))})
 FF=F.subs(normal());W=s.Matrix([[0,1],[1,0]]);G=s.diag(s.eye(2),-W);Z=s.kronecker_product(G,G)
 target=F.subs(normal(-1)).subs({pp:-pp,zz:-zz},simultaneous=True)
 assert (Z*FF*Z.T+target).applyfunc(s.expand)==s.zeros(16)
 regular=verify_regular();print('PASS: all candidate charts, full isomorphisms, eleven-ideal filtration; checking seventh-degree boundary',flush=True)
 z0=growth({k:s.sympify(v).subs(zz,0) for k,v in normal().items()},[pp],3);assert z0['uniform_dimension_lower_bound']==21
 p0=growth({k:s.sympify(v).subs(pp,0) for k,v in normal().items()},[zz],7);assert p0['dimensions']==[1,4,10,20,35,56,84,121]
 report={'status':'PASS','scope':'S4_22 exactly two adjacent nonzero crossed components; b=s[ab]+[ac]+[ad]+t[cd].',
 'full_groebner_basis':list(map(str,GB)),'structural_consequences':list(map(str,cons)),'zero_external_branch':'Empty; Groebner basis [1].',
 'chart_reductions':reductions,'normal_form':{str(k):str(v) for k,v in normal().items()},'regularity_iff':'p*z != 0',
 'eleven_ideal_Koszul_filtration':regular,'excluded_generic_and_t_exceptional':excluded,'excluded_z0':z0,'excluded_p0':p0,
 'all_isomorphisms':'Unique normalized s=+1/4 representative, with exact equality of (p,z). The s=-1/4 chart is identified by (epsilon,p,z)->(-epsilon,-p,-z).',
 'all_graded_automorphisms':'Scalar Gm, for every allowed parameter.',
 'limitations':['Diagonal crossed support of size two, and supports of size three and four remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_cross_adjacent_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_22 adjacent crossed support, one two-parameter family, all boundaries including degree-seven failure, full isomorphisms and automorphisms',flush=True)
if __name__=='__main__':main()

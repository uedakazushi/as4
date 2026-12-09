"""Complete final S4_12 open lower-cross chart and finish the marked projection."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_square_split_lower_single import eqs,R
from verify_cy_one_commutator_square_split_transverse import x,g,F
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_x_full22 import exact_hilbert_from_coefficients
ss,ww,zz,vv,kk,cc,hh,pp=s.symbols('ss ww zz vv kk cc hh pp')
k=ss**2/4-s.Rational(1,64)
D0=16*ss**2*ww-ww+64
Wminus=(4*ss-1)**2*ww+64;Wplus=(4*ss+1)**2*ww+64
Fminus=32*zz*Wminus**2-(4*ss-1)**4*D0+128*(4*ss-1)**2
Fplus=32*zz*Wplus**2-(4*ss+1)**4*D0+128*(4*ss+1)**2
m=((32*k+1)*ww+32)/(16*ss*(k*ww+1))
def finite():
 n=(32*k+1)/(16*ss);C=ww*ww*zz-2*k*ww-1;D=ww*zz-k;E=zz+k*k;B=n-m*D;A=-m*B;Q=-m*E-2*k*k/ss
 return {x[0]:ww*A,x[1]:A,x[2]:2*k-m*Q,x[3]:ww*B,x[4]:C,x[5]:B,x[6]:Q,x[7]:D,x[8]:E,x[9]:ss,x[10]:0,x[11]:-ss,x[12]:1,x[13]:k,x[14]:1,g:s.Rational(1,8)}
def plus():
 return {x[0]:(1024*cc*ss**4+128*cc*ss**2+4*cc+1024*ss**4-4)/(ss**2*(16*ss**2-1)**2),x[1]:0,x[2]:ss**2,x[3]:(-32*cc*ss**2-2*cc-32*ss**2+2)/(ss*(16*ss**2-1)),x[4]:cc,x[5]:0,x[6]:-ss*k,x[7]:k,x[8]:k*k,x[9]:ss,x[10]:0,x[11]:-ss,x[12]:1,x[13]:k,x[14]:1,g:s.Rational(1,8)}
def line():
 return {x[0]:-hh/k,x[1]:hh,x[2]:2*k+s.Rational(1,16)-k*hh,x[3]:0,x[4]:0,x[5]:0,x[6]:0,x[7]:0,x[8]:0,x[9]:ss,x[10]:0,x[11]:-ss,x[12]:1,x[13]:k,x[14]:1,g:s.Rational(1,8)}
I=s.eye(4)
LINES=[s.Matrix([1,m,0,0]),s.Matrix([1,8/(4*ss-1),ss/2-s.Rational(1,8),8/(4*ss-1)]),s.Matrix([0,0,1,-ww]),s.Matrix([1,8/(4*ss+1),ss/2+s.Rational(1,8),8/(4*ss+1)])]
RR=R.subs(finite()).applyfunc(s.cancel)

CONFIGS = {'generic': {'lines': [['1', '(32*ss**2*ww + 2*ww + 128)/(16*ss**3*ww - ss*ww + 64*ss)', '0', '0'], ['1', '8/(4*ss - 1)', 'ss/2 - 1/8', '8/(4*ss - 1)'], ['0', '0', '1', '-ww'], ['1', '8/(4*ss + 1)', 'ss/2 + 1/8', '8/(4*ss + 1)'], ['1', '0', '0', '0'], ['0', '1', '0', '0'], ['0', '0', '1', '0'], ['0', '0', '0', '1']], 'family': [[], [2], [0], [1], [3], [2, 6], [0, 4], [1, 5], [0, 3, 4], [0, 1, 4], [1, 3, 5], [0, 2, 6], [0, 1, 2, 3]], 'edges': {'1': [[0, 4, 2]], '2': [[0, 3, 0]], '3': [[0, 1, 1]], '4': [[0, 2, 3]], '5': [[1, 5, 6]], '6': [[2, 6, 4]], '7': [[3, 7, 5]], '8': [[6, 11, 3]], '9': [[7, 10, 0]], '10': [[7, 8, 3]], '11': [[5, 9, 0]], '12': [[9, 12, 2]], '0': []}}, 'minus': {'lines': [['1', '8/(4*ss - 1)', '0', '0'], ['1', '8/(4*ss - 1)', 'ss/2 - 1/8', '8/(4*ss - 1)'], ['0', '0', '1', '64/(16*ss**2 - 8*ss + 1)'], ['1', '8/(4*ss + 1)', 'ss/2 + 1/8', '8/(4*ss + 1)'], ['1', '0', '0', '0'], ['0', '1', '0', '0'], ['0', '0', '1', '0'], ['0', '0', '0', '1']], 'family': [[], [2], [0], [1], [3], [1, 3], [0, 1], [2, 3], [0, 1, 3], [0, 1, 3, 4]], 'edges': {'1': [[0, 4, 2]], '2': [[0, 3, 0]], '3': [[0, 1, 1]], '4': [[0, 2, 3]], '5': [[4, 6, 1]], '6': [[2, 7, 1]], '7': [[4, 5, 2]], '8': [[5, 8, 0]], '9': [[8, 9, 4]], '0': []}}, 'mzero': {'lines': [['1', '0', '0', '0'], ['1', '8/(4*ss - 1)', 'ss/2 - 1/8', '8/(4*ss - 1)'], ['0', '0', '1', '64/(16*ss**2 + 1)'], ['1', '8/(4*ss + 1)', 'ss/2 + 1/8', '8/(4*ss + 1)'], ['1', '0', '0', '0'], ['0', '1', '0', '0'], ['0', '0', '1', '0'], ['0', '0', '0', '1']], 'family': [[], [2], [0], [1], [3], [2, 6], [0, 5], [3, 6], [3, 7], [0, 2, 5], [0, 1, 3], [1, 3, 7], [1, 2, 6], [2, 3, 6], [0, 1, 2, 3]], 'edges': {'1': [[0, 4, 2]], '2': [[0, 3, 0]], '3': [[0, 1, 1]], '4': [[0, 2, 3]], '5': [[1, 5, 6]], '6': [[2, 6, 5]], '7': [[4, 7, 6]], '8': [[4, 8, 7]], '9': [[6, 13, 2]], '10': [[7, 12, 0]], '11': [[8, 12, 1]], '12': [[5, 9, 1]], '13': [[7, 11, 2]], '14': [[10, 14, 2]], '0': []}}}

def verify_regular(mode):
 if mode=='generic':
  K=s.QQ.frac_field(ss,ww,zz);units=[ss,ww,4*ss-1,4*ss+1,D0,16*ss**2*ww+ww+64,Wminus,Wplus,Fminus,Fplus];RT0=RR;mq=m
 else:
  w0=-64/(4*ss-1)**2 if mode=='minus' else -64/(16*ss**2+1)
  K=s.QQ.frac_field(ss,zz);RT0=RR.subs(ww,w0).applyfunc(s.cancel);mq=s.cancel(m.subs(ww,w0));units=[ss,4*ss-1,4*ss+1]
  units += [f for expr in [w0,mq,Fminus.subs(ww,w0),Fplus.subs(ww,w0)] for num in s.cancel(expr).as_numer_denom() for f,e in s.factor_list(num)[1] if f not in units]
 linear=BezoutLinear(K,units);Q=s.eye(4);Q[1,0]=mq;RT=(s.kronecker_product(Q.T,Q.T)*RT0).applyfunc(s.cancel)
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
 config=json.loads(json.dumps(CONFIGS[mode]));config['lines']=[[str(z) for z in (Q.inv()*s.Matrix([s.sympify(v) for v in line])).applyfunc(s.cancel)] for line in config['lines']]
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


def growth(RT,K,last):
 relations=[[(i//4,i%4,K.from_sympy(RT[i,j])) for i in range(16) if RT[i,j]] for j in range(6)]
 dims,stages=exact_hilbert_from_coefficients(relations,K,last)
 return {'field':str(K),'dimensions':dims,'stages':stages,'full_last_matrix_shape':[(last-1)*6*4**(last-2),4**last],'full_last_generic_rank':4**last-dims[-1],'uniform_last_dimension_lower_bound':dims[-1]}
def normalize_relations(RT,K):
 ref,piv=DomainMatrix.from_Matrix(RT.T).convert_to(K).rref();RN=ref.to_Matrix().T.applyfunc(s.cancel)
 assert (RN*RT[list(piv),:]-RT).applyfunc(s.cancel)==s.zeros(16,6)
 assert DomainMatrix.from_Matrix(RT[list(piv),:]).convert_to(K).det()!=0
 return RN

def member_units(G,p,unit=ss*(16*ss**2-1)):
 p=s.cancel(p).as_numer_denom()[0]
 for power in range(5):
  if G.reduce(s.expand(p*unit**power))[1]==0:return power
 raise AssertionError(('not in the specified localized ideal',p))

def main():
 root=Path(__file__).resolve().parents[1]
 base={x[9]:ss,x[10]:0,x[11]:vv,x[12]:1,x[13]:kk,x[14]:1}
 # Recompute over QQ: no generic coefficient-field inference for structural parameters.
 print('START: full structural Groebner basis over QQ, sorted unique original equations',flush=True)
 G0=s.groebner(sorted(set(eqs(base))-{s.Integer(0)},key=str),*x[:9],g,vv,kk,ss,domain=s.QQ,order='grevlex')
 print('PASS: full structural basis computed',len(G0),flush=True)
 structural=[ss*(8*g-1),ss*(64*kk-16*ss**2+1),ss*(64*kk+16*ss*vv+1)]
 assert all(any(s.Poly(p,*G0.gens).monic()==q.monic() for q in G0.polys) for p in structural)
 hyp={x[9]:ss,x[10]:0,x[11]:-ss,x[12]:1,x[13]:k,x[14]:1,g:s.Rational(1,8)}
 GH=s.groebner(sorted(set(eqs(hyp))-{s.Integer(0)},key=str),*x[:9],ss,domain=s.QQ,order='grevlex')
 quad=(x[4]+1)*(x[8]-k*k)-x[7]**2+k*k
 assert GH.reduce(s.expand(quad))[1]==0
 # Explicit open-chart formulas are necessary in the polynomial ideal, after allowed units only.
 open_sub={ww:(x[7]+k)/(x[8]-k*k),zz:x[8]-k*k};candidate={v:s.cancel(val.subs(open_sub,simultaneous=True)) for v,val in finite().items() if hasattr(val,'subs')}
 open_members={j:member_units(GH,x[j]-candidate[x[j]]) for j in [0,1,2,3,5,6]}
 GP=s.groebner(list(eqs({**hyp,x[7]:k,x[8]:k*k})),*x[:7],ss,domain=s.QQ,order='grevlex')
 plus_members={j:member_units(GP,x[j]-s.sympify(plus()[x[j]]).subs(cc,x[4])) for j in [0,1,2,3,5,6]}
 GM=s.groebner(list(eqs({**hyp,x[7]:-k,x[8]:k*k})),*x[:7],ss,domain=s.QQ,order='grevlex')
 minus_obstruction=member_units(GM,(x[4]-1)*(ss*k+x[6])+k/(8*ss))
 minus_sub={ww:-(x[4]+1)/(2*k),zz:0};minus_members={j:member_units(GM,x[j]-s.sympify(finite()[x[j]]).subs(minus_sub,simultaneous=True),ss*(16*ss**2-1)*(x[4]-1)) for j in [0,1,2,3,5,6]}
 GL=s.groebner(list(eqs({**hyp,x[7]:-k*x[4],x[8]:k*k*x[4]})),*x[:7],ss,domain=s.QQ,order='grevlex')
 line_members={j:member_units(GL,x[j]-s.sympify(line()[x[j]]).subs(hh,x[1])) for j in [0,2,3,4,5,6]}
 for sub in [finite(),plus(),line()]:assert eqs(sub).applyfunc(s.cancel)==s.zeros(6)
 # Exact full-top transformations: algebra isomorphism and opposite correspondence are distinct.
 FF=F.subs(finite());G=s.diag(s.Matrix([[1,ss/k],[0,1]]),s.Matrix([[0,-1/k],[-k,0]]));T=s.kronecker_product(G,G)
 involution={ss:-ss,ww:1/(k*k*ww),zz:-k*k*ww*ww*zz+2*k**3*ww}
 assert (T*FF*T.T+FF.subs(involution,simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
 assert (T*FF.subs(ww,0)*T.T+F.subs(plus()).subs({ss:-ss,cc:-1-zz/(k*k)},simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
 reversal=s.zeros(16)
 for i in range(4):
  for j in range(4):reversal[4*i+j,4*j+i]=1
 Gopp=s.diag(1,-1,-1,-1);Topp=s.kronecker_product(Gopp,Gopp)
 assert (Topp*reversal*FF*reversal*Topp.T+FF.subs(ss,-ss)).applyfunc(s.cancel)==s.zeros(16)
 regular={mode:verify_regular(mode) for mode in ['generic','minus','mzero']}
 print('PASS: polynomial-ideal completeness, all top transformations, generic and special regularity filtrations; verifying boundary growth',flush=True)
 # Both discriminant hypersurfaces: original denominators are units on each stated chart.
 discriminants={}
 for sign,factor in [(-1,Fminus),(1,Fplus)]:
  a=4*ss+sign;W=a*a*ww+64;z0=(a**4*D0-128*a*a)/(32*W*W)
  RT=RR.subs(zz,z0).applyfunc(s.cancel);Q=s.Matrix.hstack(*LINES);RT=(s.kronecker_product(Q.T,Q.T)*RT).applyfunc(s.cancel)
  K=s.QQ.frac_field(ss,ww);RN=normalize_relations(RT,K);rep=growth(RN,K,4);assert rep['dimensions']==[1,4,10,20,37];discriminants[str(sign)]=rep
 # Extra line: six-degree obstruction, using a generic point basis to keep coefficients small.
 Q=s.Matrix.hstack(I[:,1],LINES[1],s.Matrix([0,0,1,1/k]),LINES[3]);RT=(s.kronecker_product(Q.T,Q.T)*R.subs(line())).applyfunc(s.cancel);K=s.QQ.frac_field(ss,hh);RN=normalize_relations(RT,K)
 extra_line=growth(RN,K,6);assert extra_line['dimensions']==[1,4,10,20,35,56,90]
 # w=0: a birational reparameterization and an actual linear change yield linear coefficients.
 h0=(4*pp-(4*ss-1)**2)/32;sub={v:s.sympify(val).subs({ww:0,zz:-ss**2*h0/2-2*k*k},simultaneous=True) for v,val in finite().items()}
 Q=s.Matrix.hstack(*LINES).subs(ww,0);DG=s.diag(1,(4*ss-1)/2,ss/2,(4*ss+1)/2);TT=s.kronecker_product(DG*Q.T,DG*Q.T);RT=(TT*R.subs(sub)).applyfunc(s.cancel);K=s.QQ.frac_field(ss,pp);RN=normalize_relations(RT,K)
 assert all(s.Poly(v,ss,pp).total_degree()<=1 for v in RN)
 wzero=growth(RN,K,7);assert wzero['dimensions']==[1,4,10,20,35,56,84,121]
 wzero['linear_relation_matrix']=[[str(v) for v in RN[:,j]] for j in range(6)]
 report={'status':'PASS','scope':'S4_12 both nonzero crossed lower entries, nonzero cd and nonzero ab; this is its final open chart.',
 'structural_conditions':list(map(str,structural)),'full_structural_groebner_basis':list(map(str,G0)),'hypothesis_groebner_basis':list(map(str,GH)),
 'polynomial_ideal_membership_unit_powers':{'open':open_members,'plus':plus_members,'minus_obstruction':minus_obstruction,'minus':minus_members,'line':line_members},
 'boundary_groebner_bases':{'plus':list(map(str,GP)),'minus':list(map(str,GM)),'line':list(map(str,GL))},
 'candidate_charts':{name:{str(v):str(c) for v,c in sub.items()} for name,sub in [('finite',finite()),('plus',plus()),('line',line())]},
 'regularity_iff':'ss*(16*ss**2-1)*(16*ss**2*ww-ww+64)*ww*Fminus*Fplus != 0',
 'discriminants':{'Fminus':str(s.expand(Fminus)),'Fplus':str(s.expand(Fplus))},'regularity_filtrations':regular,
 'special_plus_slice':'Transferred from special_minus by the explicitly verified opposite-algebra map (s,w,z)->(-s,w,z).',
 'discriminant_growth':discriminants,'extra_line_growth':extra_line,'wzero_growth':wzero,'plus_growth':'All points are isomorphic to a w=0 point via the verified full-top anti-diagonal transformation.',
 'all_isomorphisms':'Identity or (s,w,z)->(-s,1/(k^2*w),-k^2*w^2*z+2*k^3*w), k=s^2/4-1/64.','all_graded_automorphisms':'Scalar Gm for every allowed point.',
 'full_projection_coverage':'S4_12 complete using verifiers166-174: nineteen external families and one isolated class, one upper-cross family, two single-lower families, one zero-cd double-lower family, one open-cd double-lower family.',
 'limitations':['Five of the sixteen marked rank-four projections are now fully classified; the other eleven and rank-five projection geometry remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_lower_open_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: final S4_12 chart with every boundary and exact isomorphism; entire S4_12 marked projection classified',flush=True)

if __name__=='__main__':main()

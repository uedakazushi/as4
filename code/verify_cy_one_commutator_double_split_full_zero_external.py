"""Complete four-cross S4_22 stratum with both external coefficients zero."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_external_both import x,g,A,B,D,U,Km,F
from verify_cy_one_commutator_double_split_cross_triple_reduction import R
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_x_full22 import exact_hilbert_from_coefficients
ss,tt,hh,kk=s.symbols('ss tt hh kk');y,z,r=s.symbols('y z r');delta,theta=s.symbols('delta theta')
chart={x[9]:ss,x[10]:1,x[11]:1,x[12]:hh,x[13]:kk,x[14]:tt}
b=B[4,:].subs(chart);DD=D.subs(chart)
Q=(DD-b.T*DD[1,:]-DD[:,1]*b+DD[1,1]*b.T*b).applyfunc(s.expand)
base={x[9]:0,x[10]:1,x[11]:1,x[12]:s.Rational(1,64),x[13]:s.Rational(1,64),x[14]:0,g:s.Rational(1,8)}

def normal():return {**base,**dict(zip(x[:9],[4096*y,4096*z,4096*y,64*z,y,64*y,64*z,z,y]))}

rr=R.subs(normal(),simultaneous=True).applyfunc(s.cancel)

def verify_candidates():
 assert Q[0,0].subs(ss,0)==-4*(hh-kk)
 eqs=sorted(set(s.expand(a.subs({ss:0,tt:0,kk:hh})) for a in Q),key=str)
 GB=s.groebner(eqs,*x[:9],g,hh,domain=s.QQ,order='grevlex')
 pp=x[5]-64*x[7];qq=x[6]-64*x[8];rr0=64*(x[7]-x[8])
 targets=[(pp-qq)*(pp+qq),(pp-qq)*(qq-rr0),x[0]-128*x[5]+4096*x[8],x[1]-64*x[5]-64*x[6]+4096*x[8],
 x[2]-64*x[5]-64*x[6]+4096*x[7],x[3]-x[5]-64*x[7]+64*x[8],x[4]-x[5]/64+x[6]/64-x[7],g-s.Rational(1,8),hh-s.Rational(1,64)]
 assert all(GB.reduce(s.expand(a))[1]==0 for a in targets)
 rev=s.groebner(targets,*x[:9],g,hh,domain=s.QQ,order='grevlex');assert all(rev.reduce(a)[1]==0 for a in eqs)
 # The p=q component, parametrized without localization.
 red={x[5]:r+64*z-64*y,x[6]:r,x[7]:z,x[8]:y}
 red.update({x[0]:128*red[x[5]]-4096*y,x[1]:64*red[x[5]]+64*r-4096*y,x[2]:64*red[x[5]]+64*r-4096*z,
 x[3]:red[x[5]]+64*z-64*y,x[4]:red[x[5]]/64-r/64+z})
 for values in [{**base,**red},normal()]:assert Q.subs({ss:0,tt:0,hh:s.Rational(1,64),kk:s.Rational(1,64),g:s.Rational(1,8)}).subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(6)
 rs=R.subs({**base,**red},simultaneous=True).applyfunc(s.cancel);K=s.QQ.frac_field(y,z,r)
 rels=[[(i//4,i%4,K.from_sympy(rs[i,j])) for i in range(16) if rs[i,j]] for j in range(6)]
 dimensions,steps=exact_hilbert_from_coefficients(rels,K,3);assert dimensions==[1,4,10,22]
 return {'field':'QQ','order':'grevlex','variables':list(map(str,[*x[:9],g,hh])),'basis':list(map(str,GB)),
 'equivalent_factored_system':list(map(str,targets)),'two_components':['p=q','p=-q and q=r, equivalently x5=64*x8 and x6=64*x7'],
 'excluded_hyperplane':{'parametrization':{str(a):str(b) for a,b in red.items()},'field':'QQ(y,z,r)','dimensions':dimensions,'steps':steps,
 'uniform_lower_bound':'The original polynomial degree3 relation matrix has generic rank42, so every point of this affine three-space has dim A3>=22.'},
 'intersection':'On the remaining plane the excluded hyperplane is exactly y=z.'}

class CoordinateLinear(BezoutLinear):
 """Unit row elimination with unimodular column combinations; kernel bases, not monomial quotient bases."""
 def quotient(self,matrix):
  K=self.K;active=[dict(r) for r in matrix.to_dod().values() if r];piv=[];rows=[];values=[];T=DomainMatrix.eye(matrix.shape[1],K).to_dod();ops=[]
  while active:
   choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if v.numer.is_ground and v.denom.is_ground]
   if not choices:choices=[(len(row),i,j) for i,row in enumerate(active) for j,v in row.items() if self.isunit(v)]
   if not choices:
    combined=self.combine_rows(active)
    if combined:active.append(combined);continue
    combined=None
    for col in sorted({j for row in active for j in row}):
     entries=[(i,row[col]) for i,row in enumerate(active) if row.get(col,K.zero)]
     for at,(i,value) in enumerate(entries):
      for j,other in entries[at+1:]:
       n1,d1=s.cancel(K.to_sympy(value)).as_numer_denom();n2,d2=s.cancel(K.to_sympy(other)).as_numer_denom()
       for variable in sorted(n1.free_symbols|n2.free_symbols,key=str):
        try:ca,cb,gcd=s.gcdex(n1,n2,variable)
        except (ValueError,NotImplementedError):continue
        ca=s.cancel(ca*d1);cb=s.cancel(cb*d2)
        if not self.isunit(K.from_sympy(gcd)):continue
        if not all(self.isunit(K.from_sympy(s.denom(vv))) for vv in [ca,cb]):continue
        ca=K.from_sympy(ca);cb=K.from_sympy(cb);row={key:ca*val for key,val in active[i].items()}
        for key,val in active[j].items():row[key]=row.get(key,K.zero)+cb*val
        row={key:val for key,val in row.items() if val};assert row[col]==K.from_sympy(gcd)
        combined=row;self.combination_log.append({'method':'Bezout over parameter field, all multiplier denominators checked as localization units','variable':str(variable),'entries':[str(K.to_sympy(value)),str(K.to_sympy(other))],'coefficients':[str(K.to_sympy(ca)),str(K.to_sympy(cb))],'unit':str(gcd)})
        break
       if combined:break
      if combined:break
     if combined:break
    if combined:active.append(combined);continue
    found=None
    for row in sorted(active,key=len):
     for a,va in row.items():
      for b,vb in row.items():
       if a==b:continue
       for c in [1,-1,2,-2,4,-4,8,-8,16,-16,32,-32,64,-64]:
        value=vb+c*va
        if value and self.isunit(value):found=(a,b,K(c),value);break
       if found:break
      if found:break
     if found:break
    if not found:
     block=None
     for row in sorted(active,key=len):
      entries=list(row.items())
      for at,(a,va) in enumerate(entries):
       for b,vb in entries[at+1:]:
        n1,d1=s.cancel(K.to_sympy(va)).as_numer_denom();n2,d2=s.cancel(K.to_sympy(vb)).as_numer_denom()
        for variable in sorted(n1.free_symbols|n2.free_symbols,key=str):
         try:ca,cb,gcd=s.gcdex(n1,n2,variable)
         except (ValueError,NotImplementedError):continue
         ca=s.cancel(ca*d1);cb=s.cancel(cb*d2);gg=K.from_sympy(gcd)
         if not self.isunit(gg):continue
         if not all(self.isunit(K.from_sympy(s.denom(vv))) for vv in [ca,cb]):continue
         ca=K.from_sympy(ca);cb=K.from_sympy(cb);assert ca*va+cb*vb==gg
         block=(a,b,ca,cb,-vb/gg,va/gg);break
        if block:break
       if block:break
      if block:break
     if not block:raise AssertionError(('no unimodular unit combination',matrix.shape,[[str(K.to_sympy(v)) for v in row.values()] for row in active[:2]]))
     a,b,ca,cb,da,db=block;assert a not in piv and b not in piv and ca*db-cb*da==K.one
     for row in active+rows+list(T.values()):
      olda=row.get(a,K.zero);oldb=row.get(b,K.zero)
      for col,val in [(a,ca*olda+cb*oldb),(b,da*olda+db*oldb)]:
       if val:row[col]=val
       else:row.pop(col,None)
     ops.append({'columns':[a,b],'block':[[str(K.to_sympy(ca)),str(K.to_sympy(da))],[str(K.to_sympy(cb)),str(K.to_sympy(db))]],'determinant':1,'unit':str(gcd)})
     continue
    a,b,c,value=found;assert a not in piv and b not in piv
    for row in active+rows:
     val=row.get(b,K.zero)+c*row.get(a,K.zero)
     if val:row[b]=val
     else:row.pop(b,None)
    for row in T.values():
     val=row.get(b,K.zero)+c*row.get(a,K.zero)
     if val:row[b]=val
     else:row.pop(b,None)
    ops.append({'target_column':b,'source_column':a,'coefficient':str(K.to_sympy(c)),'new_unit':str(K.to_sympy(value))})
    continue
   _,i,col=min(choices);row=active.pop(i);value=row[col];values.append(str(K.to_sympy(value)));row={j:v/value for j,v in row.items()};piv.append(col);rows.append(row)
   new=[]
   for other in active:
    c=other.get(col,K.zero)
    if c:
     other=dict(other)
     for j,v in row.items():
      val=other.get(j,K.zero)-c*v
      if val:other[j]=val
      else:other.pop(j,None)
    if other:new.append(other)
   active=new
  free=[i for i in range(matrix.shape[1]) if i not in piv];coord={j:{i:K.one} for i,j in enumerate(free)}
  for col,row in reversed(list(zip(piv,rows))):
   out={}
   for j,v in row.items():
    if j==col:continue
    for kk,c in coord[j].items():out[kk]=out.get(kk,K.zero)-v*c
   coord[col]={j:v for j,v in out.items() if v}
  C=DomainMatrix({j:row for j,row in coord.items() if row},(matrix.shape[1],len(free)),K)
  transform=DomainMatrix(T,(matrix.shape[1],matrix.shape[1]),K);C=transform*C
  self.representatives=transform.inv().extract(free,list(range(matrix.shape[1])))
  assert (self.representatives*C-DomainMatrix.eye(len(free),K)).is_zero_matrix
  assert all(self.isunit(K.from_sympy(s.denom(s.cancel(K.to_sympy(v))))) for row in self.representatives.to_dod().values() for v in row.values())
  assert (matrix*C).is_zero_matrix
  return C,free,{'shape':matrix.shape,'rank':len(piv),'pivots':piv,'values':values,'free_in_transformed_coordinates':free,'unimodular_column_operations':ops,'kernel_basis_not_monomial_quotient':True}


def verify_regular():
 change=s.diag(1,64,8,8)
 RR=(s.kronecker_product(change,change)*rr.subs({y:(theta+delta)/1024,z:(theta-delta)/1024},simultaneous=True)).applyfunc(s.cancel)
 K=s.QQ.frac_field(delta,theta);linear=CoordinateLinear(K,[delta]);mat=DomainMatrix.from_Matrix(RR.T).convert_to(K)
 E,_,rep=linear.quotient(mat);ee=E.to_dod();relations=[[(i//4,i%4,ee[i][j]) for i in ee if j in ee[i]] for j in range(E.shape[1])]
 dims=[1,4];bases={0:[{():K.one}],1:[{(i,):K.one} for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,val in mult.get(4*pre+i,{}).items():row[4*k+j]=row.get(4*k+j,K.zero)+c*val
    row={j:val for j,val in row.items() if val}
    if row:data[len(relations)*pre+ell]=row
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat)
  history[n]=C.to_dod();bases[n]=[]
  reps=linear.representatives.to_dod()
  for index in range(len(free)):
   row=reps[index]
   out={}
   for j,c in row.items():
    for word,val in bases[n-1][j//4].items():out[word+(j%4,)]=out.get(word+(j%4,),K.zero)+c*val
   bases[n].append({word:val for word,val in out.items() if val})
  assert len(bases[n])==len(free);dims.append(len(free));reports.append(report);print('DUAL DEGREE',n,len(free),flush=True)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,val in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*val
   out={j:val for j,val in new.items() if val}
  return out
 for n in range(6):
  for j,wordcomb in enumerate(bases[n]):
   out={}
   for word,val in wordcomb.items():
    for i,c in evaluate(word).items():out[i]=out.get(i,K.zero)+c*val
   assert {i:c for i,c in out.items() if c}=={j:K.one},(n,j,{i:str(c) for i,c in out.items() if c})
 def pair(left,right):return sum((lc*rc*evaluate(lw+rw).get(0,K.zero) for lw,lc in left.items() for rw,rc in right.items()),K.zero)
 pairings=[]
 for n in range(1,4):
  matrix=s.Matrix([[K.to_sympy(pair(left,right)) for right in bases[4-n]] for left in bases[n]]);det=s.factor(matrix.det());print('PAIR',n,det,flush=True);assert linear.isunit(K.from_sympy(det));pairings.append({'matrix':str(matrix),'determinant':str(det)})
 I=s.eye(4);lines=[I[:,i] for i in range(4)]+[s.Matrix([1,0,-1,1]),s.Matrix([1,-1,1,0])];family=[[],[0],[1],[2],[3],[0,1],[1,4],[2,3],[3,5],[0,1,2,3]]
 def left(vv,wordcomb):
  out={}
  for i,cc in enumerate(vv):
   if not cc:continue
   cc=K.from_sympy(cc)
   for word,coef in wordcomb.items():
    for j,val in evaluate((i,)+word).items():out[j]=out.get(j,K.zero)+cc*coef*val
  return {j:val for j,val in out.items() if val}
 ideals={};checks={};ireps={}
 for ind,ls in enumerate(family):
  ideals[ind]=[0];checks[ind]={};ireps[ind]=[]
  for n in range(1,5):
   rows=[left(lines[i],word) for i in ls for word in bases[n-1]];mat=DomainMatrix({i:val for i,val in enumerate(rows) if val},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[ind].append(report['rank']);checks[ind][n]=C;ireps[ind].append(report)
  ideals[ind].append(0);print('IDEAL',ind,ideals[ind],flush=True)
 edges={1:(0,1,0),2:(0,2,1),3:(0,3,2),4:(0,4,3),5:(1,6,1),6:(2,7,4),7:(3,8,3),8:(4,5,5)}
 for ind,(jj,kk,xx) in edges.items():
  for yy in family[kk]:
   row={}
   for j,cc in enumerate(lines[yy]):
    if not cc:continue
    for n,val in left(lines[xx],{(j,):K.one}).items():row[n]=row.get(n,K.zero)+K.from_sympy(cc)*val
   assert (DomainMatrix({0:row},(1,dims[2]),K)*checks[jj][2]).is_zero_matrix
  assert all(ideals[kk][n]==dims[n]-ideals[ind][n+1]+ideals[jj][n+1] for n in range(5))
 Ma=s.zeros(4);Ma[2:4,0:2]=s.Matrix([[1-delta,1+delta],[1+delta,1-delta]])
 Mc=s.zeros(4);Mc[0:2,2:4]=s.Matrix([[-delta-1,delta-1],[delta-1,-delta-1]])
 for M,rows,cols in [(Ma,[2,3],[0,1]),(Mc,[0,1],[2,3])]:
  assert (E.transpose()*DomainMatrix.from_Matrix(s.Matrix(list(M))).convert_to(K)).is_zero_matrix
  print('MISSINGDET',s.factor(M[rows,cols].det()),flush=True)
 hp=[0,3,6,4,1,0]
 for ind in [5,7]:
  assert ideals[ind]==[0,2,5,4,1,0]
  assert all(hp[n]==dims[n]-hp[n+1]+ideals[ind][n+1] for n in range(5))
 assert all(ideals[9][n]==dims[n]-ideals[9][n+1]+hp[n+1] for n in range(5))
 return {'parameters':'delta=512*(y-z), theta=512*(y+z)','generator_change':str(change),'localization_units':['delta'],
 'dimensions':dims,'quotient_eliminations':reports,'Frobenius_pairings':pairings,
 'quotient_basis_representatives':{n:[{' '.join(map(str,word)):str(K.to_sympy(value)) for word,value in vector.items()} for vector in basis] for n,basis in bases.items()},
 'basis_verification':'Each quotient representative evaluates to its coordinate unit vector; the original relation matrix times the quotient coordinate map is zero.',
 'lines':[str(line) for line in lines],'ideal_generators':family,'ideal_Hilbert_vectors':ideals,'ideal_eliminations':ireps,'colon_edges':edges,
 'missing_relations':[str(Ma),str(Mc)],'missing_block_determinants':['-4*delta','4*delta'],
 'projective_line_ideal_families':['all hyperplanes containing ab','all hyperplanes containing cd'],'hyperplane_Hilbert_vector':hp,'unit_row_combinations':linear.combination_log}

def verify_orbits():
 from itertools import product
 full=F.subs(normal(),simultaneous=True).applyfunc(s.cancel)
 E0=s.Matrix.hstack(U,Km);EL=(E0.T*E0).inv()*E0.T
 P=s.eye(4);P[0,0]=P[1,1]=0;P[0,1]=P[1,0]=1
 Q=s.eye(4);Q[2,2]=Q[3,3]=0;Q[2,3]=Q[3,2]=1
 S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 records=[]
 for a,b,c in product(range(2),repeat=3):
  C=S**c*P**a*Q**b;Z=s.kronecker_product(C,C);LL=EL*Z*full*Z.T*EL.T;eta=2*LL[0,3];bb=(LL[4,5:]/eta).applyfunc(s.cancel)
  u0,v0=bb[1],bb[2];T=s.diag(1/v0,u0,1,u0/v0);N=T*C;eta=s.cancel(eta*(u0/v0)**2)
  Z=s.kronecker_product(N,N);NF=(Z*full*Z.T/eta).applyfunc(s.cancel);L0=(EL*NF*EL.T).applyfunc(s.cancel);newy=L0[3,9];newz=L0[3,8]
  assert L0[4,5:]==s.Matrix([[0,1,1,s.Rational(1,64),s.Rational(1,64),0]])
  assert (NF-full.subs({y:newy,z:newz},simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
  assert (newy,newz) in [(y,z),(-y,-z)]
  records.append({'component':[a,b,c],'matrix':str(N),'normalization':str(eta),'parameter_action':[str(newy),str(newz)]})
 stabilizer=s.Matrix([[0,0,0,8],[0,0,s.Rational(1,8),0],[s.Rational(1,8),0,0,0],[0,8,0,0]])
 assert stabilizer**4==s.eye(4) and stabilizer**2!=s.eye(4)
 Z=s.kronecker_product(stabilizer,stabilizer);assert (Z*full*Z.T+full).applyfunc(s.cancel)==s.zeros(16)
 assert len([row for row in records if row['parameter_action']==['y','z']])==4
 return {'all_eight_components':records,'isomorphism_iff':'(y_prime,z_prime)=(y,z) or(-y,-z).',
 'full_automorphisms':'Gm x C4 for every y!=z; no additional sign component can fix a nonzero parameter pair.',
 'order_four_generator':str(stabilizer),'generator_top_normalization':-1,
 'quotient_coordinates':['(y+z)/(y-z)','(y-z)^2'],'quotient':'A1 x Gm'}

def main():
 root=Path(__file__).resolve().parents[1];candidates=verify_candidates();print('CANDIDATES PASS',flush=True)
 regular=verify_regular();orbits=verify_orbits()
 report={'status':'PASS','scope':'All S4_22 four-cross candidates with both external coefficients zero.',
 'candidate_reduction':candidates,'normal_form':{str(a):str(b) for a,b in normal().items()},'regularity_iff':'y!=z',
 'regularity_certificate':regular,'full_isomorphisms_and_automorphisms':orbits,
 'limitations':['Four-cross strata with at least one external coefficient nonzero remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_zero_external_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete zero-external four-cross stratum; (A2 minus diagonal)/sign; all Aut Gm x C4',flush=True)
if __name__=='__main__':main()

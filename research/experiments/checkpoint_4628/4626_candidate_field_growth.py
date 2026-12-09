from pathlib import Path
import sys,json,itertools,functools,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from diagonal_original_sources import fresh_diagonal_sources
CTX=fmpq_mpoly_ctx.get(('tt','ii'),ordering='lex');tt,ii=CTX.gens();Z=CTX.constant(0);O=CTX.constant(1)
class Field:
 def __init__(self,coeff):
  self.m=len(coeff)-1;self.d=2*self.m;self.h=sum(((fmpq(a)+fmpq(b)*ii)*tt**k for k,(a,b) in enumerate(coeff)),Z);self.imod=ii*ii+1
 def norm(self,a):return (a%self.h)%self.imod
 def mul(self,a,b):return self.norm(a*b)
 def vec(self,a):
  v=[fmpq(0)]*self.d
  for (a,b),c in a.to_dict().items():assert a<self.m and b<2;v[a+self.m*b]=c
  return v
 def poly(self,v):return sum((c*tt**(j%self.m)*ii**(j//self.m) for j,c in enumerate(v) if c),Z)
 def regular(self,a):return fmpq_mat([self.vec(self.mul(a,tt**(j%self.m)*ii**(j//self.m))) for j in range(self.d)]).transpose()
 def eval(self,coeff,u):
  v=Z
  for c in reversed(coeff):v=self.mul(v,u)+fmpq(c)
  return v

def simplify(rec,fac):
 K=Field(fac['coefficients']);W=[K.eval(p,tt) for p in rec['W_coordinates']];best=None
 for label,u in [('W4',W[4]),('W3',W[3]),('W0',W[0]),('W3+W4',W[3]+W[4]),('T',tt)]:
  powers=[O]
  for j in range(1,K.m+1):powers.append(K.mul(powers[-1],u))
  A=fmpq_mat([K.vec(K.mul(p,phase)) for phase in [O,ii] for p in powers[:-1]]).transpose()
  if A.rank()!=K.d:continue
  B=fmpq_mat([K.vec(p) for p in [powers[-1]]+W+[tt]]).transpose();X=A.solve(B,algorithm='dixon');assert A*X==B
  coeff=[[-X[k,0],-X[k+K.m,0]] for k in range(K.m)]+[[fmpq(1),fmpq(0)]]
  bit=sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for row in coeff for c in row)+sum(int(c.numerator).bit_length()+int(c.denominator).bit_length() for c in X.entries())
  if best is None or bit<best[0]:best=(bit,label,coeff,X)
 bit,label,coeff,X=best;F=Field(coeff);newW=[F.poly([X[k,j] for k in range(F.d)]) for j in range(1,9)]
 return F,newW,{'primitive':label,'coefficient_complexity':bit,'polynomial':[[str(c) for c in row]for row in coeff],'W_coordinates':[[str(c) for c in F.vec(w)]for w in newW]}

def relations(rec,K,W,source,family):
 n=fmpq(rec['n']);vals=[K.h.context().constant(n)]+W+[O]
 @functools.cache
 def mono(ex):
  v=O
  for a,e in zip(vals,ex):
   for j in range(e):v=K.mul(v,a)
  return v
 def evaluate(p):return sum((c*mono(ex) for ex,c in p.to_dict().items()),Z)
 V=[evaluate(p) for p in source['V']];pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[Z]*12 for _ in range(12)]
 for row,(i,j) in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((fmpq_mpoly(c,pc)(n,n,0)*V[k] for k,c in enumerate(row) if c!='0'),Z);C[j][i]=-C[i][j]
 half=fmpq(1,2);LL=[[Z]*12 for _ in range(16)]
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-1)],[(11,half),(14,half)],[(15,1),(2,-half),(8,-half)],[(5,1),(10,1),(0,n),(2,n/2),(8,n/2)]]):
  for row,c in terms:LL[row][col]=CTX.constant(c)
 for col,(i,j) in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
 RR=[[sum((K.mul(LL[i][j],C[j][ell]) for j in range(12)),Z) for ell in range(6)] for i in range(16)]
 return [[(i,j,RR[4*i+j][ell]) for i in range(4) for j in range(4) if RR[4*i+j][ell]] for ell in range(6)]

def exact_quotient(K,rows,ncols):
 # Field row reduction; every pivot inverse is a fresh exact QQ regular-representation solve.
 piv={};src=[]
 for ri,raw in enumerate(rows):
  row=dict(raw)
  for p,b in piv.items():
   c=row.get(p,Z)
   if c:
    for j,v in b.items():row[j]=row.get(j,Z)-K.mul(c,v)
    row={j:v for j,v in row.items() if v}
  if not row:continue
  p=min(row);A=K.regular(row[p]);rhs=fmpq_mat([[1] if j==0 else [0] for j in range(K.d)]);iv=K.poly([c for c in A.solve(rhs).entries()]);assert K.mul(row[p],iv)==O
  row={j:K.mul(c,iv) for j,c in row.items()};piv[p]=row;src.append(ri)
 free=[j for j in range(ncols) if j not in piv];coords={j:{k:O} for k,j in enumerate(free)}
 for p,row in reversed(list(piv.items())):
  acc={}
  for j,c in row.items():
   if j==p:continue
   for k,v in coords[j].items():acc[k]=acc.get(k,Z)-K.mul(c,v)
  coords[p]={k:v for k,v in acc.items() if v}
 for row in rows:
  acc={}
  for j,c in row.items():
   for k,v in coords[j].items():acc[k]=acc.get(k,Z)+K.mul(c,v)
  assert all(not v for v in acc.values())
 return coords,{'rank':len(piv),'dimension':len(free),'free_columns':free,'source_rows':src,'all_source_rows_zero':True}

if __name__=='__main__':
 st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));records=json.load(open('work/4625_reduced_candidate_coordinates.json'));out=[]
 wanted=sys.argv[1:] or ['0','7','5/3','2','-2']
 for value in wanted:
  rec=next(r for r in records if r['n']==value)
  for fi,fac in enumerate(rec['Gaussian_factors']):
   K,W,data=simplify(rec,fac);print('FIELD_READY',value,fi,K.m,data['primitive'],data['coefficient_complexity'],time.monotonic()-st,flush=True);rels=relations(rec,K,W,source,family);mult={i:{i:O} for i in range(4)};dims=[1,4];degree_records=[]
   for degree in range(2,5):
    rows=[]
    for prefix in range(dims[degree-2]):
     for rel in rels:
      row={}
      for i,j,c in rel:
       for a,v in mult[4*prefix+i].items():row[4*a+j]=row.get(4*a+j,Z)+K.mul(c,v)
      rows.append({j:v for j,v in row.items() if v})
    mult,report=exact_quotient(K,rows,4*dims[-1]);dims.append(report['dimension']);degree_records.append(report);print('NC_GROWTH',value,fi,degree,dims[-1],time.monotonic()-st,flush=True)
   out.append({'n':value,'Gaussian_factor':fi,'field_degree_over_Qi':K.m,'coordinates':data,'dimensions':dims,'quotient_records':degree_records});Path('work/4626_candidate_field_growth.json').write_text(json.dumps(out,indent=2)+'\n')

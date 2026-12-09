from pathlib import Path
import json,itertools,time
from flint import nmod_mat,nmod_poly
st=time.monotonic();p=Path('work/4737_generic_source_block_rank_profile.py');src=p.read_text().split('for degree in [3,4]:')[0];ns={'__name__':'syzygy_probe','__file__':str(p.resolve())};exec(compile(src,str(p),'exec'),ns);q=ns['q'];prime=ns['prime'];mons=[]
for w in itertools.combinations_with_replacement(range(12),3):mons.append(tuple(w.count(j) for j in range(12)))
rows=[]
for pol in q:
 for k in range(12):
  d={}
  for ex,c in pol.items():ee=list(ex);ee[k]+=1;d[tuple(ee)]=c
  rows.append(d)
M=nmod_mat([[r.get(ex,0) for r in rows] for ex in mons],prime);E,rank=M.rref();piv=[next(j for j in range(180) if E[i,j]) for i in range(rank)];free=[j for j in range(180) if j not in set(piv)];ker=[]
for j in free:
 v=[0]*180;v[j]=1
 for i,k in enumerate(piv):v[k]=-int(E[i,j])%prime
 ker.append(v)
assert len(ker)==15;assert M*nmod_mat(ker,prime).transpose()==nmod_mat(364,15,prime);J=[[[ker[c][12*r+k] for c in range(15)] for r in range(15)] for k in range(12)];eq=[]
for k in range(12):
 for i in range(15):
  for l in range(i,15):
   row=[0]*225
   for a in range(15):row[15*i+a]=(row[15*i+a]+J[k][a][l])%prime;row[15*l+a]=(row[15*l+a]+J[k][a][i])%prime
   eq.append(row)
A=nmod_mat(eq,prime);R,rk=A.rref();pv=[next(j for j in range(225) if R[i,j]) for i in range(rk)];fr=[j for j in range(225) if j not in set(pv)];pairings=[]
for j in fr:
 v=[0]*225;v[j]=1
 for i,k in enumerate(pv):v[k]=-int(R[i,j])%prime
 H=nmod_mat([v[15*i:15*i+15] for i in range(15)],prime);pairings.append(H)
report={'status':'FINITE_FIELD_LINEAR_SYZYGY_SELF_DUAL_PAIRING_PROBE_NOT_QQ_PROOF','prime':prime,'parameters':[2,3,7],'linear_syzygy_dimension':len(ker),'pairing_space_dimension':len(pairings),'invertible_pairing_found':False}
for coefficients in [[1]*len(pairings),list(range(1,len(pairings)+1)),[j*j+1 for j in range(len(pairings))]] if pairings else []:
 H=nmod_mat(15,15,prime)
 for a,B in zip(coefficients,pairings):H=H+a*B
 if H.det():
  report['invertible_pairing_found']=True;report['pairing_combination']=coefficients
  for j,B in enumerate(pairings):
   cp=(H.inv()*B).charpoly();report.setdefault('pairing_quotient_charpoly_factors',[]).append({'index':j,'factors':[(list(map(int,f.coeffs())),int(e)) for f,e in cp.factor()[1]]})
  break
report['seconds']=time.monotonic()-st;Path('work/4738_linear_syzygy_pairing_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)

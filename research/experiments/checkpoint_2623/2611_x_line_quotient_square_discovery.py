"""Finite-field discovery ONLY, after the two proved square necessities."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True);prime=1009
literal=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_x_line_squares.json.gz').read_bytes()))
N=s.Matrix([[s.sympify(c,locals={'z':z}) for c in row] for row in literal['basis']['polynomial_kernel']])
kept=[j for j in range(12) if j not in (6,11)]
native=native_pfaffians(N[:,kept],(z,),());ctx=native['context'];g=ctx.gens();P=native['SS']
fw=[2,1,0,0,2,1,2,2,1,1,0,0];vc0=[0,2,1,0,2,1,1,0,2,0,2,1];vc=[vc0[j] for j in kept]
records=[]
for char in range(3):
 sources=[];descriptors=[]
 for ix,p in native['sources']:
  if not p:continue
  for j in range(10):
   for power in range(3):
    if(sum(fw[i] for i in ix)+vc[j]-power)%3==char:
     sources.append(p*g[j]*g[-1]**power);descriptors.append([list(ix),j,power])
 labels=[(j,power) for j in range(10) for power in range(3) if (2*vc[j]-power)%3==char]
 targets=[P*g[j]**2*g[-1]**power for j,power in labels]
 mons=sorted({tuple(map(int,m)) for p in sources for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)}
 def row(p,columns=None):
  out=[0]*(len(mons) if columns is None else len(columns));look=lookup if columns is None else {mons[j]:k for k,j in enumerate(columns)}
  for m,c in p.to_dict().items():
   m=tuple(map(int,m))
   if m in look:out[look[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  return out
 E,rank=nmod_mat([row(p) for p in sources],prime).rref();piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)]
 TT=[row(p) for p in targets];coef=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E
 hits=[]
 for j,(coordinate,power) in enumerate(labels):
  outside=any(tuple(map(int,m)) not in lookup for m in targets[j].to_dict())
  member=not outside and all(not rem[j,k] for k in range(rem.ncols()))
  if member:hits.append({'coordinate':coordinate,'original_coordinate':kept[coordinate],'z_power':power})
 record={'character':char,'source_count':len(sources),'coefficient_columns':len(mons),'rank':rank,'hits':hits}
 print('QUOTIENT_GF_DISCOVERY',record,'seconds',time.monotonic()-start,flush=True)
 if hits:
  order=sorted(range(len(sources)),key=lambda j:len(sources[j].to_dict()))
  ET,rank2=nmod_mat([row(sources[j],piv) for j in order],prime).transpose().rref();assert rank2==rank
  rr=[order[next(j for j in range(ET.ncols()) if ET[k,j])] for k in range(rank)]
  record.update({'source_descriptors':descriptors,'pivot_columns':piv,'source_indices':rr,'monomials':mons})
 records.append(record)
 Path('work/2611_x_line_quotient_square_discovery.json.gz').write_bytes(gzip.compress(json.dumps({'status':'FINITE_FIELD_DISCOVERY_ONLY_NOT_A_QQ_PROOF','prime':prime,'kept':kept,'records':records,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0))

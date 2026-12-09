"""Actual QQ[s]/(s2+c1*s+1)[r] selected matrix and regular QQ representation.

Indices are discovery only. The original phase coefficients are reduced
exactly modulo the complete quadratic, keeping BOTH field coefficients.
2N<=684,eachmatrix<=2m cells;100degree/40000bit,120s/600s/2GiB.
"""
import argparse,base64,gzip,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive

SOURCE='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'
CACHE='research_inputs/first_I_diagonal_general_quadratic_parent_rs_verified495_Pf_rows.json.gz'

def build(case='t2_25over6'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));selector_path=f'work/quadratic_parent_rs_closed_{case}_selector.json';sel=json.load(open(ROOT/selector_path));src=archive(SOURCE)['fresh_full495Pf_via_actual_unit_kernel'];c0,c1,lead=sel['minimal_polynomial'];assert c0==lead==1;variables=sel['actual_original_Pf_index_phase_multiplier_variables'];equations=list(map(tuple,sel['actual_phase_equations']));Nf=len(variables);N=2*Nf;assert N*N<=2000000;ctx=fmpq_mpoly_ctx.get(('r','s'));rr,ss=ctx.gens();minimal=ss*ss+c1*ss+1;zero=fmpq_poly([]);polys=[zero];rows={};pairs={};targetpairs={};used=sorted({i for i,k in variables});pins={selector_path:hashlib.sha256((ROOT/selector_path).read_bytes()).hexdigest(),SOURCE:hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()};maximum_bits=0
 if any(not(ROOT/src['row_files'][i]['path']).exists()for i in used):
  saved=archive(CACHE);assert saved['source_certificate_sha256']==pins[SOURCE]
  for i in used:
   rec=src['row_files'][i];item=saved['rows'][i];raw=base64.b64decode(item['gzip_base64']);assert hashlib.sha256(raw).hexdigest()==rec['sha256'];p=ROOT/rec['path'];p.parent.mkdir(parents=True,exist_ok=True)
   if p.exists():assert p.read_bytes()==raw
   else:p.write_bytes(raw)
 def reduced(co):
  nonlocal maximum_bits
  F=ctx.from_dict({(a,b):fmpq(c)for a,b,c in co});rem=F%minimal;dd=rem.to_dict();assert all(m[1]<=1 and m[0]<=100 for m in dd);out=[]
  for part in range(2):
   d={m[0]:c for m,c in dd.items()if m[1]==part};poly=fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)])
   for c in poly.coeffs():maximum_bits=max(maximum_bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
   assert maximum_bits<=40000;out.append(poly)
  return tuple(out)
 def get(i,m):
  if i not in rows:
   rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];rows[i]={tuple(m):co for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']};pins[rec['path']]=rec['sha256']
  key=(i,m)
  if key not in pairs:pairs[key]=reduced(rows[i].get(m,[]))
  return pairs[key]
 def shifted(m,k):
  if k<0:return m
  if not m[k]:return None
  return tuple(a-int(j==k)for j,a in enumerate(m))
 idcache={}
 def ids(i,m):
  if m is None:return(0,0,0,0)
  key=(i,m)
  if key not in idcache:
   a,b=get(i,m);out=[]
   for poly in [a,b,-b,a-c1*b]:
    if not poly:out.append(0)
    else:out.append(len(polys));polys.append(poly)
   idcache[key]=tuple(out)
  return idcache[key]
 matrixids=[[0]*N for _ in range(N)]
 for i,m in enumerate(equations):
  for j,(source_index,k)in enumerate(variables):
   a,b,minus_b,a_minus_c1b=ids(source_index,shifted(m,k));matrixids[2*i][2*j]=a;matrixids[2*i][2*j+1]=minus_b;matrixids[2*i+1][2*j]=b;matrixids[2*i+1][2*j+1]=a_minus_c1b
 targets=[{tuple(m):co for m,co in src['actual_unit_normalized_original_P_L_targets'][i]}for i in [0,2]];targetids=[]
 for m in equations:
  mt=shifted(m,sel['target_multiplier_phase_index']);out=[[],[]]
  for h in range(2):
   a,b=reduced(targets[h].get(mt,[]))if mt is not None else(zero,zero)
   for part,poly in enumerate([a,b]):
    if poly:out[part].append(len(polys));polys.append(poly)
    else:out[part].append(0)
  targetids.extend(out)
 meta={'status':'EXACT_CLOSED_QUADRATIC_FIELD_MATRIX_ENTRIES_REGULAR_QQ_REPRESENTATION_CANDIDATE_INDICES','case':case,'minimal_polynomial':[1,c1,1],'field_N':Nf,'QQ_N':N,'matrix_cells':N*N,'unique_coefficient_polynomials':len(polys),'maximum_coefficient_bits':maximum_bits,'maximum_r_degree':max(p.degree()for p in polys),'both_field_coefficients_kept':True,'source_field_variables':variables,'source_field_equations':list(map(list,equations)),'target_phase_multiplier':sel['target_multiplier_phase_index'],'seconds':time.monotonic()-st};(ROOT/f'work/quadratic_parent_rs_closed_{case}_matrix_metadata.json').write_text(json.dumps(meta,indent=2)+'\n');assert time.monotonic()-st<600;signal.alarm(0);print('EXACT_CLOSED_FIELD_MATRIX',case,'fieldN',Nf,'QQN',N,'polys',len(polys),'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True)
 return{'polys':polys,'matrixids':matrixids,'targetids':targetids,'variables':[[j,c,0]for j in range(Nf)for c in range(2)],'equations':[[list(m),c]for m in equations for c in range(2)],'pinned_inputs':pins,'N':N,'field_metadata':meta,'get_original_field_Pf_coefficient':get,'reduce_original_coefficient':reduced,'field_targets':targets,'source_record':src,'minimal_coeff_c1':c1}

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--case',default='t2_25over6');a=ap.parse_args();build(a.case)

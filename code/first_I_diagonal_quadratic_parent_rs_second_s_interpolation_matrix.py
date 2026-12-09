"""Fixed actual polynomial-r coefficient matrix for bounded discovery only."""
import argparse,gzip,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly
from first_I_reflected_regular_points import ROOT

GUIDE='work/quadratic_parent_rs_second_s2_rbudget14_reverse_lowweight_schur_finite_probe.json'
SOURCE='work/quadratic_parent_rs_unit_congruence_full495_first_complete.json'
OUTPUT='work/quadratic_parent_rs_rational_s_evaluation_candidates.json'

def build():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));g=json.load(open(ROOT/GUIDE));src=json.load(open(ROOT/SOURCE));variables=[g['actual_Pf_nshift_tshift_variables'][j]for j in g['source_square_variable_indices']];equations=[(tuple(m),a)for m,a,b in g['source_square_coefficient_equations']];assert all(v[2]==0 for v in variables);N=len(variables);assert N==len(equations)and N*N<=2000000
 pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in [GUIDE]};polys=[fmpq_poly([])];matrixids=[];row_cache={};poly_index={};bits=0
 def readrow(i):
  if i not in row_cache:
   rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];data={}
   for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']:
    rr={}
    for a,b,v in co:rr.setdefault(a,{})[b]=fmpq(v)
    data[tuple(m)]=rr
   row_cache[i]=data
  return row_cache[i]
 def getpoly(i,m,a):
  if a<0:return 0
  key=(i,m,a)
  if key not in poly_index:
   pp=readrow(i).get(m,{}).get(a,{})
   if not pp:poly_index[key]=0
   else:
    poly_index[key]=len(polys);polys.append(fmpq_poly([pp.get(j,0)for j in range(max(pp)+1)]))
  return poly_index[key]
 for m,a in equations:matrixids.append([getpoly(i,m,a-shift)for i,shift,unused in variables])
 # Encoded coefficient dictionaries are no longer needed once matrix IDs exist.
 row_cache.clear();poly_index.clear();targetids=[]
 for m,a in equations:
  line=[]
  for index in [0,2]:
   data={tuple(mm):co for mm,co in src['actual_unit_normalized_original_P_L_targets'][index]};pp={b:fmpq(v)for aa,b,v in data.get(m,[])if aa==a}
   if pp:line.append(len(polys));polys.append(fmpq_poly([pp.get(j,0)for j in range(max(pp)+1)]))
   else:line.append(0)
  targetids.append(line)
 # Pin every actual polynomial row used, not a mutable timing metadata file.
 used=sorted({v[0]for v in variables});pins.update({src['row_files'][i]['path']:src['row_files'][i]['sha256']for i in used})
 return {"polys":polys,"matrixids":matrixids,"targetids":targetids,"variables":variables,"equations":equations,"pinned_inputs":pins,"N":N}

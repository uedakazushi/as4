"""QQ(s) coefficient matrix retaining every r coefficient; discovery only."""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
GUIDE='work/global_real_Q_transposed_s_stream_b28_q1,2,3,20,23,24,26_s2_guide.json'
SOURCE='work/global_real_Q_weighted_s_transposed_source.json'
def build():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/SOURCE));g=json.load(open(ROOT/GUIDE));assert not any(g['target_outside_span']);variables=[g['variables'][i]for i in g['active_variable_indices']];eq=g['selected_coefficient_equations'];N=len(variables);assert N==len(eq)and N*N<=2000000
 rows=[{m:{(a,b):fmpq(c)for a,b,c in co}for m,co in row}for row in src['actual_columns']];C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();factor=(r*s-1)*r*(r-1)*(r+1)*(s*s*r-1)*(s*s*r+3);targets=[{m:(C.from_dict({(a,b):fmpq(c)for a,b,c in co})*factor).to_dict()for m,co in row}for row in src['actual_targets_P_ell_m']];polys=[fmpq_poly([])];lookup={():0};cache={}
 def pid(co):
  key=tuple((int(b),str(c))for b,c in sorted(co.items())if c)
  if key not in lookup:lookup[key]=len(polys);dd=dict(key);polys.append(fmpq_poly([fmpq(dd.get(j,'0'))for j in range(max(dd,default=-1)+1)]))
  return lookup[key]
 def entry(i,m,a):
  if a<0:return 0
  key=(i,m,a)
  if key not in cache:cache[key]=pid({b:c for(aa,b),c in rows[i].get(m,{}).items()if aa==a})
  return cache[key]
 matrixids=[[entry(i,m,a-shift)for i,shift,unused in variables]for m,a in eq];targetids=[[pid({b:c for(aa,b),c in row.get(m,{}).items()if aa==a})for row in targets]for m,a in eq];pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in[GUIDE,SOURCE]};signal.alarm(0);print('GLOBAL_REAL_Q_TRANSPOSED_QQr_MATRIX','N',N,'polys',len(polys),'sdegree',max(q.degree()for q in polys),'seconds',time.monotonic()-st,flush=True);return {'N':N,'polys':polys,'matrixids':matrixids,'targetids':targetids,'variables':variables,'equations':eq,'pinned_inputs':pins}
if __name__=='__main__':build()

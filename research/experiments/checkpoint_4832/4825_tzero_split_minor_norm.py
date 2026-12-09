"""Replay one original78minor in the complete six-point coefficient fiber."""
from pathlib import Path
import struct,time
from flint import nmod_mat

def verify_split_minor(matrix,literal):
 st=time.monotonic();p=literal['prime'];fibers=literal['fibers'];rows=literal['positive_minor_row_keys'];keys=literal['positive_minor_source_keys'];assert len(rows)==len(set(rows))==78 and len(keys)==len(set(keys))==78 and len(fibers)==6;rowset=set(rows);keyset=set(keys);power=[[[pow(f[v],k,p) for k in range(256)] for v in ['x','y']] for f in fibers];cols={}
 with Path(matrix).open('rb') as f:
  def exact(n):
   b=f.read(n)
   if len(b)!=n:raise ValueError('TRUNCATED_MATRIX')
   return b
  def u32():return struct.unpack('<I',exact(4))[0]
  assert [u32() for j in range(4)]==[0x4153344B,0,344,0]
  for j in range(344):
   key,n=u32(),u32();entries={}
   for i in range(n):
    row,nn=struct.unpack('<QI',exact(12));active=key in keyset and row in rowset;values=[0]*6
    for k in range(nn):
     ex,ln=u32(),u32();s=exact(ln)
     if active:
      co=int(s)%p;a,b=ex&255,(ex>>8)&255;assert not ex>>16
      for u in range(6):values[u]=(values[u]+co*power[u][0][a]*power[u][1][b])%p
    if active:entries[row]=values
   if key in keyset:cols[key]=entries
  assert not f.read(1)
 assert set(cols)==keyset;dets=[int(nmod_mat([[cols[k].get(r,[0]*6)[u] for k in keys] for r in rows],p).det()) for u in range(6)];assert dets==literal['all_six_determinants'] and all(dets);norm=1
 for d in dets:norm=norm*d%p
 assert norm==literal['full_six_fiber_product_norm']==850
 return {'prime':p,'s':literal['s'],'same78_minor_determinants_all_six_embeddings':dets,'full_fiber_norm':norm,'all_six_embeddings_checked':True,'full_source_upper_still_separate_obligation':True,'seconds':time.monotonic()-st}

if __name__=='__main__':
 import json
 r=verify_split_minor('work/4789_tzero_full_residual_ZZ.bin',json.load(open('work/4796_exception_six_fiber_positive_minors.json')));Path('work/4825_positive_split_minor_norm_verified.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS_FRESH_ORIGINAL_78MINOR_NORM850_ALL_SIX_COEFFICIENT_EMBEDDINGS',r['seconds'],flush=True)

"""Fresh original source/descent export and literal selected-basis bridge, not target membership by itself."""
from pathlib import Path
import json,struct,time,gzip,hashlib
from flint import fmpq
st=time.monotonic()
def prefix(path,marker):
 s=Path(path).read_text();cut=s.index(marker);env={'__name__':'fresh_global_source_audit','__file__':str(Path(path).resolve())};exec(compile(s[:cut],path,'exec'),env);return env
fresh=prefix('work/4170_fresh_global_sources_and_reflection.py','report=');print('PASS_FRESH_ALL1665_ORIGINAL_SOURCES_THREE_TARGETS_REFLECTION',time.monotonic()-st,flush=True)
descent=prefix('work/4163_export_global_mu6_invariant_M4.py','ns=len(groups)-2');keys=descent['keys'];groups=descent['groups'];assert len(keys)==1667 and keys[-2:]==[1666,1667]
def read_exact(f,n):
 data=f.read(n)
 if len(data)!=n:raise AssertionError('Truncated exact matrix')
 return data
def r32(f):return struct.unpack('<I',read_exact(f,4))[0]
ratios=[];coeff_count=0
with Path('work/4168_global_invariant_M4_ZZ.bin').open('rb') as f:
 magic,unused,ns,nt=[r32(f) for _ in range(4)];assert magic in [0x4153344A,0x4153344B] and unused==0 and (ns,nt)==(1665,2)
 for ci,(expected_key,expected) in enumerate(zip(keys,groups)):
  key,count=r32(f),r32(f);assert key==expected_key and count==len(expected);actual={}
  for ri in range(count):
   row=struct.unpack('<Q',read_exact(f,8))[0];nn=r32(f);assert row not in actual;pol={}
   for j in range(nn):
    ex=r32(f)
    if magic==0x4153344A:co=struct.unpack('<q',read_exact(f,8))[0]
    else:co=int(read_exact(f,r32(f)))
    assert ex not in pol and co;pol[ex]=fmpq(co);coeff_count+=1
   actual[row]=pol
  assert set(actual)==set(expected);ratio=None
  for row,poly in expected.items():
   assert set(actual[row])==set(poly)
   for ex,c in poly.items():
    candidate=actual[row][ex]/c
    if ratio is None:ratio=candidate
    assert candidate==ratio
  assert ratio;ratios.append(str(ratio))
  if ci%200==0:print('FRESH_ORIGINAL_TO_INVARIANT_ZZ_COLUMN_EXACT',ci,coeff_count,time.monotonic()-st,flush=True)
 assert not f.read(1)
print('PASS_FRESH_ALL1665_SOURCE_AND_TWO_TARGET_LAURENT_DESCENT',time.monotonic()-st,flush=True)
# The selected basis file copies each complete column payload literally from the reference.
def payload(f,keep):
 count_bytes=read_exact(f,4);count=struct.unpack('<I',count_bytes)[0];out=bytearray(count_bytes) if keep else None
 for i in range(count):
  head=read_exact(f,12);nn=struct.unpack('<QI',head)[1]
  if keep:out.extend(head)
  for j in range(nn):
   head=read_exact(f,8);length=struct.unpack('<II',head)[1];data=read_exact(f,length)
   if keep:out.extend(head);out.extend(data)
 return bytes(out) if keep else None
basis_path=Path('work/4179_global_reconstruction_basis.bin');reference_path=Path('work/4177_global_invariant_primitive_state.bin');selected={}
with basis_path.open('rb') as f:
 magic,n,nrows,nt=[r32(f) for _ in range(4)];assert magic==0x41533447 and (n,nrows,nt)==(304,494,2);selected_keys=[r32(f) for _ in range(n+nt)];assert len(set(selected_keys))==n+nt and selected_keys[-2:]==[1666,1667];minorrows=[struct.unpack('<Q',read_exact(f,8))[0] for _ in range(n)];assert len(set(minorrows))==n
 for key in selected_keys:selected[key]=payload(f,True)
 assert not f.read(1)
matched=[]
with reference_path.open('rb') as f:
 magic,unused,ns,nt=[r32(f) for _ in range(4)];assert (magic,unused,ns,nt)==(0x4153344B,0,837,2)
 for j in range(ns+nt):
  key=r32(f);data=payload(f,key in selected)
  if key in selected:assert data==selected[key];matched.append(key)
  if j%100==0:print('REFERENCE_SELECTED_BASIS_LITERAL_COLUMN_BRIDGE',j,len(matched),time.monotonic()-st,flush=True)
 assert not f.read(1)
assert set(matched)==set(selected) and len(matched)==306
source_hashes={p:hashlib.file_digest(Path(p).open('rb'),'sha256').hexdigest() for p in ['work/3892_global_augmented_M4_data.json.gz','work/4168_global_invariant_M4_ZZ.bin','work/4177_global_invariant_primitive_state.bin','work/4179_global_reconstruction_basis.bin','work/4186_all828_pivots.txt']}
literal={'column_keys':keys,'nonzero_rational_column_scalings':ratios,'Laurent_descent_column_data':descent['metadata'],'V_x_powers':descent['a'],'V_t_powers':descent['b'],'mu6_weights':descent['weights'],'character_x_roots':descent['ac'],'character_t_roots':descent['bc']};Path('work/4687_fresh_global_source_descent.literal.json.gz').write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),mtime=0));report={'status':'PASS_FRESH_ORIGINAL1665_SOURCES_AND_TARGETS_INVARIANT_DESCENT_AND_LITERAL304_BASIS_BRIDGE','original_sources':1665,'all_original_targets_checked':3,'descended_targets':[1666,1667],'all_exported_coefficients_checked':coeff_count,'nonzero_rational_column_scalings':len(ratios),'all_global_N_mu6_weights_checked':True,'all_source_and_target_Laurent_monomial_descent_checked':True,'actual_selected_basis_columns_literal_equal_reference':306,'residual_source_columns':837,'residual_rows':494,'reflection_P_invariant':True,'reflection_L2_to_L0_half':True,'source_hashes':source_hashes,'limitations':'Needs the independently fresh828 prefix comparison and all494 residual row identities; not by itself a membership proof.','seconds':time.monotonic()-st};Path('work/4687_fresh_global_source_descent_and_basis_bridge.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)

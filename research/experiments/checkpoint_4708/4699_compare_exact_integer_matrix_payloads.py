from pathlib import Path
import struct,json,time,sys
st=time.monotonic()
def u32(f):return struct.unpack('<I',f.read(4))[0]
def u64(f):return struct.unpack('<Q',f.read(8))[0]
def poly(f,magic):
 result={}
 for j in range(u32(f)):
  row=u64(f);terms={}
  for k in range(u32(f)):
   m=u32(f)
   if magic==0x4153344A:co=struct.unpack('<q',f.read(8))[0]
   else:n=u32(f);co=int(f.read(n))
   assert m not in terms and co;terms[m]=co
  assert row not in result;result[row]=terms
 return result
kind=sys.argv[1] if len(sys.argv)>1 else 'original';paths=['work/4168_global_invariant_M4_ZZ.bin','work/4697_fresh_original_invariant_ZZ.bin'] if kind=='original' else ['work/4179_global_reconstruction_basis.bin','work/4696_fresh_selected.bin'];ncols=nrows=terms=0
with Path(paths[0]).open('rb') as a,Path(paths[1]).open('rb') as b:
 ha=tuple(u32(a) for _ in range(4));hb=tuple(u32(b) for _ in range(4));assert ha[1:]==hb[1:] and (ha[0]==hb[0] or {ha[0],hb[0]}=={0x4153344A,0x4153344B})
 if kind=='original':ncols=ha[2]+ha[3]
 else:
  ncols=ha[1]+ha[3];assert [u32(a) for _ in range(ncols)]==[u32(b) for _ in range(ncols)];assert [u64(a) for _ in range(ha[1])]==[u64(b) for _ in range(ha[1])]
 for j in range(ncols):
  if kind=='original':assert u32(a)==u32(b)
  pa,pb=poly(a,ha[0]),poly(b,hb[0]);assert pa==pb,('EXACT_MATRIX_MISMATCH',j);nrows+=len(pa);terms+=sum(len(v) for v in pa.values())
 assert not a.read(1) and not b.read(1)
r={'status':'PASS_FRESH_INTEGER_MATRIX_ALL_COEFFICIENTS_EQUAL_ORIGINAL_INPUT','kind':kind,'paths':paths,'columns':ncols,'column_rows':nrows,'terms':terms,'seconds':time.monotonic()-st};Path('work/4699_'+kind+'_matrix_comparison.json').write_text(json.dumps(r,indent=2)+'\n');print(r)

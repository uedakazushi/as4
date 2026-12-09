from pathlib import Path
import runpy,struct,json,hashlib
m=runpy.run_path('work/5997_prepare_complete_annihilator_verification.py');cols=m['cols'];meta=m['meta'];ids=meta['source_basis_indices'];piv=meta['pivot_monomial_keys'];out=Path('work/6010_direct_A0_basis466.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,466,495,1));f.write(struct.pack('<'+'I'*467,*(ids+[2000])));f.write(struct.pack('<'+'Q'*466,*piv))
 for j in ids+[708]:
  col=cols[j];f.write(struct.pack('<I',len(col)))
  for row,terms in sorted(col.items()):
   f.write(struct.pack('<QI',row,len(terms)))
   for e,c in sorted(terms.items()):bs=str(c).encode();f.write(struct.pack('<II',e,len(bs)));f.write(bs)
Path('work/6010_direct_A0_basis466.json').write_text(json.dumps({'status':'DIRECT_PA0_TARGET_466_BASIS_INPUT_NOT_MEMBERSHIP_PROOF','source_indices':ids,'pivot_monomial_keys':piv,'all_rows':495,'target_key':2000,'input_sha256':hashlib.sha256(out.read_bytes()).hexdigest()},indent=2)+'\n');print(out,out.stat().st_size)

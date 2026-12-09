from pathlib import Path
import json,gzip,io,struct,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();o=fmpq_poly([1]);totals={};records=[]
def norm(p):return p/p.leading_coefficient()
def lc(a,b):return a*(b//a.gcd(b))
def factor_record(p):
 co,fs=p.factor();return [{'degree':f.degree(),'factor_coefficients':[str(c)for c in f.coeffs()],'multiplicity':e}for f,e in fs]
for degree in range(2,8):
 d=json.loads(gzip.decompress(Path('work/4526_commutative_vectors/d'+str(degree)+'_coordinates.json.gz').read_bytes()));total=o
 for row in d['coordinates']:total=lc(total,norm(fmpq_poly(list(map(fmpq,row['d'])))))
 totals['d'+str(degree)+'_coordinate_denominators']=total;print('COORDINATE_LCM',degree,total.degree(),flush=True)
 f=io.BytesIO(Path('work/4526_commutative_vectors/d'+str(degree)+'_run0_pivot_rows.bin').read_bytes());rd=lambda:struct.unpack('<I',f.read(4))[0];rq=lambda:struct.unpack('<Q',f.read(8))[0];assert rd()==0x41535056;pt=o
 for _ in range(rd()):
  rk=rq()
  for _ in range(rd()):
   col=rq();cs={}
   for _ in range(rd()):e,ln=rd(),rd();cs[e]=fmpq(int(f.read(ln)))
   if col==rk:pt=lc(pt,norm(fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])))
 totals['d'+str(degree)+'_pivot_coefficients']=pt;print('PIVOT_COEFF_LCM',degree,pt.degree(),flush=True)
small=json.load(open('work/4531_small_model_literal.json'));pc=fmpq_mpoly_ctx.get(('qq',));total=o
for r in small['identities']:
 p=fmpq_mpoly(r['common_denominator'],pc);cs={m[0]:c for m,c in p.to_dict().items()};total=lc(total,norm(fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])))
totals['small_model_literal_denominators']=total
for name,p in totals.items():
 facts=factor_record(p);records.append({'name':name,'degree':p.degree(),'factors':facts});print('FACTORS',name,[(f['degree'],f['factor_coefficients'])for f in facts],flush=True)
report={'status':'FACTOR_INVENTORY_ONLY_NOT_ALLCLOSED_PROOF','records':records,'warning':'Native intermediate column contents not included; these poles alone do not certify allclosed rank or necessity.','seconds':time.monotonic()-st};Path('work/4536_discriminant_denominator_inventory.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',time.monotonic()-st)

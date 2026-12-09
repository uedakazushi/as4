from pathlib import Path
import io,struct,json,math,time,random
from flint import fmpq,fmpq_poly,nmod_mat
st=time.monotonic();f=io.BytesIO(Path('work/4431_full_surjection_continue_state.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and nt==0;cols=[];rows=set()
for j in range(ns):
 key,n=r32(),r32();col={}
 for _ in range(n):
  row,nn=r64(),r32();dd={};rows.add(row)
  for _ in range(nn):
   e,ln=r32(),r32();dd[e]=int(f.read(ln))
  col[row]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
 if not col:continue
 h=next(iter(col.values()))
 for z in col.values():
  h=h.gcd(z)
  if h.degree()==0:break
 primitive={}
 for row,z in col.items():primitive[row],rr=divmod(z,h);assert not rr
 lc=math.lcm(*(int(c.denominator)for z in primitive.values()for c in z.coeffs()));primitive={row:z*lc for row,z in primitive.items()};h/=lc
 cols.append({'key':key,'h':h,'p':primitive,'degree':max(z.degree()for z in primitive.values())})
rows=sorted(rows);n=len(rows);assert n==39;print('PRIMITIVE_DEGREES',n,sorted({c['degree']for c in cols}),flush=True);recs=[];p=1000000007
prior=json.load(open('work/4437_minor_candidates.json'));used=set(k for r in prior['minors'][:2]for k in r['source_keys'])
for case,at in [(4,2),(5,fmpq(-4,3))]:
 def evaluate(poly):
  return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(int(at.numerator)*pow(int(at.denominator),-1,p)%p,e,p)for e,c in enumerate(poly.coeffs()))%p
 candidates=[c for c in cols if evaluate(c['h'])];candidates.sort(key=lambda c:(int(c['key']in used),c['degree'],(c['key']*2654435761+case*17)%1000000007))
 M=nmod_mat([[evaluate(c['p'].get(row,fmpq_poly([])))for c in candidates]for row in rows],p);R,rank=M.rref();assert rank==n;selected=[next(j for j in range(M.ncols())if R[i,j])for i in range(n)];chosen=[candidates[j]for j in selected];path=Path('work/4447_minor_'+str(case)+'.bin')
 with path.open('wb')as g:
  g.write(struct.pack('<IIII',magic,0,n,0))
  for col in chosen:
   entries={rows.index(row):z for row,z in col['p'].items()};g.write(struct.pack('<II',col['key'],len(entries)))
   for row,z in entries.items():
    terms=[(e,int(c))for e,c in enumerate(z.coeffs())if c];g.write(struct.pack('<QI',row,len(terms)))
    for e,c in terms:
     ss=str(c).encode();g.write(struct.pack('<II',e,len(ss)));g.write(ss)
 recs.append({'case':case,'source_keys':[c['key']for c in chosen],'removed_scalar_polynomials':[[str(z)for z in c['h'].coeffs()]for c in chosen],'primitive_column_degrees':[c['degree']for c in chosen]});print('MINOR_READY',case,path.stat().st_size,max(c['degree']for c in chosen),time.monotonic()-st,flush=True)
Path('work/4447_minor_candidates.json').write_text(json.dumps({'original_rows':rows,'minors':recs},indent=2)+'\n')

import sys,json,math,time
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
rec=json.load(open('work/1800_three_mixed_compact_unit_data.json'));params=s.symbols('x y z',real=True);loc=dict(zip(rec['parameters'],params));F=s.QQ.frac_field(*params);K=s.Matrix([[s.sympify(c,locals=loc) for c in row] for row in rec['kernel']]);exponents=[]
for j in range(9):
 co=[F.from_sympy(K[i,j]) for i in range(66)];e=max(next(iter(c.denom))[1] for c in co);exponents.append(e)
 for i in range(66):K[i,j]=s.cancel(K[i,j]*params[1]**e)
 assert all(len(F.from_sympy(K[i,j]).denom)==1 and next(iter(F.from_sympy(K[i,j]).denom))==(0,0,0) for i in range(66))
print('COLUMN_Y_UNIT_SCALINGS',exponents,flush=True);np=native_pfaffians(K,params,[]);ctx=np['context'];gens=ctx.gens();P=np['SS'];raw=[(ix,p) for ix,p in np['sources'] if p]
def primitive(p):
 terms=p.to_dict();ex=[min(m[9+j] for m in terms) for j in range(3)];unit=ctx.constant(1)
 for j,e in enumerate(ex):unit*=gens[9+j]**e
 q=p//unit;assert q*unit==p
 return q,ex
sources=[];labels=[]
for ix,p in raw:
 q,ee=primitive(p);sources.append(q);labels.append({'Pf8_indices':list(ix),'coordinate_unit_content_divided':ee})
targets=[];targetcontent=[]
for j in range(9):
 q,ee=primitive(P*gens[j]);targets.append(q);targetcontent.append(ee)
print('PRIMITIVE_INPUT','Cden',np['unit_denominator_exponents'],'Pterms',len(P),'source_terms',sum(len(p) for p in sources),'global_mons',len({m for p in sources+targets for m in p.to_dict()}),'source_count',len(sources),flush=True)
record={'column_y_unit_scalings':exponents,'source_labels':labels,'target_unit_contents':targetcontent,'scope':'All x,y,z nonzero;only coordinate units used. Input normalization only,NO exclusion assertion.'}
Path('work/1841_three_full_primitive_metadata.json').write_text(json.dumps(record,indent=2,default=int)+'\n')
# Caller may exec this file and reuse K,np,sources,targets,labels without serialization.

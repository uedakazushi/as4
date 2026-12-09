import json,struct,math,sys,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_n_zero_primitive_pivot_minors_probe import reduce_case
r=int(sys.argv[1]);d=json.load(open(ROOT/f"work/Lzero_original_reflection_source/block{r}.json"));n=d["order"];M=[{}for _ in range(n)]
for row in d["entries"]:
 for i,j,v in row:M[i][j]=fmpq_poly([fmpq(c)for c in v])
f=ROOT/f"work/Lzero_original_reflection_source/block{r}.bin"
with f.open("wb")as out:
 out.write(struct.pack("<IIII",0x4153344B,1,n,0))
 for j in range(n):
  v=[(i,row[j])for i,row in enumerate(M)if j in row];den=1
  for i,q in v:
   for c in q.coeffs():den=math.lcm(den,int(c.denominator))
  out.write(struct.pack("<II",j,len(v)))
  for i,q in v:
   q*=den;terms=[(e,int(c))for e,c in enumerate(q.coeffs())if c];out.write(struct.pack("<QI",i,len(terms)))
   for e,c in terms:
    b=str(c).encode();out.write(struct.pack("<II",e,len(b)));out.write(b)
try:
 q=reduce_case({"input":str(f.relative_to(ROOT)),"label":"Lzero_reflection_original","weight":r});print("SUCCESS",q["reduced_order"],flush=True)
except Exception as e:
 print("BOUNDED_STOP",repr(e),flush=True);raise

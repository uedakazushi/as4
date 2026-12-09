from pathlib import Path
import json,struct,time,math,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,fmpq
st=time.monotonic();mode=sys.argv[1];pc=fmpq_mpoly_ctx.get(('k','tau'));one=pc.constant(1);zero=pc.constant(0)
if mode=='cubic':
 allmeta=json.load(open('work/6044_cubic_order_profile_inputs.json'));meta=allmeta['records'][0];n,F=117,48;new=meta['new_cubic_leading_positions'];exps=allmeta['monomials_degree3'];piv=meta['pivot_monomial_indices'];free=meta['free_monomial_indices'];binary=Path(meta['input_path']);proposal=Path('work/6046_cubic_RREF_reconstruction/coefficients.txt');priority=meta['variable_priority']
elif mode=='quartic':
 meta=json.load(open('work/6047_quartic_RREF_input.json'));n,F=433,62;new=meta['new_quartic_leading_positions'];exps=meta['all_monomial_exponents'];piv=meta['pivot_monomial_indices'];free=meta['free_monomial_indices'];binary=Path('work/6047_quartic_RREF433_62_matrix.bin');proposal=Path('work/6049_quartic_RREF_reconstruction/coefficients.txt');priority=meta['variable_priority']
else:raise ValueError(mode)
R=len(new);functions=[[None]*F for _ in range(R)];lines=[s.strip().rstrip(';')for s in proposal.read_text().splitlines()if s.strip()];assert len(lines)==R*F
for q in range(F):
 for j in range(R):
  s=lines[q*R+j]
  if ')/('in s:
   a,b=s.split(')/(',1);assert a.startswith('(')and b.endswith(')');num,den=fmpq_mpoly(a[1:],pc),fmpq_mpoly(b[:-1],pc)
  else:num,den=fmpq_mpoly(s,pc),one
  assert den;functions[j][q]=(num,den)
print('ALL_RREF_RF_FUNCTIONS_PARSED',mode,len(lines),time.monotonic()-st,flush=True)
# Independent exact rational snapshot checks every reconstructed coefficient's position.
data=binary.read_bytes();magic,bn,nr,nt=struct.unpack_from('<IIII',data);assert(magic,bn,nr,nt)==(0x41533447,n,n,F);pos=16+4*(n+F);rowids=list(struct.unpack_from('<'+'Q'*n,data,pos));assert rowids==list(range(n));pos+=8*n;ev=[]
for j in range(n+F):
 count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  r,nn=struct.unpack_from('<QI',data,pos);pos+=12;value=0
  for _ in range(nn):e,ln=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+ln]);pos+=ln;value+=c*8**(e&255)*9**((e>>8)&255)
  col[r]=value
 ev.append(col)
assert pos==len(data);rowg=[math.gcd(*(col.get(r,0)for col in ev))for r in range(n)];assert all(rowg);A=fmpq_mat([[ev[j].get(r,0)//rowg[r]for j in range(n)]for r in range(n)]);B=fmpq_mat([[ev[n+q].get(r,0)//rowg[r]for q in range(F)]for r in range(n)]);W=A.solve(B)
for j,i in enumerate(new):
 for q,(num,den)in enumerate(functions[j]):assert den(8,9)and num(8,9)/den(8,9)==W[i,q],('QQ_SNAPSHOT_COEFFICIENT_MISMATCH',mode,j,q)
print('ALL_RREF_QQ_POINT_POSITION_MATCHES',mode,R*F,time.monotonic()-st,flush=True);gens=[];profiles=[]
for j,i in enumerate(new):
 D=one
 for num,den in functions[j]:D=D//D.gcd(den)*den
 nums=[num*(D//den)for num,den in functions[j]];g=D
 for p in nums:g=g.gcd(p)
 D//=g;nums=[p//g for p in nums];coeff=[c for p in[D]+nums for c in p.to_dict().values()];K=math.lcm(*(int(c.denominator)for c in coeff));G=math.gcd(*(abs(int(c*K))for c in coeff));D=D*K/G;nums=[p*K/G for p in nums];poly={tuple(map(int,exps[piv[i]])):D}
 for r,p in zip(free,nums):
  if p:poly[tuple(map(int,exps[r]))]=p
 key=lambda m:(sum(m),tuple(-m[h]for h in reversed(priority)));assert max(poly,key=key)==tuple(exps[piv[i]]);assert all(c.denominator==1 for p in poly.values()for c in p.to_dict().values());encoded=[[list(m),str(p)]for m,p in sorted(poly.items(),key=lambda t:key(t[0]),reverse=True)];gens.append(encoded);profile={'leading_monomial':list(exps[piv[i]]),'w_terms':len(poly),'parameter_terms':sum(len(p)for p in poly.values()),'parameter_degrees':[max(int(p.degrees()[v])for p in poly.values())for v in range(2)],'leading_coefficient_degrees':list(map(int,D.degrees()))};profiles.append(profile);print('CLEARED_RREF_GENERATOR',mode,j,profile,time.monotonic()-st,flush=True)
report={'status':'RREF_POLYNOMIAL_PROPOSALS_CLEARED_ALL_QQ_POINT_MATCH_NOT_GB_PROOF','degree':3 if mode=='cubic' else 4,'variable_priority':priority,'rational_functions':R*F,'QQ_point_all_function_positions_checked':R*F,'point':[8,9],'generators':gens,'profiles':profiles,'seconds':time.monotonic()-st};Path('work/6050_'+mode+'_RREF_cleared_generators.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],mode,'generators',len(gens),'seconds',report['seconds'],flush=True)

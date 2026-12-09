"""Actual seven-phase kernels at the three +i parent rank-jump positions.

Each original12x12 rank5/kernel7 is freshly remultiplied;actual5minor and
all final source denominators are factored. Native100/40000bit/100000terms/
1mproducts;120s/600s/2GiB. Global closed coverage requires the pole audit.
"""
import json,resource,signal,sys,time
import sympy as sp
from first_I_diagonal_bounded_gaussian import Field
from first_I_bounded_primitive_matrix_kernel import primitive_kernel
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run(branch='linear'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));assert branch in['linear','quadratic','Bpoint'];K=Field(*sp.symbols('n u'if branch in['linear','Bpoint']else'h u'));z,o=K.zero,K.one
 if branch in['linear','Bpoint']:n,u=map(K,K.parameters);A=K.zero if branch=='Bpoint'else 1/u;C=K.one if branch=='Bpoint'else (1-n)/u
 else:h,u=map(K,K.parameters);n=1+h+1/h;A=h/u;C=-(h+1)/u
 src=archive('certificates/first_I_diagonal_parent_ratio_polynomial_minimal_basis_and_uniform_closed_ratio_ranks.json.gz')['fresh_right_polynomial_kernel']
 def dec(c):
  def pol(a):return sum((K(v)*n**int(m[0])*u**int(m[1])*A**int(m[2])*C**int(m[3])for m,v in a),z)
  assert not c['imag']
  if branch=='Bpoint':return sum((K(v)*n**int(m[0])*u**int(m[1])for m,v in c['real']if tuple(m[2:])==(0,1)),z)/pol(c['den'])
  return pol(c['real'])/pol(c['den'])
 M0,M1=[[[dec(c)for c in row]for row in src[key]]for key in['actual_M0','actual_M1']];M=[[a+b for a,b in zip(r0,r1)]for r0,r1 in zip(M0,M1)];ker=primitive_kernel(M,K,'plus_i_three_position_'+branch);rank=ker['rank'];assert rank==(6 if branch=='Bpoint' else 5) and len(ker['free_columns'])==12-rank;rows,cols=ker['actual_rank_minor_rows'],ker['actual_rank_minor_columns'];aa=[[M[i][j]for j in cols]for i in rows];det=o
 def score(c):return len(c.real.to_dict())+len(c.den.to_dict())
 for k in range(rank):
  j=min((j for j in range(k,rank)if aa[j][k]),key=lambda j:score(aa[j][k]))
  if j!=k:aa[k],aa[j]=aa[j],aa[k];det=-det
  pivot=aa[k][k];det*=pivot
  for i in range(k+1,rank):
   co=aa[i][k]/pivot
   if co:aa[i]=[v-co*w for v,w in zip(aa[i],aa[k])]
 assert det and not det.imag;den=K.context.constant(1)
 for row in ker['basis']:
  for c in row:den=den*(c.den//den.gcd(c.den))
 factor=lambda p:[(str(a/a.leading_coefficient()),int(e))for a,e in p.factor()[1]]
 out={'status':'EXACT_ORIGINAL_PLUS_I_PROJECTIVE_BOUNDARY_FULL_KERNEL','branch':branch,'parameters':[str(p)for p in K.parameters],'n':encode(n),'u':encode(u),'A':encode(A),'C':encode(C),'actual_parent_matrix':[[encode(c)for c in row]for row in M],'actual_kernel':{k:([[encode(c)for c in row]for row in v]if k=='basis'else v)for k,v in ker.items()},'actual_indexed_minor':encode(det),'actual_minor_numerator_factors':factor(det.real),'actual_minor_denominator_factors':factor(det.den),'all_source_denominator_factors':factor(den),'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_plus_i_parent_{branch}_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'minor',out['actual_minor_numerator_factors'],out['actual_minor_denominator_factors'],'sourcepoles',out['all_source_denominator_factors'],flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')

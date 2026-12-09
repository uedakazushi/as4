from pathlib import Path
ns={};exec(Path('work/2626_y_line_actual_extra_family.py').read_text().split('mode=sys.argv')[0],ns);globals().update(ns)
from flint import nmod_mat
import random
rng=random.Random(2673);at=-1;prime=1009;im=469
M=[[W[4*j+k]for k in range(4)]for j in range(64)]
def sample(co):
 def ev(p):
  return sum((int(c.x.numerator)*pow(int(c.x.denominator),-1,prime)+im*int(c.y.numerator)*pow(int(c.y.denominator),-1,prime))*pow(at,m[0],prime)for m,c in p.terms())%prime
 return ev(co.numer)*pow(ev(co.denom),-1,prime)%prime
MM=[[sample(c)for c in row]for row in M];D=s.Poly(r*(r**3-8)*(r**3+8)*(3*r**3+8),r,domain=s.QQ_I);common=None;records=[]
for turn in range(40):
 order=list(range(64))
 if turn:rng.shuffle(order)
 E,rank=nmod_mat([[MM[j][k]for j in order]for k in range(4)],prime).rref();assert rank==4
 rows=[order[next(j for j in range(64)if E[k,j])]for k in range(4)]
 square=DM.from_list([[M[j][k]for k in range(4)]for j in rows],K);dd=square.det();assert dd;pp=s.Poly(dd.numer.as_expr(),r,domain=s.QQ_I)
 while pp.degree()>0:
  g=pp.gcd(D)
  if not g.degree():break
  pp=pp.exquo(g)
 pp=pp.monic();common=pp if common is None else common.gcd(pp)
 records.append({'rows':rows,'determinant':str(K.to_sympy(dd)),'residual':str(pp.as_expr())})
 print('FLAT3_MINOR',turn,rows,'residual_degree',pp.degree(),'common_degree',common.degree(),flush=True)
 if not common.degree():break
Path('work/2673_flattening_minor_cover.json').write_text(json.dumps({'open':str(D.as_expr()),'minors':records,'residual_gcd':str(common.as_expr())},indent=2)+'\n')

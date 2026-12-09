from pathlib import Path
exec(Path('work/5507_K_deformation_discriminant_A3_probe.py').read_text().split('reports=[]')[0])
from exact_gaussian_univariate import GaussianUnivariateField,GaussianFraction
from flint import fmpq_poly
GG=GaussianUnivariateField(ks);mask=[0,1,0,1];cs=[1,1,0,1,0,0]
def pol(q):
 out=fmpq_poly()
 for ex,co in q.to_dict().items():out[int(ex[0])]=co
 return out
RR=[]
for w in range(16):
 rr=[]
 for j in range(6):
  v=R[w][j]*ep**(mask[w//4]+mask[w%4]-cs[j]);assert not v.b
  a=v.a;rr.append(GaussianFraction(GG,pol(a.real),pol(a.imag),pol(a.den)))
 RR.append(rr)
G,R=GG,RR;rows=[]
for j in range(6):
 for a in range(4):
  left=[G.zero]*64;right=[G.zero]*64
  for word in range(16):left[16*a+word]=R[word][j];right[4*word+a]=R[word][j]
  rows.extend([left,right])
print('GAUSSIAN_RESCALING_EXACT',time.monotonic()-st,flush=True)
exec(Path('work/5509_K_deformation_discriminant_exact_A4.py').read_text().split('def ech')[1].join(['def ech','']).replace('inv=1/row[pp]','inv=G.one/row[pp]').replace('work/5509_','work/5511_'))

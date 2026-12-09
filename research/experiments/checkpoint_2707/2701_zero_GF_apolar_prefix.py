from pathlib import Path
ns={};exec(Path('work/2695_zero_v11_quadratic_candidate_growth.py').read_text().split('primal=')[0],ns);globals().update(ns)
from flint import nmod_mat
prime=1009;at=1;im=469;em=32
assert (im*im+1)%prime==0 and(em*em-at**3*(16-at**3))%prime==0
def sample(co):
 def base_eval(c):
  def ev(p):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(at,int(m[0]),prime)for m,a in p.to_dict().items())%prime
  den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
 return(base_eval(co.a)+em*base_eval(co.b))%prime
ww=list(map(sample,W));dims=[1,4,6,4,1];coords={0:[[1]]};words={0:[0]}
def rowbasis(rows,width):
 if not rows:return()
 EE,rank=nmod_mat(rows,prime).rref();return tuple(tuple(int(EE[i,j])for j in range(width))for i in range(rank))
def matrix(rows,width):return nmod_mat(list(rows),prime)if rows else nmod_mat(0,width,prime)
def null_right(rows,width):
 M=matrix(rows,width);NN,nul=M.nullspace();return nmod_mat([[int(NN[i,j])for j in range(nul)]for i in range(width)],prime)if nul else nmod_mat(width,0,prime)
def leftkernel(M):
 NN,nul=M.transpose().nullspace();return rowbasis([[int(NN[i,j])for i in range(M.nrows())]for j in range(nul)],M.nrows())
for degree in range(1,5):
 width=4**(4-degree);M=nmod_mat([ww[i*width:(i+1)*width]for i in range(4**degree)],prime);EE,rank=M.transpose().rref();rows=[next(j for j in range(EE.ncols())if EE[i,j])for i in range(rank)];B=nmod_mat([[int(M[i,j])for j in range(width)]for i in rows],prime);RR,rank2=B.rref();cc=[next(j for j in range(RR.ncols())if RR[i,j])for i in range(rank2)];BB=nmod_mat([[int(M[i,j])for j in cc]for i in rows],prime);C=nmod_mat([[int(M[i,j])for j in cc]for i in range(M.nrows())],prime)*BB.inv();coords[degree]=C.tolist();words[degree]=rows;assert rank==rank2==dims[degree]
assert coords[1]==[[int(i==j)for j in range(4)]for i in range(4)]
def multiply(degree,point):
 data=coords[degree+1]
 return [[sum(point[k]*int(data[4*word+k][j])for k in range(4))%prime for j in range(dims[degree+1])]for word in words[degree]]

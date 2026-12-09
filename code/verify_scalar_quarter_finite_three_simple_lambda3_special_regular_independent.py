"""Independent exact number-field replay of the special lambda3 Koszul filtration."""
import sys,json,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
import verify_scalar_quarter_finite_three_simple_lambda3_special_regular as base
ROOT=Path(__file__).resolve().parents[1]
rec=base.rec;a=s.Symbol('a');T=s.Symbol('T');mod=a**4+s.Rational(12,5)*a*a+s.Rational(72,5);assert s.Poly(mod,a).is_irreducible;K=s.QQ.alg_field_from_poly(s.Poly(mod,a));alpha=K.unit;ip=(-5*a*a-6)/18
@lru_cache(None)
def co(text):
 expr=s.expand(s.sympify(text,locals={'T':a}).xreplace({s.I:ip}));poly=s.Poly(expr,a,domain=s.QQ);ans=K.zero
 for c in poly.all_coeffs():ans=ans*alpha+K.convert(c)
 return ans
def matrix(rows,ncols=None):return DM([[co(str(c))for c in row]for row in rows],(len(rows),len(rows[0])if rows else ncols),K)
def rb(M):
 B,p=M.rref();return B.extract(range(len(p)),range(M.shape[1]))
w=list(base.W);dims=[1];coord={0:DM.eye(1,K)};words={0:[0]}
for degree in range(1,5):
 nc=4**(4-degree);M=matrix([w[j*nc:(j+1)*nc]for j in range(4**degree)]);_,rows=M.transpose().rref();B=M.extract(rows,range(nc));_,cols=B.rref();C=M.extract(range(M.shape[0]),cols)*B.extract(range(len(rows)),cols).inv();assert(C*B-M).is_zero_matrix;coord[degree]=C;words[degree]=rows;dims.append(len(rows))
assert dims==[1,4,6,4,1];print('INDEPENDENT_EXACT_NUMBERFIELD_FLATS_PASS',flush=True);spaces={int(j):matrix([[s.sympify(c,locals={'T':T})for c in row]for row in rows],4)for j,rows in rec['subspaces'].items()};points=[tuple(co(c)for c in p)for p in rec['points']];table={int(j):tuple(row)for j,row in rec['filtration'].items()};ideals={0:{n:DM.zeros((0,dims[n]),K)for n in range(5)}}
@lru_cache(None)
def mult(n,p):
 raw=coord[n+1].to_list();return DM([[sum((p[k]*raw[4*word+k][j]for k in range(4)),K.zero)for j in range(dims[n+1])]for word in words[n]],(len(words[n]),dims[n+1]),K)
for j in table:
 S=spaces[j];assert rb(S).shape==S.shape;I={0:DM.zeros((0,1),K)}
 for n in range(1,5):
  rows=[]
  for p in S.to_list():rows+=mult(n-1,tuple(p)).to_list()
  I[n]=rb(DM(rows,(len(rows),dims[n]),K))
 ideals[j]=I
for j,(smaller,letter,target)in table.items():
 S=spaces[j];M=spaces[smaller].vstack(DM([list(points[letter])],(1,4),K));assert rb(M).shape[0]==spaces[smaller].shape[0]+1==S.shape[0]and(S*M.nullspace().transpose()).is_zero_matrix
 for n in range(4):
  eq=mult(n,points[letter])*ideals[smaller][n+1].nullspace().transpose();rank=rb(eq).shape[0]if eq.shape[1]else 0;assert ideals[target][n].shape[0]==dims[n]-rank;assert(ideals[target][n]*eq).is_zero_matrix
 assert ideals[target][4].shape[0]==1;print('INDEPENDENT_NUMBERFIELD_COLON',j,flush=True)
assert ideals[rec['full']][1].shape[0]==4;(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_special_regular_independent_certificate.json').write_text(json.dumps({'status':'PASS','number_field_modulus':str(mod),'i_in_field':str(ip),'dimensions':dims,'colon_table':table,'scope':'IndependentexactANPfieldrref/nullspaces;noquadraticcovernormarithmeticornumericalpivotsused.'},indent=2)+'\n');print('INDEPENDENT_ANP_NUMBERFIELD_FILTRATION_PASS',flush=True)

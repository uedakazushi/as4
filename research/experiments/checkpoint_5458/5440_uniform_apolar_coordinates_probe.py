from pathlib import Path
exec(Path('work/5434_rational_surface_generic_point.py').read_text().split('g=dict(point_quadratic.__globals__)')[0])
# Symmetric duals to the six SS frame columns, after the H-rescaling.
B2=[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:UU**2,13:UU**2},{11:F.one,14:F.one},{15:F.one},{5:UU**2}]
assert all(sum((co*R[word][j]for word,co in bb.items()),F.zero)==F(int(i==j))for i,bb in enumerate(B2)for j in range(6))
assert all(sum((a*b*W[16*wa+wb]for wa,a in B2[i].items()for wb,b in B2[j].items()),F.zero)==CSS[i][j]for i,j in itertools.product(range(6),repeat=2))
def combine(d,word,co):
 d[word]=d.get(word,F.zero)+co
 if not d[word]:del d[word]
for sign in [1,-1]:
 B3=[]
 for at,k,scale in [(0,1,F.one),(2,3,UU**2),(3,3,F.one),(1,0,F.one)]:
  dd={}
  for j in range(6):
   for word,co in B2[j].items():
    combine(dd,4*word+k,scale*CI[at][j]*co);combine(dd,16*k+word,sign*ii*scale*CI[at][j]*co)
  B3.append(dd)
 good=all(sum((co*W[4*word+l]for word,co in bb.items()),F.zero)==F(int(i==l))for i,bb in enumerate(B3)for l in range(4))
 print('GLOBAL_B3_SIGN_TEST',sign,good,time.monotonic()-st,flush=True)
 if good:break
else:raise AssertionError('NO_TWISTED_B3_SIGN')
B4={}
for j in range(6):
 for wa,ca in B2[0].items():
  for wb,cb in B2[j].items():combine(B4,16*wa+wb,CI[j][0]*ca*cb)
assert sum((co*W[word]for word,co in B4.items()),F.zero)==F.one
coordinate_data={'representatives':{1:[{j:F.one}for j in range(4)],2:B2,3:B3,4:[B4]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:R,3:[W[4*j:4*j+4]for j in range(64)],4:[[w]for w in W]}}
print('PASS_UNIFORM_FREE_APOLAR_14641_COORDINATES_USING_ONLY_CSS_INVERSE',sign,time.monotonic()-st,flush=True)

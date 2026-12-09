from pathlib import Path
exec(Path('work/5412_global_candidate_normalizer_probe.py').read_text().split('report={')[0])
M=m['M'];ss=[[zero]*6 for _ in range(16)];kk=[[zero]*6 for _ in range(16)]
for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2)]]):
 for at,v in entries:ss[at][n]=v
for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=one;kk[4*b+a][n]=-one
WR=[];WI=[]
for a,b in itertools.product(range(16),repeat=2):
 real=zero;imag=zero
 for i,j in itertools.product(range(6),repeat=2):
  real+=ss[a][i]*M[i][j]*ss[b][j]-kk[a][i]*M[i+6][j+6]*kk[b][j]
  imag+=ss[a][i]*M[i][j+6]*kk[b][j]+kk[a][i]*M[i+6][j]*ss[b][j]
 WR.append(red(real));WI.append(red(imag))
perm=[3,2,1,0];gw=[0,5,2,1]
for a,b,c,e in itertools.product(range(4),repeat=4):
 j=64*a+16*b+4*c+e;k=64*perm[a]+16*perm[b]+4*perm[c]+perm[e]
 assert not red(WR[j].compose(*sub)-WR[k])and not red(WI[j].compose(*sub)-WI[k])
 for v in [WR[j],WI[j]]:assert all(sum(a*b for a,b in zip(ex,weights))%6==(gw[a]+gw[b]+gw[c]+gw[e]-3)%6 for ex in v.monoms())
assert records[0]['lambda']=='I^4'and records[0]['mu_times_d']=='0'
assert not red(d*I**8-(Rh.compose(*sub).compose(one,one,zero,I,H,y)-Rh.compose(*sub).compose(one,zero,zero,I,H,y)-Rh.compose(*sub).compose(zero,one,zero,I,H,y)))
report={'status':'PASS_GLOBAL_CANDIDATE_D_J_ALL12_AND256_ACTUAL_TENSOR_IDENTITIES','Gaussian_real_and_imag_components_all_verified':True,'J_raw_S':'H*S','J_raw_f':'-f/H','J_raw_C':str(raw[6]),'normalized_J_tensor_factor':'H','normalized_D_tensor_factor':'q³','J_Qh_transform_factor':'H^-4','J_Rh_transform_factor':'H^-8','seconds':time.monotonic()-st};Path('work/5413_global_normalizer_full_tensor.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

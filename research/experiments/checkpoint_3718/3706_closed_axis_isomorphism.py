from pathlib import Path
src=Path('work/3679_axis_filtration_setup.py').read_text();exec(compile(src,'axis_original_relations','exec'))
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
assert all(not(C[i][j].conjugate()+(-1)**(fw[i]+fw[j])*C[i][j])for i in range(12)for j in range(12))
assert all(V[j].conjugate()==(-1)**(vc[j]-3)*V[j]for j in range(12))
assert -(V[3]-2*V[6])/(2*V[4])==h and V[4]==s and V[5]==f
G=[1,-1,1,-1];GG=[G[i]*G[j]for i in range(4)for j in range(4)]
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)]
assert all(W[i][j].conjugate()==-GG[i]*GG[j]*W[i][j]for i in range(16)for j in range(16))
report={'status':'PASS_EXACT_ORIGINAL_AXIS_SIGN_INVOLUTION_AND_LATENT_COORDINATE_RECOVERY','C_entries':144,'top_tensor_entries':256,'normalized_coordinates':12,'generator_involution':[1,-1,1,-1],'latent_involution':'h,s fixed; f->-f','fixed_locus':'f=0, from free v5 coordinate; converse from regular conjugation covariance','seconds':time.monotonic()-begin};Path('work/3706_closed_axis_isomorphism.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)

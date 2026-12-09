from pathlib import Path
exec(Path('work/5504_reparametrized_K_deformation_model.py').read_text().split("out={'status'")[0])
from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
old=build_Szero_K_tensors('.')
def conv(v):
 if isinstance(v,GaussianMultivariateFraction):
  lift=lambda q:K.context.from_dict({(int(ex[0]),0):co for ex,co in q.to_dict().items()})
  return GaussianMultivariateFraction(K,lift(v.real),lift(v.imag),lift(v.den),False)
 return F(conv(v.a))+eps*F(conv(v.b))
assert all(-spec(v)/spec(C)==conv(w)for v,w in zip(V,old['V']))
Brec=(H*H*Y-U)/(U+1);assert Brec==bb;Zrec=(12*Brec-4-2*T*T)/(4*(Brec-1));assert Zrec==Z
Delta=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27;Disc=(Z-2)**4*(U+1)**2-64*U*(Z-3)**2
assert Delta==(Z*Z-8)**2*(U+1)**2*Disc/(256*U*U*(Z-3)**4)
print('PASS_ALL12_K_SEED_COORDINATES_AND_RATIONAL_ZETA_RECOVERY_AND_DISCRIMINANT',time.monotonic()-st,flush=True)
Path('work/5505_K_deformation_seed_and_recovery.json').write_text(json.dumps({'status':'PASS_ALL12_K_SEED_AND_FULL_PARAMETER_RECOVERY','seed_normalization':'-V(h,0)/C(h,0) equals ALL12 parentK coordinates with r=epsilon','recovery_B':'(h²y-u)/(u+1)','recovery_zeta':'(12B-4-2t²)/(4(B-1))','Delta':'(zeta²-8)²(u+1)²*((zeta-2)^4(u+1)²-64u(zeta-3)²)/(256u²(zeta-3)^4)','generic_AS_written_proof_pending':True,'seconds':time.monotonic()-st},indent=2)+'\n')

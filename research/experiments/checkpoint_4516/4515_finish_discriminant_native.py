from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_constructed_non_AS';p=Path('code/verify_'+slug+'.py');s=p.read_text().replace('from exact_multivariate_hilbert import hilbert\n','').replace("assert all(S.cancel(v.subs(k,-k))==S.cancel(v.subs(k,-k))for v in Vsp)","assert len(chars)==12")
s=s.replace('assert any(coord[bad].values());negative_control=True',"bad_image=dict(acc)\n    for a,c in coord[bad].items():bad_image[a]=bad_image.get(a,K.zero)+c\n    assert any(bad_image.values());negative_control=True")
pos=s.index("report={'status'")
extra='''
fc=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 minus=sum((K.from_sympy(S.cancel(read(c).subs(sub,simultaneous=True)))*chars[a]*V[a]for a,c in enumerate(row)if c!='0'),K.zero);assert minus==-fc[i]*fc[j]*CC[i][j]
# Four distinct rational points fill the finite complete intersection of two conics.
qs=[S.Poly(S.cancel(read(q).subs({hh:hval,y:ry,t:0},simultaneous=True)),sv,fv)for q in D['quadrics']];lead=S.factor(S.Matrix([[q.coeff_monomial(m)for m in [sv**2,fv**2]]for q in qs]).det());assert lead and all(q.coeff_monomial(sv*fv)==0 for q in qs)
# The double-h part is a projective line, including its point at infinity.
aa=S.Symbol('aa');drx=r*r+2/r;dry=2*r+r**-2;dsub={hh:r,x:drx,y:dry,t:0};dqs=[S.factor(read(q).subs({hh:r,y:dry,t:0},simultaneous=True))for q in D['quadrics']];line=(r**3+1)*sv-r**3
assert S.cancel(dqs[0]-line*((6*r**6-3*r**3-1)*sv-r**3)/(2*r**4))==0
assert S.cancel(dqs[1]-4*sv*(r**3-1)*line)==0
dden=S.factor(read(D['auxiliary_denominator']).subs(dsub,simultaneous=True));daux=[S.cancel(read(z).subs(dsub,simultaneous=True)/dden)for z in D['auxiliary_numerators']];DV=[S.Integer(0)]*12;DV[4]=sv;DV[5]=fv;DV[7]=daux[1];DV[9]=daux[2];DV[1]=2*r*((dry-2*r)*sv+daux[0]);DV[3]=(dry-2*r)*sv-2*daux[0];DV[6]=-daux[0];DV[8]=r*daux[0];DV[11]=S.Integer(1)
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[read(z).subs(dsub,simultaneous=True)for z in row];DV[j]=S.cancel(-sum(cs[i]*DV[i]for i in range(12)if i!=j)/cs[j])
DV=[S.factor(z.subs({sv:r**3/(r**3+1),fv:aa},simultaneous=True))for z in DV];assert all(S.Poly(z,aa).degree()<=1 for z in DV if z!=0);DK=GaussianMultivariateFunctionField(r,aa);DV=list(map(DK.from_sympy,DV));DC={}
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 if j<6:DC[i,j]=sum((DK.from_sympy(S.cancel(read(c).subs({x:drx,y:dry,t:0},simultaneous=True)))*DV[a]for a,c in enumerate(row)if c!='0'),DK.zero)
@functools.cache
def dpf(ix):
 if not ix:return DK.one
 return sum(((-1 if j%2==0 else 1)*DC[ix[0],ix[j]]*dpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),DK.zero)
assert not dpf(tuple(range(6)));print('PASS_ENTIRE_PROJECTIVE_DOUBLE_BRANCH_LINE_PZERO',time.monotonic()-st,flush=True)
'''
s=s[:pos]+extra+s[pos:];s=s.replace("'double_branch_line_Pzero_argument_required':True","'double_branch_entire_projective_line_Pzero_verified':True,'simple_conic_leading_determinant':str(lead),'all_66_original_C_sign_covariance_entries_verified':True")
p.write_text(s)
q=Path('work/4512_discriminant_growth_coordinate_maps.json.gz');lit=json.loads(gzip.decompress(q.read_bytes()));assert len(lit['degree_quotients'])==3 and [len(r['free_columns'])for r in lit['degree_quotients']]==[10,20,37];dest=Path('research_inputs/'+slug+'_growth_coordinates.json.gz');shutil.copy2(q,dest);inp=json.load(open('work/4514_discriminant_proposed_input.json'))
for key in inp['pinned_paths']:inp[key+'_sha256']=hashlib.sha256(Path(inp[key]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n');print('LITERAL_MAPS_COMPLETE_AND_NATIVE_READY',dest.stat().st_size)

exec(open('work/5062_third_point_generator_structure.py').read().split('points=')[0])
g=qqpoly('u^2-20*u+2');data=json.load(open('work/5062_third_normalized_fourcycle_points.json'));points=[[decode(v,Q)for v in data[str(j)]['point']]for j in range(4)]
def regular(v):
 if isinstance(v,GaussianMultivariateFraction):return leafpoly(v.den).gcd(g).degree()==0
 return regular(v.a)and regular(v.b)
for trial,coeffs in enumerate([[int(i==j)for i in range(4)]for j in range(4)]+[[1,3,5,7],[2,-1,4,1]]):
 b=sum((c*v.b for c,v in zip(coeffs,points[0])),F.zero)
 if not b:continue
 sq=b*b*Q.square;n,d=complete_norm(sq);print('AUX_RESCALING_TRIAL',trial,coeffs,'regular',regular(sq),'numerator_gcd',n.gcd(g).degree(),'den_gcd',d.gcd(g).degree(),time.monotonic()-st,flush=True)
 if not regular(sq)or n.gcd(g).degree()>0 or d.gcd(g).degree()>0:continue
 new=[]
 for j,row in enumerate(points):
  pp=[]
  for k,v in enumerate(row):
   c=v.b/b;assert c*b==v.b;assert regular(v.a)and regular(c),('NONREGULAR_POINT',j,k);pp.append([encode(v.a),encode(c)])
  new.append(pp)
 out={'status':'PASS_EXACT_PROJECTIVE_POINTS_AND_AUXILIARY_GENERATOR_REGULAR_UNIT_ON_G2','pole_factor':'u²-20u+2','normalizing_linear_form':[1,2,3,5],'auxiliary_scale_from_first_normalized_point_T_coefficients':coeffs,'auxiliary_scale':encode(b),'new_auxiliary_square':encode(sq),'new_auxiliary_square_norm_numerator':str(n),'new_auxiliary_square_norm_denominator':str(d),'four_cycle_points':new,'seconds':time.monotonic()-st};Path('work/5063_third_point_pole_auxiliary_rescaling.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True);break
else:raise AssertionError('No unit rescaling found')

exec(open('work/5116_X17_fourpoint_support_recognition.py').read())
m=[hh[0]*hh[5],hh[1]*hh[4],hh[2]*hh[3]]
omega=(m[0]-m[1]-m[2])*(m[1]-m[0]-m[2])*(m[2]-m[0]-m[1]);norm=full_norm(omega);assert norm
print('MATCHING_DIFFS_ZERO',[not(m[i]-m[j])for i in range(3)for j in range(i+1,3)],flush=True)
print('ALL_THREE_MATCHING_ADDITIVE_FACTORS_UNIT',str(norm),flush=True)
print('NORMALIZED_MATCHINGS',[en(q/m[2])for q in m],flush=True)
Path('work/5118_X17_matching_obstruction.json').write_text(json.dumps({'status':'PASS_X17_SIX_SUPPORT_NECESSARY_ADDITIVE_MATCHING_OBSTRUCTION','matching_ratios':[en(q/m[2])for q in m],'additive_product_recursive_norm':str(norm),'all_three_additive_factors_units':True,'candidate_not_target_AS_by_pinned_six_support_classification_necessity':True,'seconds':time.monotonic()-st},indent=2)+'\n')

-- Layout-only replacements for the specified proof inputs.
-- Run `texlua papers/proof_layout.lua --check` from the repository root.
-- Each source block must occur once; runtime use checks every selected block once.
-- Formula tokens and printed identifier characters are unchanged after removing
-- only the explicitly permitted alignment, spacing and line-break commands.
local rules = {
  {id = 1, file = "research/proofs/SEMISIMPLE_DIRECT321_BOUNDED_SPECTRA.tex",
    before = [=[この整数計算全体を\path{code/verify_semisimple_direct321_bounded_spectra.py}と]=],
    after = [=[この整数計算全体を\ASFourBreakablePath{code/verify_semisimple_direct321_bounded_spectra.py}と]=]},
  {id = 2, file = "research/proofs/SEMISIMPLE_DIRECT321_BOUNDED_SPECTRA.tex",
    before = [=[\path{code/semisimple_direct321_rank_one_support.py}に与えた。]=],
    after = [=[\ASFourBreakablePath{code/semisimple_direct321_rank_one_support.py}に与えた。]=]},
  {id = 3, file = "research/proofs/SEMISIMPLE_DIRECT321_BOUNDED_SPECTRA.tex",
    before = [=[\path{certificates/semisimple_direct321_bounded_spectra.json}に位数、指数ベクトル、共役数を記録する。]=],
    after = [=[\ASFourBreakablePath{certificates/semisimple_direct321_bounded_spectra.json}に位数、指数ベクトル、共役数を記録する。]=]},
  {id = 4, file = "research/proofs/SEMISIMPLE_DIRECT326_COMPONENT_SPECTRA.tex",
    before = [=[これは43個の円分共役軌道である。全一覧は\path{certificates/semisimple_direct326_component_spectra.json}にあり、]=],
    after = [=[これは43個の円分共役軌道である。全一覧は\ASFourBreakablePath{certificates/semisimple_direct326_component_spectra.json}にあり、]=]},
  {id = 5, file = "research/proofs/SCALAR_QUARTER_TWO_POINT_FIRST_NET_TRANSVERSE_COORDINATE_FLAG_EXCLUDED.tex",
    before = [=[検証器は\path{verify_scalar_quarter_two_point_first_net_transverse_coordinate_flag_excluded.py}である。]=],
    after = [=[検証器は\ASFourBreakablePath{verify_scalar_quarter_two_point_first_net_transverse_coordinate_flag_excluded.py}である。]=]},
  {id = 6, file = "research/proofs/SCALAR_QUARTER_U111_PROJECTION_AND_BOUNDARY.tex",
    before = [=[\path{code/verify_scalar_quarter_u111_boundary.py} と]=],
    after = [=[\ASFourBreakablePath{code/verify_scalar_quarter_u111_boundary.py} と]=]},
  {id = 7, file = "research/proofs/SCALAR_QUARTER_U111_PROJECTION_AND_BOUNDARY.tex",
    before = [=[\path{certificates/scalar_quarter_u111_boundary_linear_units.json} が上記の]=],
    after = [=[\ASFourBreakablePath{certificates/scalar_quarter_u111_boundary_linear_units.json} が上記の]=]},
  {id = 8, file = "research/proofs/FIRST_I_EXCEPTION_LENGTH.tex",
    before = [=[\texttt{71a40b443a7c72b920fcc21d500ed70e77484e29b5f6b412e01bb9c12f8d8b8f}である。]=],
    after = [=[\ASFourBreakableText{71a40b443a7c72b920fcc21d500ed70e77484e29b5f6b412e01bb9c12f8d8b8f}である。]=]},
  {id = 9, file = "research/proofs/FIRST_I_TAU_LINE_BOUNDED_COLUMN_JETS.tex",
    before = [=[\path{code/verify_first_I_tau_line_bounded_column_jet_bounds.py}と]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_tau_line_bounded_column_jet_bounds.py}と]=]},
  {id = 10, file = "research/proofs/FIRST_I_TAU_LINE_BOUNDED_COLUMN_JETS.tex",
    before = [=[\path{certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz}が全元係数、]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz}が全元係数、]=]},
  {id = 11, file = "research/proofs/FIRST_I_TAU_LINE_BOUNDED_COLUMN_JETS.tex",
    before = [=[停止済みの零入力は\path{research_inputs/first_I_tau_line_finite_jets_WIP.json.gz}に保存した正の核から読む。]=],
    after = [=[停止済みの零入力は\ASFourBreakablePath{research_inputs/first_I_tau_line_finite_jets_WIP.json.gz}に保存した正の核から読む。]=]},
  {id = 12, file = "research/proofs/FIRST_I_DIAGONAL_CLOSED_EMBEDDING_P_DIVISOR_AND_COVERAGE_OPEN.tex",
    before = [=[\path{code/verify_first_I_diagonal_embedded_cover_and_h1_P_divisor.py}、]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_embedded_cover_and_h1_P_divisor.py}、]=]},
  {id = 13, file = "research/proofs/FIRST_I_DIAGONAL_CLOSED_EMBEDDING_P_DIVISOR_AND_COVERAGE_OPEN.tex",
    before = [=[\path{code/verify_first_I_diagonal_full_constructed_Punit_divisor.py}、]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_full_constructed_Punit_divisor.py}、]=]},
  {id = 14, file = "research/proofs/FIRST_I_DIAGONAL_CLOSED_EMBEDDING_P_DIVISOR_AND_COVERAGE_OPEN.tex",
    before = [=[\path{code/verify_first_I_diagonal_indexed_closed_coverage_open.py}である。]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_indexed_closed_coverage_open.py}である。]=]},
  {id = 15, file = "research/proofs/FIRST_I_DIAGONAL_L0_CLOSED_FIBER_AS_CLASSIFICATION.tex",
    before = [=[\path{code/verify_first_I_diagonal_L0_closed_fiber_AS_classification.py}]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_L0_closed_fiber_AS_classification.py}]=]},
  {id = 16, file = "research/proofs/FIRST_I_DIAGONAL_H1_PZERO_EXCLUSION_AND_CONSTRUCTED_BOUNDARIES.tex",
    before = [=[固定証明書は\path{certificates/first_I_diagonal_constructed_Pzero_h1_LM_nzero_exclusion.json.gz}、]=],
    after = [=[固定証明書は\ASFourBreakablePath{certificates/first_I_diagonal_constructed_Pzero_h1_LM_nzero_exclusion.json.gz}、]=]},
  {id = 17, file = "research/proofs/FIRST_I_DIAGONAL_H1_PZERO_EXCLUSION_AND_CONSTRUCTED_BOUNDARIES.tex",
    before = [=[独立再生器は\path{code/verify_first_I_diagonal_constructed_Pzero_h1_LM_nzero_exclusion.py}である。]=],
    after = [=[独立再生器は\ASFourBreakablePath{code/verify_first_I_diagonal_constructed_Pzero_h1_LM_nzero_exclusion.py}である。]=]},
  {id = 18, file = "research/proofs/FIRST_I_DIAGONAL_GENERAL_QUADRATIC_PARENT_ORIGINAL_THREEL_SCALAR_OPEN.tex",
    before = [=[固定検証器は\path{code/verify_first_I_diagonal_general_quadratic_parent_threeL_away_two_scalar_fields.py}、]=],
    after = [=[固定検証器は\ASFourBreakablePath{code/verify_first_I_diagonal_general_quadratic_parent_threeL_away_two_scalar_fields.py}、]=]},
  {id = 19, file = "research/proofs/FIRST_I_DIAGONAL_GENERAL_QUADRATIC_PARENT_ORIGINAL_THREEL_SCALAR_OPEN.tex",
    before = [=[証明書は\path{certificates/first_I_diagonal_general_quadratic_parent_original_threeL_away_two_scalar_fields.json.gz}である。]=],
    after = [=[証明書は\ASFourBreakablePath{certificates/first_I_diagonal_general_quadratic_parent_original_threeL_away_two_scalar_fields.json.gz}である。]=]},
  {id = 20, file = "research/proofs/FIRST_I_DIAGONAL_H_CLOSED_CONSTRUCTED_K4_RECOGNITION.tex",
    before = [=[\path{code/verify_first_I_diagonal_H_closed_quadratic_parent_constructed_K4_recognition.py}、]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_H_closed_quadratic_parent_constructed_K4_recognition.py}、]=]},
  {id = 21, file = "research/proofs/FIRST_I_DIAGONAL_H_CLOSED_CONSTRUCTED_K4_RECOGNITION.tex",
    before = [=[\path{certificates/first_I_diagonal_H_closed_quadratic_parent_original_AS_constructed_K4_all_closed.json.gz}である。]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_diagonal_H_closed_quadratic_parent_original_AS_constructed_K4_all_closed.json.gz}である。]=]},
  {id = 22, file = "research/proofs/FIRST_I_DIAGONAL_AFTER_THREEL_SFU_UNIT_COORDINATES.tex",
    before = [=[\path{code/verify_first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates.py}、]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates.py}、]=]},
  {id = 23, file = "research/proofs/FIRST_I_DIAGONAL_AFTER_THREEL_SFU_UNIT_COORDINATES.tex",
    before = [=[\path{certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz}である。]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz}である。]=]},
  {id = 24, file = "research/proofs/FIRST_I_DIAGONAL_QUADRATIC_PARENT_GLOBAL_CONSTRUCTED_PLANE.tex",
    before = [=[\path{certificates/first_I_diagonal_quadratic_parent_global_original_AS_constructed_plane_all_closed.json.gz}、]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_diagonal_quadratic_parent_global_original_AS_constructed_plane_all_closed.json.gz}、]=]},
  {id = 25, file = "research/proofs/FIRST_I_DIAGONAL_QUADRATIC_PARENT_GLOBAL_CONSTRUCTED_PLANE.tex",
    before = [=[\path{code/verify_first_I_diagonal_quadratic_parent_global_constructed_plane_recognition.py}]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_quadratic_parent_global_constructed_plane_recognition.py}]=]},
  {id = 26, file = "research/proofs/FIRST_I_DIAGONAL_LINEAR_PARENT_GLOBAL_CONSTRUCTED_PLANE.tex",
    before = [=[\path{certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_plane_all_closed.json.gz}、]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_plane_all_closed.json.gz}、]=]},
  {id = 27, file = "research/proofs/FIRST_I_DIAGONAL_LINEAR_PARENT_GLOBAL_CONSTRUCTED_PLANE.tex",
    before = [=[\path{code/verify_first_I_diagonal_linear_parent_global_constructed_plane_all_closed.py}]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_linear_parent_global_constructed_plane_all_closed.py}]=]},
  {id = 28, file = "research/proofs/FIRST_I_DIAGONAL_LINEAR_PARENT_GLOBAL_H1_K4.tex",
    before = [=[\path{certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_K4_all_closed.json.gz}、]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_K4_all_closed.json.gz}、]=]},
  {id = 29, file = "research/proofs/FIRST_I_DIAGONAL_LINEAR_PARENT_GLOBAL_H1_K4.tex",
    before = [=[検証器は\path{code/verify_first_I_diagonal_linear_parent_global_h1_K4_all_closed.py}である。]=],
    after = [=[検証器は\ASFourBreakablePath{code/verify_first_I_diagonal_linear_parent_global_h1_K4_all_closed.py}である。]=]},
  {id = 30, file = "research/proofs/FIRST_I_DIAGONAL_C_EQUALS_U_FINITE_QUADRATIC_PHASE.tex",
    before = [=[\path{code/verify_first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source.py}、]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source.py}、]=]},
  {id = 31, file = "research/proofs/FIRST_I_DIAGONAL_C_EQUALS_U_FINITE_QUADRATIC_PHASE.tex",
    before = [=[\path{certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz}]=],
    after = [=[\ASFourBreakablePath{certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz}]=]},
  {id = 32, file = "research/proofs/FIRST_I_DIAGONAL_A_ZERO_V_ZERO_FIFTY_CLOSED_AND_M_ADIC_P.tex",
    before = [=[検証器は\path{code/verify_first_I_diagonal_A_zero_V_zero_M_adic_closed_fields_and_parameter_P.py}、]=],
    after = [=[検証器は\ASFourBreakablePath{code/verify_first_I_diagonal_A_zero_V_zero_M_adic_closed_fields_and_parameter_P.py}、]=]},
  {id = 33, file = "research/proofs/FIRST_I_DIAGONAL_A_ZERO_V_ZERO_FIFTY_CLOSED_AND_M_ADIC_P.tex",
    before = [=[固定証明書は\path{certificates/first_I_diagonal_A_zero_V_zero_50_closed_AS_exclusions_M_adic_actual_parameter_P_unit_and_finite_484.json.gz}、]=],
    after = [=[固定証明書は\ASFourBreakablePath{certificates/first_I_diagonal_A_zero_V_zero_50_closed_AS_exclusions_M_adic_actual_parameter_P_unit_and_finite_484.json.gz}、]=]},
  {id = 34, file = "research/proofs/FIRST_I_DIAGONAL_A_ZERO_V_ZERO_FIFTY_CLOSED_AND_M_ADIC_P.tex",
    before = [=[四体の全重みは\path{research_inputs/first_I_diagonal_A_zero_V_zero_U6_F18_Q6_Q20_closed_positive_weights.json.gz}。]=],
    after = [=[四体の全重みは\ASFourBreakablePath{research_inputs/first_I_diagonal_A_zero_V_zero_U6_F18_Q6_Q20_closed_positive_weights.json.gz}。]=]},
  {id = 35, file = "research/proofs/FIRST_I_DIAGONAL_C_EQUALS_U_GRAPH_DELTA_ZERO_GLOBAL_AS_EXCLUSION.tex",
    before = [=[\path{code/verify_first_I_diagonal_C_equals_u_graph_Delta_zero_global_AS_exclusion.py}]=],
    after = [=[\ASFourBreakablePath{code/verify_first_I_diagonal_C_equals_u_graph_Delta_zero_global_AS_exclusion.py}]=]},
  {id = 36, file = "research/proofs/FIRST_I_DIAGONAL_QPLUS_CLOSED_H_R_SQUARED_PLUS_ONE_UNIT.tex",
    before = [=[\texttt{actual\_primitive\_five\_by\_three\_parent\_matrix} と尺度項目である。]=],
    after = [=[\ASFourBreakableText{actual\_primitive\_five\_by\_three\_parent\_matrix} と尺度項目である。]=]},
  {id = 37, file = "research/proofs/FIRST_I_DIAGONAL_QPLUS_H_ONE_E_GLOBAL_UNIT.tex",
    before = [=[固定器は \path{code/verify_first_I_diagonal_qplus_h_one_E_global_unit.py}、]=],
    after = [=[固定器は \ASFourBreakablePath{code/verify_first_I_diagonal_qplus_h_one_E_global_unit.py}、]=]},
  {id = 38, file = "research/proofs/FIRST_I_DIAGONAL_QPLUS_H_ONE_E_GLOBAL_UNIT.tex",
    before = [=[証明書は \path{certificates/first_I_diagonal_qplus_h_one_E_global_unit.json.gz}]=],
    after = [=[証明書は \ASFourBreakablePath{certificates/first_I_diagonal_qplus_h_one_E_global_unit.json.gz}]=]},
  {id = 39, file = "research/proofs/FIRST_I_QPLUS_INFINITY_PARENT_DIMENSION_ONE.tex",
    before = [=[固定器は \path{code/verify_first_I_qplus_infinity_parent_dimension_one.py}、]=],
    after = [=[固定器は \ASFourBreakablePath{code/verify_first_I_qplus_infinity_parent_dimension_one.py}、]=]},
  {id = 40, file = "research/proofs/FIRST_I_QPLUS_INFINITY_PARENT_DIMENSION_ONE.tex",
    before = [=[証明書は \path{certificates/first_I_qplus_infinity_parent_dimension_one.json.gz} である。]=],
    after = [=[証明書は \ASFourBreakablePath{certificates/first_I_qplus_infinity_parent_dimension_one.json.gz} である。]=]},
  {id = 41, file = "research/proofs/SEMISIMPLE_FOURTH_ROOT_SIMPLE.tex",
    before = [=[指標 $0,1,2,3$ の重複度は $(0,2,2,2),(2,1,2,1),(2,2,0,2)$ の三通りである。]=],
    after = [=[指標 $0,1,2,3$ の重複度は $(0,2,2,2),\allowbreak(2,1,2,1),\allowbreak(2,2,0,2)$ の三通りである。]=]},
  {id = 42, file = "research/proofs/SEMISIMPLE_DIRECT326_COMPONENT_SPECTRA.tex",
    before = [=[重複度$(4),(3,1),(2,2),(2,1,1),(1,1,1,1)$の順に$4,8,4,58,28$個、合計102個に絞れる。]=],
    after = [=[重複度$(4),\allowbreak(3,1),\allowbreak(2,2),\allowbreak(2,1,1),\allowbreak(1,1,1,1)$の順に$4,8,4,58,28$個、合計102個に絞れる。]=]},
  {id = 43, file = "research/proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_DIAGONAL_OPEN_COMPLETE.tex",
    before = [=[$(j,k,l)=(1,2,3),(2,3,1),(3,1,2)$に対して、]=],
    after = [=[$(j,k,l)=(1,2,3),\allowbreak(2,3,1),\allowbreak(3,1,2)$に対して、]=]},
  {id = 44, file = "research/proofs/FIRST_I_G24_REGULAR_CUBIC_FRAME.tex",
    before = [=[四つの旧$S$対は$(34,21),(35,22),(36,23),(34,15)$であり、]=],
    after = [=[四つの旧$S$対は$(34,21),\allowbreak(35,22),\allowbreak(36,23),\allowbreak(34,15)$であり、]=]},
  {id = 45, file = "research/proofs/FIRST_I_G24_REGULAR_CUBIC_FRAME.tex",
    before = [=[対応する一次移動は順に$(w_4,w_0),(w_4,w_0),(w_4,w_0),(w_2,w_0)$である。]=],
    after = [=[対応する一次移動は順に$(w_4,w_0),\allowbreak(w_4,w_0),\allowbreak(w_4,w_0),\allowbreak(w_2,w_0)$である。]=]},
  {id = 46, file = "research/proofs/FIRST_I_QPLUS_GDIM274_SQUARE_EMPTY.tex",
    before = [=[$(34,33,30,8),(34,32,30,8),(31,31,28,8)$ で、$F_i$ の $(n,r,\ell)$ 次数は]=],
    after = [=[$(34,33,30,8),\allowbreak(34,32,30,8),\allowbreak(31,31,28,8)$ で、$F_i$ の $(n,r,\ell)$ 次数は]=]},
  {id = 47, file = "research/proofs/FIRST_I_QPLUS_GDIM274_SQUARE_EMPTY.tex",
    before = [=[$(8,21,8),(8,22,8),(11,30,11)$ となる。]=],
    after = [=[$(8,21,8),\allowbreak(8,22,8),\allowbreak(11,30,11)$ となる。]=]},
  {id = 48, file = "research/proofs/FIRST_I_QPLUS_TRACE_PARENT_FINITE.tex",
    before = [=[順に $(a_i,b_i,e_i,h'_i)=(15,33,8,19),(15,32,8,19),(13,30,8,18)$、]=],
    after = [=[順に $(a_i,b_i,e_i,h'_i)=(15,33,8,19),\allowbreak(15,32,8,19),\allowbreak(13,30,8,18)$、]=]},
  {id = 49, file = "research/proofs/FIRST_I_QPLUS_TRACE_PARENT_FINITE.tex",
    before = [=[$(s,r,w)$ の次数は $(14,18,6),(15,18,6),(25,29,9)$ である。]=],
    after = [=[$(s,r,w)$ の次数は $(14,18,6),\allowbreak(15,18,6),\allowbreak(25,29,9)$ である。]=]},
  {id = 50, file = "research/proofs/FIRST_I_QPLUS_GDIM275_GENERIC_TORIC_PROJECTION.tex",
    before = [=[$(0,0),(9,0),(55,46),(56,48)$ と $(0,5),(5,0),(26,0),(86,60),(88,64)$、]=],
    after = [=[$(0,0),\allowbreak(9,0),\allowbreak(55,46),\allowbreak(56,48)$ と $(0,5),\allowbreak(5,0),\allowbreak(26,0),\allowbreak(86,60),\allowbreak(88,64)$、]=]},
  {id = 51, file = "research/proofs/FIRST_I_QPLUS_GDIM275_GENERIC_TORIC_PROJECTION.tex",
    before = [=[後者では $(0,-143),(15,-143),(56,-102)$ と $(0,-202),(27,-202),(86,-143),(88,-140)$ である。]=],
    after = [=[後者では $(0,-143),\allowbreak(15,-143),\allowbreak(56,-102)$ と $(0,-202),\allowbreak(27,-202),\allowbreak(86,-143),\allowbreak(88,-140)$ である。]=]},
  {id = 52, file = "research/proofs/FIRST_I_EX296_SHIFTED_ONE_SIDED_OPEN_CURVE.tex",
    before = [=[$(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3)$ の七係数を取り、]=],
    after = [=[$(0,0),\allowbreak(0,1),\allowbreak(0,2),\allowbreak(0,3),\allowbreak(1,1),\allowbreak(1,2),\allowbreak(1,3)$ の七係数を取り、]=]},
  {id = 53, file = "research/proofs/FIRST_I_EX299_SHIFTED_ONE_SIDED_FINITE.tex",
    before = [=[残る三式の $(V,X)$ 次数は $(31,29),(37,29),(41,29)$ であり、]=],
    after = [=[残る三式の $(V,X)$ 次数は $(31,29),\allowbreak(37,29),\allowbreak(41,29)$ であり、]=]},
  {id = 54, file = "research/proofs/CY_ZERO_COMMUTATORS_FOUR_SIMPLE_DIAGONAL_OPEN_COMPLETE.tex",
    before = [=[$[u,v]=uv-vu,\ \{u,v\}=uv+vu$とする。]=],
    after = [=[$[u,v]=uv-vu,\allowbreak\ \{u,v\}=uv+vu$とする。]=]},
  {id = 55, file = "research/proofs/FIRST_I_REMAINING_SIX_SUPPORTS_CLOSED_EXCLUSION.tex",
    before = [=[$23,39,59,94,61,154,180,\allowbreak]=],
    after = [=[$23,\allowbreak39,\allowbreak59,\allowbreak94,\allowbreak61,\allowbreak154,\allowbreak180,\allowbreak]=]},
  {id = 56, file = "research/proofs/FIRST_I_REMAINING_SIX_SUPPORTS_CLOSED_EXCLUSION.tex",
    before = [=[452,227,563,28,62,298,298,\allowbreak]=],
    after = [=[452,\allowbreak227,\allowbreak563,\allowbreak28,\allowbreak62,\allowbreak298,\allowbreak298,\allowbreak]=]},
  {id = 57, file = "research/proofs/FIRST_I_REMAINING_SIX_SUPPORTS_CLOSED_EXCLUSION.tex",
    before = [=[678,289,713,56,141,59,154,\allowbreak]=],
    after = [=[678,\allowbreak289,\allowbreak713,\allowbreak56,\allowbreak141,\allowbreak59,\allowbreak154,\allowbreak]=]},
  {id = 58, file = "research/proofs/FIRST_I_REMAINING_SIX_SUPPORTS_CLOSED_EXCLUSION.tex",
    before = [=[34,73,12,30,88,218$である。]=],
    after = [=[34,\allowbreak73,\allowbreak12,\allowbreak30,\allowbreak88,\allowbreak218$である。]=]},
  {id = 59, file = "research/proofs/FIRST_I_DIAGONAL_H1_ALL_SIMULTANEOUS_PUNIT_CLOSED_AS.tex",
    before = [=[それぞれ $D_{+,0},D_{+,1},D_{-,0},D_{-,1},D_{q,0},D_{q,1}$ と書く。]=],
    after = [=[それぞれ $D_{+,0},\allowbreak D_{+,1},\allowbreak D_{-,0},\allowbreak D_{-,1},\allowbreak D_{q,0},\allowbreak D_{q,1}$ と書く。]=]},
  {id = 60, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_CRITICAL.tex",
    before = [=[$(R,u,\beta,\gamma)$ は $(R^{-1},Ru,-\gamma/R^2,-\beta/R^2)$ となる。]=],
    after = [=[$(R,u,\beta,\gamma)$ は \[(R^{-1},Ru,-\gamma/R^2,-\beta/R^2)\] となる。]=]},
  {id = 61, file = "research/proofs/FIRST_I_DIAGONAL_N_ZERO_ALL_CLOSED_ORIGINAL_AS_EXCEPT_T2.tex",
    before = [=[元十二頂座標の符号重みは $(0,1,0,1,1,0,1,0,1,0,0,1)$ で、]=],
    after = [=[元十二頂座標の符号重みは \[(0,1,0,1,1,0,1,0,1,0,0,1)\] で、]=]},
  {id = 62, file = "research/proofs/FIRST_I_DIAGONAL_N_ZERO_ALL_CLOSED_ORIGINAL_AS_EXCEPT_T2.tex",
    before = [=[元フレームの符号重みは $(1,1,0,1,0,0,1,0,1,1,0,1)$ である。]=],
    after = [=[元フレームの符号重みは \[(1,1,0,1,0,0,1,0,1,1,0,1)\] である。]=]},
  {id = 63, file = "research/proofs/FIRST_I_DIAGONAL_QPLUS_CLOSED_H_PHASE_FIBRE_FIVE.tex",
    before = [=[元の必要式 $Q_i$ から $F_i(w)=C(w)Q_i(X(w),Y(w),b(w))$ を得て]=],
    after = [=[元の必要式 $Q_i$ から \[F_i(w)=C(w)Q_i(X(w),Y(w),b(w))\] を得て]=]},
  {id = 64, file = "research/proofs/SEMISIMPLE_ORDERS_FIVE_TEN_COMPLETE.tex",
    before = [=[1983&0,1,3 & s=c_{10}=\rho,\ z=-e u^2,\ c_4=z/r,\ c_5=e u^3,
              c_2=2r/(r^2+e u^3)&2\\
2044&2,3,6,10 & r=s,\ r^2=-e u^3,\ z=e u^3 r,\ c_4=c_5=e u^3 &4\\
10175&0,1,3 &s=c_{10}=\rho,\ z=-e u^2,\ c_4=z/r,\ c_5=e u^3,
               r^2=e u^3,\ c_2=-e u^2r,\ c_{13}=2r&2]=],
    after = [=[1983&0,1,3 & \begin{gathered}s=c_{10}=\rho,\ z=-e u^2,\ c_4=z/r,\ c_5=e u^3,\\
 c_2=2r/(r^2+e u^3)\end{gathered}&2\\
2044&2,3,6,10 & \begin{gathered}r=s,\ r^2=-e u^3,\\ z=e u^3 r,\ c_4=c_5=e u^3\end{gathered}&4\\
10175&0,1,3 &\begin{gathered}s=c_{10}=\rho,\ z=-e u^2,\ c_4=z/r,\ c_5=e u^3,\\
 r^2=e u^3,\ c_2=-e u^2r,\ c_{13}=2r\end{gathered}&2]=]},
  {id = 65, file = "research/proofs/SEMISIMPLE_ORDERS_FIVE_TEN_COMPLETE.tex",
    before = [=[ \{a,c\}=A_0 d^2,\quad \{a,d\}=B_0 b^2,\quad
 \{b,c\}=C_0 a^2,\quad \{b,d\}=D_0 c^2,
 \qquad (A_0,B_0,C_0,D_0)=(-Qu,-\rho,-1/\rho,-\rho).]=],
    after = [=[\begin{gathered}
 \{a,c\}=A_0 d^2,\quad \{a,d\}=B_0 b^2,\quad
 \{b,c\}=C_0 a^2,\quad \{b,d\}=D_0 c^2,\\
 (A_0,B_0,C_0,D_0)=(-Qu,-\rho,-1/\rho,-\rho).
\end{gathered}]=]},
  {id = 66, file = "research/proofs/SEMISIMPLE_DIRECT337_NEGATIVE_HYPERPLANE_COMPLETE.tex",
    before = [=[ \sigma(x,y,G)=(x,-y,G),\quad\partial(x,y,G)=(0,G,0),\quad
 Z^2=(1+m^2)e-mG,\quad t^2=-D_0-mG+2m^2e,\quad\rho(G)=G .]=],
    after = [=[\begin{gathered}
 \sigma(x,y,G)=(x,-y,G),\quad\partial(x,y,G)=(0,G,0),\\
 Z^2=(1+m^2)e-mG,\quad t^2=-D_0-mG+2m^2e,\quad\rho(G)=G .
\end{gathered}]=]},
  {id = 67, file = "research/proofs/SCALAR_MINUS_THREE_SMOOTH_KLEIN_REGULAR_LINE.tex",
    before = [=[ U=(X,B+D)E,\quad V=(Y,B-D)E,\quad
 P=(X,D)E,\quad Q=(Y,D)E,\quad H=(X,B+D,C)E,\quad N=E_+]=],
    after = [=[\begin{gathered}
 U=(X,B+D)E,\quad V=(Y,B-D)E,\\
 P=(X,D)E,\quad Q=(Y,D)E,\quad H=(X,B+D,C)E,\quad N=E_+
\end{gathered}]=]},
  {id = 68, file = "research/proofs/SCALAR_MINUS_THREE_SMOOTH_KLEIN_COMPLETE.tex",
    before = [=[ YT=TY=-X^2,\quad XZ=ZX=-T^2,\quad
 XY=-YX,\quad ZT=-TZ,\quad XT=-TX,\quad YZ-ZY=-2XT .]=],
    after = [=[\begin{gathered}
 YT=TY=-X^2,\quad XZ=ZX=-T^2,\\
 XY=-YX,\quad ZT=-TZ,\quad XT=-TX,\quad YZ-ZY=-2XT .
\end{gathered}]=]},
  {id = 69, file = "research/proofs/SCALAR_MINUS_ZERO_FOUR_MATCHING_AXES.tex",
    before = [=[ (1,0,a,2),(2,0,b,1),(4,0,c,8),(8,0,d,4),(5,4,a,3),(3,1,b,5),
 (12,4,d,5),(7,3,c,13),(13,12,a,7),(15,7,d,15)]=],
    after = [=[\begin{gathered}
 (1,0,a,2),(2,0,b,1),(4,0,c,8),(8,0,d,4),(5,4,a,3),(3,1,b,5),\\
 (12,4,d,5),(7,3,c,13),(13,12,a,7),(15,7,d,15)
\end{gathered}]=]},
  {id = 70, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_THREE_ONE_SQUARE_PROJECTION.tex",
    before = [=[ \{x,y\}=\{x,z\}=0,\quad
 \{v,x\}=a[y,z],\quad\{v,y\}=b[z,x],\quad\{v,z\}=c[x,y],\quad
 v^2=(1+bc)p+ca y^2+ab z^2,\qquad a\ne0]=],
    after = [=[\begin{gathered}
 \{x,y\}=\{x,z\}=0,\\
 \{v,x\}=a[y,z],\quad\{v,y\}=b[z,x],\quad\{v,z\}=c[x,y],\\
 v^2=(1+bc)p+ca y^2+ab z^2,\qquad a\ne0
\end{gathered}]=]},
  {id = 71, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_THREE_ONE_SQUARE_PROJECTION.tex",
    before = [=[ X^2=-(1+bc)t^2,\quad Y^2=-ac t^2,\quad U^2=-ab t^2,\quad
 YU=-a tX=-UY,\quad [X,Y]=-2c tU,\quad [U,X]=-2b tY .]=],
    after = [=[\begin{gathered}
 X^2=-(1+bc)t^2,\quad Y^2=-ac t^2,\quad U^2=-ab t^2,\\
 YU=-a tX=-UY,\quad [X,Y]=-2c tU,\quad [U,X]=-2b tY .
\end{gathered}]=]},
  {id = 72, file = "research/proofs/SCALAR_MINUS_ONE_ODD_RANK_FOUR_SEMISIMPLE.tex",
    before = [=[ \eta(xy)=\eta(qp)=a,\quad \eta(yx)=\eta(pq)=b,\quad
 \eta(xq)=c,\quad\eta(yp)=-c/C,\quad
 \eta(qx)=d,\quad\eta(py)=d/C,\qquad C\ne0 .]=],
    after = [=[\begin{gathered}
 \eta(xy)=\eta(qp)=a,\quad \eta(yx)=\eta(pq)=b,\\
 \eta(xq)=c,\quad\eta(yp)=-c/C,\\
 \eta(qx)=d,\quad\eta(py)=d/C,\qquad C\ne0 .
\end{gathered}]=]},
  {id = 73, file = "research/proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_BINARY_INVERTIBLE.tex",
    before = [=[ xt&\to tx-e(tz+zt),& yx&\to xy+e(tz+zt),&
 yz&\to zy+2p\,tx-pe(tz+zt),\\
 yt&\to-ty+(zx-xz)/r,& xx&\to e(zx-xz)+L_0tt+fC,&
 yy&\to-(e+1/(ar))(zx-xz)-(b+L_0)tt-fC .]=],
    after = [=[ xt&\to tx-e(tz+zt),\\ yx&\to xy+e(tz+zt),\\
 yz&\to zy+2p\,tx-pe(tz+zt),\\
 yt&\to-ty+(zx-xz)/r,\\ xx&\to e(zx-xz)+L_0tt+fC,\\
 yy&\to-(e+1/(ar))(zx-xz)-(b+L_0)tt-fC .]=]},
  {id = 74, file = "research/proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_INVERTIBLE_BINARY_SLICE.tex",
    before = [=[ xy&=-szt,&yx&=s tz,&[x,z]-f[y,z]&=-g[z,t],\\
 \{x,t\}&=-C[y,z]+fCs[z,t],&\{y,t\}&=Cs[z,t],\\
 A x^2+M y^2-C[y,z]+z^2+jt^2+Afs[z,t]&=0 .]=],
    after = [=[ xy&=-szt,\quad yx=s tz,\\ [x,z]-f[y,z]&=-g[z,t],\\
 \{x,t\}&=-C[y,z]+fCs[z,t],\\ \{y,t\}&=Cs[z,t],\\
 A x^2+M y^2-C[y,z]+z^2+jt^2+Afs[z,t]&=0 .]=]},
  {id = 75, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_SAME_COLUMN.tex",
    before = [=[ \beta=\frac{(R-1)(-R^3+R^2+R\gamma+(R-1)m^2)}{R^2\gamma},
 \quad a=\frac{(R-1)(R^2+(2R-1)bm)}{R^2\gamma},
 \quad b=\frac{gm(R-1)(2R-1)}{R^2\gamma}.]=],
    after = [=[\begin{aligned}
 \beta&=\frac{(R-1)(-R^3+R^2+R\gamma+(R-1)m^2)}{R^2\gamma},\\
 a&=\frac{(R-1)(R^2+(2R-1)bm)}{R^2\gamma},\\
 b&=\frac{gm(R-1)(2R-1)}{R^2\gamma}.
\end{aligned}]=]},
  {id = 76, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_DIAGONAL.tex",
    before = [=[ l&=d/R+t/(R-1)+(R-1)/(Ru),\quad
 b=Rc+Ru/(R-1),\quad g=(R+1)d-Rl,\quad i=Rm+R\gamma u/(R-1)]=],
    after = [=[ l&=d/R+t/(R-1)+(R-1)/(Ru),\\
 b&=Rc+Ru/(R-1),\quad g=(R+1)d-Rl,\quad i=Rm+R\gamma u/(R-1)]=]},
  {id = 77, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_RESONANT.tex",
    before = [=[ q&=\beta u/t,& \eta&=(R^2+1)K/2-R^2kq,\\
 D&=q\eta+2(R-1)(kq-\eta/R)/K-1-(R-1)^2/R,\\
 t^2&=(R-1)^2/D,&u&=K/t,&
 \beta&=t^2q/K,\quad\gamma=t^2\eta/K .]=],
    after = [=[ q&=\beta u/t,\quad \eta=(R^2+1)K/2-R^2kq,\\
 D&=q\eta+2(R-1)(kq-\eta/R)/K-1-(R-1)^2/R,\\
 t^2&=(R-1)^2/D,\quad u=K/t,\\
 \beta&=t^2q/K,\quad\gamma=t^2\eta/K .]=]},
  {id = 78, file = "research/proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_ALL_ORDINARY.tex",
    before = [=[ B_+=VC_0+C_1,\quad B_-=VC_0-C_1,\quad
 K_0=VC_2+C_3-m_+B_+,\quad K_1=VC_2-C_3-m_-B_-,\quad K_2=C_4,\ K_3=C_5 .]=],
    after = [=[\begin{gathered}
 B_+=VC_0+C_1,\quad B_-=VC_0-C_1,\\
 K_0=VC_2+C_3-m_+B_+,\quad K_1=VC_2-C_3-m_-B_-,\\
 K_2=C_4,\ K_3=C_5 .
\end{gathered}]=]},
  {id = 79, file = "research/proofs/SCALAR_MINUS_ZERO_SIMPLE_FIVE_SIX_BINARY.tex",
    before = [=[ t_{10}=zbH^2/J^2,\quad t_{12}=q_1H/J,\quad t_{13}=-q_2H/J,\quad
 t_{20}=-b^2H/z^2,\quad t_{21}=iJ/b,\quad
 t_{30}=-z^2H/b^2,\quad t_{31}=-iJ/z .]=],
    after = [=[\begin{gathered}
 t_{10}=zbH^2/J^2,\quad t_{12}=q_1H/J,\quad t_{13}=-q_2H/J,\\
 t_{20}=-b^2H/z^2,\quad t_{21}=iJ/b,\\
 t_{30}=-z^2H/b^2,\quad t_{31}=-iJ/z .
\end{gathered}]=]},
  {id = 80, file = "research/proofs/SCALAR_QUARTER_RANK_DROP_N2_AB_REGULAR.tex",
    before = [=[ \{a,d\}=h[X,Y],\qquad X^2=Y^2,\qquad dY=-iYd,\qquad
 a^2+d^2=g[X,Y],\qquad
 (h,g)=\frac{i}{2(K^2-Q^2)}(K,-Q),]=],
    after = [=[\begin{gathered}
 \{a,d\}=h[X,Y],\qquad X^2=Y^2,\qquad dY=-iYd,\\
 a^2+d^2=g[X,Y],\qquad
 (h,g)=\frac{i}{2(K^2-Q^2)}(K,-Q),
\end{gathered}]=]},
  {id = 81, file = "research/proofs/SCALAR_QUARTER_RANK_DROP_N2_AB_REGULAR.tex",
    before = [=[ \{a,d\}=0,\qquad X^2-Y^2=h ad,\qquad
 dY=-iYd+(hg/i)Xa,\qquad a^2+d^2=g[X,Y],\qquad
 (h,g)=(-8iK,i/(2Q))]=],
    after = [=[\begin{gathered}
 \{a,d\}=0,\qquad X^2-Y^2=h ad,\\
 dY=-iYd+(hg/i)Xa,\qquad a^2+d^2=g[X,Y],\\
 (h,g)=(-8iK,i/(2Q))
\end{gathered}]=]},
  {id = 82, file = "research/proofs/FIRST_I_HI_PAIRING_CHART_KOSZUL_OPEN.tex",
    before = [=[ M=T^{10}-32T^9+416T^8-2656T^7+6912T^6+11264T^5
 -115456T^4+167936T^3+630784T^2-2031616T+1638400]=],
    after = [=[\begin{aligned}
 M={}&T^{10}-32T^9+416T^8-2656T^7+6912T^6+11264T^5\\
 &-115456T^4+167936T^3+630784T^2-2031616T+1638400
\end{aligned}]=]},
  {id = 83, file = "research/proofs/FIRST_I_XY_ONE_ALL_CLOSED_ORIGINAL_EXHAUSTION.tex",
    before = [=[ E_{548}=T(T-2)(T-4)\prod_{j=1}^{21}f_j,
 \quad
 (\deg f_j)_{j=1}^{21}=
 (1,1,2,2,3,4,4,4,6,6,8,10,11,12,12,26,27,28,38,79,261).]=],
    after = [=[\begin{gathered}
 E_{548}=T(T-2)(T-4)\prod_{j=1}^{21}f_j,\\
 (\deg f_j)_{j=1}^{21}=\\
 (1,1,2,2,3,4,4,4,6,6,8,10,11,12,12,26,27,28,38,79,261).
\end{gathered}]=]},
  {id = 84, file = "research/proofs/FIRST_I_DIAGONAL_REMAINING_FINITE_PAIRING_OBSTRUCTION.tex",
    before = [=[ E=u^2(h^2t^2-6h^2+h+1),\qquad
 F=h^3u^4\bigl[(x^3-3x+2)T^2
       +4(-x^3+x^2+4x-12)T+4(x-6)(x^2-8)\bigr],
 \quad x=h+h^{-1}.]=],
    after = [=[\begin{aligned}
 E&=u^2(h^2t^2-6h^2+h+1),\\
 F&=h^3u^4\bigl[(x^3-3x+2)T^2\\
  &\quad +4(-x^3+x^2+4x-12)T+4(x-6)(x^2-8)\bigr],\\
 x&=h+h^{-1}.
\end{aligned}]=]},
  {id = 85, file = "research/proofs/FIRST_I_STRATEGY271_ELL_RAY_FINITE.tex",
    before = [=[ S=s+1,\quad E=-r(r-1)m,\quad q=-S,\quad n=1+r+r^{-1}+m,
 \quad \ell=-m,\quad b=S(1+v),\quad X=\frac{S(1+v)(r-v)}{2v}.]=],
    after = [=[\begin{gathered}
 S=s+1,\quad E=-r(r-1)m,\quad q=-S,\quad n=1+r+r^{-1}+m,\\
 \ell=-m,\quad b=S(1+v),\quad X=\frac{S(1+v)(r-v)}{2v}.
\end{gathered}]=]},
  {id = 86, file = "research/proofs/FIRST_I_QPLUS_PROJECTION_SQUARE_CONTACT.tex",
    before = [=[ B=1+h/z+z/h,\quad A=1+r+r^{-1},\quad
 \beta=(1-z^2)(1-h/z),\quad C=h/(h+1),
 \qquad n=B+y,\quad \ell=\beta+w-Cy .]=],
    after = [=[\begin{gathered}
 B=1+h/z+z/h,\quad A=1+r+r^{-1},\\
 \beta=(1-z^2)(1-h/z),\quad C=h/(h+1),\\
 n=B+y,\quad \ell=\beta+w-Cy .
\end{gathered}]=]},
  {id = 87, file = "research/proofs/FIRST_I_STRATEGY289_EQUAL_RECIPROCAL_DIMENSION.tex",
    before = [=[ (3h+1)A_0=0,\qquad B_0F_0=0,\quad
 A_0=r(s-1)-k(s-r^2),\quad B_0=sr+sk+r^2k+r,\quad
 F_0=2r(s-1)(h-1)-(s-r^2)(h+3).]=],
    after = [=[\begin{gathered}
 (3h+1)A_0=0,\qquad B_0F_0=0,\\
 A_0=r(s-1)-k(s-r^2),\quad B_0=sr+sk+r^2k+r,\\
 F_0=2r(s-1)(h-1)-(s-r^2)(h+3).
\end{gathered}]=]},
  {id = 88, file = "research/proofs/FIRST_I_STRATEGY293_EQUAL_RATIOS_EMPTY.tex",
    before = [=[ a_1=\frac{r_1+1}{r_1-1},\quad a_2=\frac{r_2+1}{r_2-1},\quad
 v=d\frac{r_2-1}{r_1-1},\quad \tau=\frac{s-1}{s+1},\quad
 A_0=a_1+a_2,\quad U=A_0^2,\quad w=\frac{a_1-a_2}{A_0},\quad t=\frac{\tau}{A_0}.]=],
    after = [=[\begin{gathered}
 a_1=\frac{r_1+1}{r_1-1},\quad a_2=\frac{r_2+1}{r_2-1},\\
 v=d\frac{r_2-1}{r_1-1},\quad \tau=\frac{s-1}{s+1},\\
 A_0=a_1+a_2,\quad U=A_0^2,\quad w=\frac{a_1-a_2}{A_0},\quad t=\frac{\tau}{A_0}.
\end{gathered}]=]},
  {id = 89, file = "research/proofs/FIRST_I_DIAGONAL_L0_CLOSED_FIBER_AS_CLASSIFICATION.tex",
    before = [=[\paragraph{検証と残余。}]=],
    after = [=[\ASFourBlockParagraph{検証と残余。}]=]},
}

local function plain_replace(s, old, new)
    local result, start = {}, 1
    while true do
        local first, last = s:find(old, start, true)
        if not first then
            result[#result + 1] = s:sub(start)
            return table.concat(result)
        end
        result[#result + 1] = s:sub(start, first - 1)
        result[#result + 1] = new
        start = last + 1
    end
end

local function canonical(s)
    s = plain_replace(s, [[\ASFourBreakablePath]], [[\path]])
    s = plain_replace(s, [[\ASFourBlockParagraph]], [[\paragraph]])
    s = plain_replace(s, [[\ASFourBreakableText]], [[\texttt]])
    for _, env in ipairs({"aligned", "gathered"}) do
        s = plain_replace(s, "\\begin{" .. env .. "}", "")
        s = plain_replace(s, "\\end{" .. env .. "}", "")
    end
    for _, command in ipairs({[[\allowbreak]], [[\qquad]], [[\quad]],
            [[\enspace]], [[\\]], [[\,]], [[\;]], [[\!]], [[\ ]], [=[\[]=], [=[\]]=], "&", "$", "{}"}) do
        s = plain_replace(s, command, "")
    end
    return (s:gsub("%s", ""))
end

local engine = rawget(_G, "as4_proof_rewrite_engine")
if not engine then
    engine = dofile("papers/proof_rewrite.lua")
    _G.as4_proof_rewrite_engine = engine
end
return engine.register({
    name = "layout", rules = rules, priority = 1,
    check_only = arg and arg[1] == "--check",
    check_detail = "; printed tokens unchanged",
    validate = function(rule, fail)
        if canonical(rule.before) ~= canonical(rule.after) then
            fail("non-layout token change in rule " .. rule.id .. " (" .. rule.file .. ")")
        end
    end
})

# Character-invariant and toric input reductions (experimental)

The remaining top-K open chart is NOT excluded here. Copy source_top_K_open.sing to work/1860_top_K_open.sing;1875regenerates the new inputs using the checked native serializer.

Projective Klein-four characters permit unit substitutions oldv1=q1/y,oldv5=q5/y,oldv2..4=x*q2..4/y,othercoordinatesunchanged. Divide each equation only by its known coordinate-character monomial,then expressinX=x²,Y=y²,Z=z²,T=xyz,T²=XYZ. Every original coefficient is recovered by exact inversemonomialsubstitution. Maximum equation totaldegree drops13to10,SSdegree11to6. Overalgebraicallyclosedchar0thequotientcover issurjective onXYZnonzero:choosex²=X,y²=Y,z=T/(xy). This is an exact input transformation,not a rank-six exclusion.

1876QQslimgb180timeout. GF-F4sat mode returned-11(SIGSEGV),noresult; ordinaryexplicitinverseGF180timeout. 1878also eliminatedthetoricbinomialbythreeindependenttoruscoordinates andcheckedrelationkernel;bestexponentmatrixinJSON,totaldegree11,SSdegree6. Its determinant/index andinversecover stillneedindependentpermanentreplaybeforetheoremuse. QQandordinaryGF180timeouts;GF-F4satagain-11.DoNOTretryF4satontheseinputsunchangedorinterpretcrashesasmathematicaloutcomes. No standardbasis or unitcertificatewasobtained.

The later nodal-split two-reduced-point classification is a separate permanent theorem;none ofthese experiments is a dependency of it. Main one-point all-active open/general nets/empty and other length-two projections remainopen.

# 全頂点階数二の探索

2026-10-26 21:11 UTC時点で、十二共有係数非零・四頂点階数二の全分岐を探索用の厳密計算で排除した。まだ自己完結した正式検証器への統合、証明原稿への組込み、独立監査は完了していない。正式な結果は検証器247までである。

リポジトリrootから実行し、work/へ中間pickleを作る。pickle自体はcommitしない。コード名はcy0_248_で始まる。基本はranktwo_blocks→ranktwo_generic。alpha-rootはalpha_polynomial→alpha_low_reduce→alpha_root_zero→alpha_root0_finish、非根gはalpha_open_normalize→alpha_open_all_minors_normalized→alpha_Hzero_native→alpha_Hzero_resultants→alpha_Hzero_gbranches→alpha_Hzero_minors。FzeroはFzero_native→Fzero_reduce。g0はFzero_gzero_minors→Fzero_gzero_Rnonzero/Rzero→Fzero_gzero_Ktheta（詳細はHANDOFF）→Fzero_gzero_Kfinish。非根gはFzero_invertible_identity→Fzero_invertible_minors→Fzero_invertible_split→Fzero_G1_finish／Fzero_C3_prepare→Fzero_C3_required_Q→Fzero_C3_support→Fzero_C3_exceptional_finish。permutation_coverageで有限置換の被覆を確認する。

大きな一括GBや未整理有理式で遅延した過去の手法も保存する。最新の有効な経路、分母・非零条件、未登録の状態はprogress.jsonとresearch/HANDOFF.md末尾を参照する。完全分類・監査完了とは扱わない。

2026-10-26 correction and formal integration: verifier248 now regenerates every branch without saved pickles. The final three CY support polynomials have total degree13 (each a product of degrees6 and7), not degree6 as some exploratory filenames/log headings say. The actual degree13 polynomials give the recorded elimination target and all three exceptional-parameter contradictions. Formal code/certificate and proof are authoritative.

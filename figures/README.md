# 図表生成スクリプト案（図1〜表2・internal evaluation record (2026-12-09) 構成）

いずれも**案（ドラフト）**。入力パスは実行環境に合わせて設定すること（ENV で上書き）。
入力の出所（論文実施時の成果物名）:
- 型別カバレッジ = posclass24/59/62 系出力（scripts/score/）
- res13 パーサンプル = run_eb1129.py 出力 score_*.tsv（.32:work/ext61・63 現存・md5/ 記録）
- 検定結果 = narrowed_primary53.tsv（§9 凍結 3 検定・内部アーカイブ産出）

| スクリプト | 作るもの | 主入力 |
|---|---|---|
| fig1_junction_types.py | 図1 結合部断片の型と cutadapt で切れない仕組み | posclass 型別 + TSO2H2.fa |
| table1_real_types.py | 表1 実データの型別割合と trimTSO/x10 残存（16,378 内訳） | posclass62/64 カバレッジ |
| fig2_res13_persample.py | 図2 Set B 20 サンプル + 未使用 3 ライブラリの res13 対応比較 | score_*.tsv |
| table2_tests.py | 表2 主要検定 3 + 効果量（Wilcoxon/Holm/TOST/HL+CI） | narrowed_primary53.tsv |

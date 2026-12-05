# Figure 2 count input

`raw_counts.xls` is a tab-delimited text file containing gene names, 60 sample columns from 30 matched Sichuan pairs, and gene annotation columns. The Figure 2 script selects the sample columns and matches pairs by the sample identifier following each `T` or `H` prefix. `T` corresponds to tumor and `H` to patient-matched adjacent non-tumor tissue. The input checksum is in `docs/INPUT_MANIFEST.tsv`.

`expected_results/DESeq2_paired_T_vs_H_DEG_summary.csv` provides the expected DEG totals. The analysis calculates its results directly from the count matrix.

source("R/core.R")
cat("### Tm_NN  (expect vs Biopython)\n")
ref_tm <- c("GCGGAACTGAAATTTGAT"=50.6575,"ATGGCGGAACTGAAATTT"=52.0649,
            "TTCCCAGCTCTGCGGATC"=58.9005,"TACTTCCAATCCATGGCGGAACTGAAA"=62.4345,
            "GGGGCCCCGGGGCCCC"=71.1918,"ATATATATATATATAT"=22.6035,
            "CAGACCGCCACCGCTCAT"=62.2654)
got <- calculate_tm(names(ref_tm))
for (i in seq_along(ref_tm)) {
  cat(sprintf("%-28s got=%8.4f  ref=%8.4f  diff=%+.4f\n",
              names(ref_tm)[i], got[i], ref_tm[i], got[i]-ref_tm[i]))
}
cat(sprintf("max |diff| Tm = %.4f\n\n", max(abs(got-ref_tm))))

cat("### Protein MW (expect vs Biopython average)\n")
ref_mw <- c("MHHHHHHSSGVDLGTENLYFQSMAELKFDPQSWE"=4033.337,
            "MAELKFDPQSWEAENLYFQS"=2433.646,
            "ACDEFGHIKLMNPQRSTVWY"=2395.713,
            "MKWVTFISLLLLFSSAYS"=2106.524)
for (p in names(ref_mw)) {
  g <- protein_mw(p)
  cat(sprintf("%-36s got=%9.3f  ref=%9.3f  diff=%+.3f\n", p, g, ref_mw[p], g-ref_mw[p]))
}
cat("\n### pI (EMBOSS set; Biopython uses a different set, shown for context)\n")
for (p in c("MHHHHHHSSGVDLGTENLYFQSMAELKFDPQSWE","MAELKFDPQSWEAENLYFQS",
            "ACDEFGHIKLMNPQRSTVWY","MKWVTFISLLLLFSSAYS")) {
  cat(sprintf("%-36s pI(EMBOSS)=%.2f\n", p, protein_pI(p)))
}
cat("\n### vectorised GC%\n")
print(cg_percentage(c("GGGGCCCC","ATATATAT","GCATGCATGC")))
cat("\n### translate + revcomp sanity\n")
cat("translate ATGGCGTAA =", translate_codons("ATGGCGTAA"), "\n")
cat("revcomp   ATGGCG    =", reverse_complement("ATGGCG"), "\n")

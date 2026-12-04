source("R/core.R"); source("R/design.R")
vdf <- read.csv("data/Template_vectors_SGC.csv", stringsAsFactors = FALSE,
                check.names = TRUE)

# Build an in-frame test ORF (insert peptide AELKFDPQSWEMNKHGT, no internal stop)
bt <- c(A="GCG",E="GAA",L="CTG",K="AAA",F="TTT",D="GAT",P="CCG",Q="CAG",
        S="AGC",W="TGG",M="ATG",N="AAC",H="CAT",G="GGC",T="ACC",R="CGT",Y="TAT",I="ATT",V="GTG")
pep <- strsplit("MAELKFDPQSWENKHGTYVIR","")[[1]]
orf <- paste0(paste(bt[pep],collapse=""),"TAA")     # ATG...stop
cat("Test ORF (",nchar(orf),"nt):",orf,"\n")
cat("Direct translation:",translate_codons(orf),"\n\n")

seq <- toupper(orf)
# amplicon window = whole insert WITHOUT the stop (codons 1..21) -> starts with ATG
start_pos <- 1; final_pos <- (length(pep))*3   # through last coding codon
amplicon <- substr(seq, start_pos, final_pos)
pp <- design_primer_pair(seq, start_pos, final_pos)
cat("Insert starts with ATG. fwd=",pp$forward," (Tm",round(calculate_tm(pp$forward),1),
    ") rev=",pp$reverse," (Tm",round(calculate_tm(pp$reverse),1),")\n\n")

cat(sprintf("%-16s %-6s %-6s  %-45s\n","VECTOR","MW","pI","PROTEIN_WITH_TAG"))
for (i in seq_len(nrow(vdf))) {
  r <- prep_extension(vdf[i,], amplicon, pp$forward, pp$reverse)
  ok_stop <- !grepl("[*?]", r$protein_with_tag)   # we trimmed stop; '?' would be frameshift
  flag <- if (grepl("\\?", r$protein_with_tag)) " <-- '?' FRAMESHIFT" else ""
  cat(sprintf("%-16s %-6.0f %-6.2f  %s%s\n",
      vdf$Vector.Name[i], r$mw_with_tag, r$pi_with_tag, r$protein_with_tag, flag))
}
cat("\n--- no-tag proteins (tag stripped) ---\n")
for (i in seq_len(nrow(vdf))) {
  r <- prep_extension(vdf[i,], amplicon, pp$forward, pp$reverse)
  cat(sprintf("%-16s %s\n", vdf$Vector.Name[i], r$protein_without_tag))
}

source("reference/R/core.R"); source("reference/R/design.R")
to <- function(x) if (is.na(x)) "NA" else x
vdf <- read.csv("data/Template_vectors_SGC.csv", stringsAsFactors=FALSE, check.names=TRUE)
bt <- c(A="GCG",E="GAA",L="CTG",K="AAA",F="TTT",D="GAT",P="CCG",Q="CAG",S="AGC",
        W="TGG",M="ATG",N="AAC",H="CAT",G="GGC",T="ACC",R="CGT",Y="TAT",I="ATT",V="GTG")
pep <- strsplit("MAELKFDPQSWENKHGTYVIR","")[[1]]
orf <- paste0(paste(bt[pep],collapse=""),"TAA"); seq <- toupper(orf)
start_pos <- 1; final_pos <- length(pep)*3
amplicon <- substr(seq,start_pos,final_pos)
pp <- design_primer_pair(seq,start_pos,final_pos)
asm <- lapply(seq_len(nrow(vdf)), function(i){
  r <- prep_extension(vdf[i,], amplicon, pp$forward, pp$reverse)
  list(name=vdf$Vector.Name[i], prot=r$protein_with_tag, notag=r$protein_without_tag,
       mw=round(r$mw_with_tag,3), pi=r$pi_with_tag, len=r$product_length)
})
prim <- c("GCGGAACTGAAATTTGAT","ATGGCGGAACTGAAATTT","TTCCCAGCTCTGCGGATC",
          "TACTTCCAATCCATGGCGGAACTGAAA","GGGGCCCCGGGGCCCC","ATATATATATATATAT","CAGACCGCCACCGCTCAT")
prots <- c("MHHHHHHSSGVDLGTENLYFQSMAELKFDPQSWE","MAELKFDPQSWEAENLYFQS","ACDEFGHIKLMNPQRSTVWY","MKWVTFISLLLLFSSAYS")
# emit JSON by hand (no jsonlite dependency)
esc <- function(s) gsub('"','\\\\"',s)
tm_j  <- paste(sprintf('{"s":"%s","tm":%.6f}',prim,calculate_tm(prim)),collapse=",")
mw_j  <- paste(sprintf('{"p":"%s","mw":%.6f,"pi":%.2f}',prots,sapply(prots,protein_mw),sapply(prots,protein_pI)),collapse=",")
asm_j <- paste(sapply(asm,function(a) sprintf('{"name":"%s","prot":"%s","notag":"%s","mw":%.3f,"pi":%.2f,"len":%d}',
                a$name,a$prot,a$notag,a$mw,a$pi,a$len)),collapse=",")
cat(sprintf('{"fwd":"%s","rev":"%s","amplicon":"%s","tm":[%s],"mw":[%s],"asm":[%s]}',
    pp$forward,pp$reverse,amplicon,tm_j,mw_j,asm_j), file="/tmp/r_ref.json")
cat("R dump written\n")

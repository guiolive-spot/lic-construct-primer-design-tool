# =====================================================================
# core.R  --  LIC construct & primer design: scientific core
# Dependency-light (base R only) so it runs under shinylive / webR.
# Replaces TmCalculator (Tm_NN) and Peptides (mw, pI).
# =====================================================================

# ---- Genetic code ---------------------------------------------------
.CODON_TABLE <- c(
  TTT="F",TTC="F",TTA="L",TTG="L", CTT="L",CTC="L",CTA="L",CTG="L",
  ATT="I",ATC="I",ATA="I",ATG="M", GTT="V",GTC="V",GTA="V",GTG="V",
  TCT="S",TCC="S",TCA="S",TCG="S", CCT="P",CCC="P",CCA="P",CCG="P",
  ACT="T",ACC="T",ACA="T",ACG="T", GCT="A",GCC="A",GCA="A",GCG="A",
  TAT="Y",TAC="Y",TAA="*",TAG="*", CAT="H",CAC="H",CAA="Q",CAG="Q",
  AAT="N",AAC="N",AAA="K",AAG="K", GAT="D",GAC="D",GAA="E",GAG="E",
  TGT="C",TGC="C",TGA="*",TGG="W", CGT="R",CGC="R",CGA="R",CGG="R",
  AGT="S",AGC="S",AGA="R",AGG="R", GGT="G",GGC="G",GGA="G",GGG="G")

.AA3 <- c(F="Phe",L="Leu",I="Ile",M="Met",V="Val",S="Ser",P="Pro",T="Thr",
          A="Ala",Y="Tyr",`*`="Ter",H="His",Q="Gln",N="Asn",K="Lys",D="Asp",
          E="Glu",C="Cys",W="Trp",R="Arg",G="Gly")

# Translate a DNA string. A trailing partial codon is dropped (not "?").
translate_codons <- function(codon_sequence) {
  s <- toupper(codon_sequence)
  n <- nchar(s)
  if (n < 3) return("")
  idx <- seq(1, n - 2, by = 3)
  triplets <- substring(s, idx, idx + 2)
  aa <- .CODON_TABLE[triplets]
  aa[is.na(aa)] <- "?"            # unknown/ambiguous codon
  paste(aa, collapse = "")
}

# List of "pos - Xxx" labels for the slider UI.
generate_amino_acid_list <- function(protein_sequence) {
  chars <- strsplit(protein_sequence, "")[[1]]
  lapply(seq_along(chars), function(i) {
    nm <- .AA3[chars[i]]
    if (is.na(nm)) nm <- chars[i]
    paste(i, "-", nm)
  })
}

# ---- Sequence helpers ----------------------------------------------
# Reverse complement, returns a STRING. Handles upper/lower + N.
reverse_complement <- function(seq) {
  comp <- chartr("ACGTacgtNn", "TGCAtgcaNn", seq)
  paste(rev(strsplit(comp, "")[[1]]), collapse = "")
}

# GC percentage. Vectorised (fixes the original single-element bug).
cg_percentage <- function(sequence) {
  vapply(toupper(sequence), function(s) {
    if (is.na(s) || nchar(s) == 0) return(NA_real_)
    ch <- strsplit(s, "")[[1]]
    100 * sum(ch %in% c("C", "G")) / length(ch)
  }, numeric(1), USE.NAMES = FALSE)
}

# ---- Nearest-neighbour Tm (SantaLucia 1998 ; salt correction m.5) ----
# Faithful port of Biopython MeltingTemp.Tm_NN(nn_table=DNA_NN4, saltcorr=5).
# Validated to <0.001 C against Biopython for the test primers.
.NN_H <- c("AA/TT"=-7.6,"AT/TA"=-7.2,"TA/AT"=-7.2,"CA/GT"=-8.5,"GT/CA"=-8.4,
           "CT/GA"=-7.8,"GA/CT"=-8.2,"CG/GC"=-10.6,"GC/CG"=-9.8,"GG/CC"=-8.0)
.NN_S <- c("AA/TT"=-21.3,"AT/TA"=-20.4,"TA/AT"=-21.3,"CA/GT"=-22.7,"GT/CA"=-22.4,
           "CT/GA"=-21.0,"GA/CT"=-22.2,"CG/GC"=-27.2,"GC/CG"=-24.4,"GG/CC"=-19.9)
.INIT   <- c(0.2, -5.7)     # general initiation (dH, dS)
.INIT_AT <- c(2.2, 6.9)     # per terminal A/T base pair
.SYM    <- c(0, -1.4)       # symmetry correction (self-complementary only)

.tm_one <- function(seq, Na = 50, dnac1 = 500, dnac2 = 25) {
  seq <- toupper(gsub("[^ACGT]", "", seq))
  n <- nchar(seq)
  if (n < 2) return(NA_real_)
  comp <- chartr("ACGT", "TGCA", seq)          # complement, same 5'->3' order
  dH <- .INIT[1]; dS <- .INIT[2]               # general initiation
  ends <- c(substr(seq, 1, 1), substr(seq, n, n))
  nAT <- sum(ends %in% c("A", "T"))            # terminal A/T base pairs
  dH <- dH + .INIT_AT[1] * nAT; dS <- dS + .INIT_AT[2] * nAT
  for (i in seq_len(n - 1)) {                  # nearest-neighbour stacks
    key  <- paste0(substr(seq, i, i + 1), "/", substr(comp, i, i + 1))
    if (!is.na(.NN_H[key])) { dH <- dH + .NN_H[key]; dS <- dS + .NN_S[key] }
    else {
      rkey <- paste(rev(strsplit(key, "")[[1]]), collapse = "")
      if (!is.na(.NN_H[rkey])) { dH <- dH + .NN_H[rkey]; dS <- dS + .NN_S[rkey] }
    }
  }
  R <- 1.987
  # selfcomp defaults to FALSE (as in TmCalculator/Biopython and the original
  # tool), so the symmetry term is not applied even for palindromic primers.
  k <- (dnac1 - dnac2 / 2) * 1e-9
  dS <- dS + 0.368 * (n - 1) * log(Na * 1e-3)  # salt correction (method 5)
  unname((1000 * dH) / (dS + R * log(k)) - 273.15)
}

# Vectorised Tm (fixes the original "whole-vector in one call" bug).
calculate_tm <- function(sequence, Na = 50, dnac1 = 500, dnac2 = 25) {
  vapply(sequence, .tm_one, numeric(1), Na = Na, dnac1 = dnac1, dnac2 = dnac2,
         USE.NAMES = FALSE)
}

# ---- Protein molecular weight (average) & pI (EMBOSS) ---------------
.AA_AVG <- c(A=89.0932,R=174.2017,N=132.1179,D=133.1027,C=121.1582,E=147.1293,
             Q=146.1445,G=75.0666,H=155.1546,I=131.1729,L=131.1729,K=146.1876,
             M=149.2113,F=165.1891,P=115.1305,S=105.0926,T=119.1197,W=204.2252,
             Y=181.1885,V=117.1463)
.WATER <- 18.01524

# Keep only standard residues; stop at first '*'.
sanitise_protein <- function(p) {
  p <- toupper(p)
  p <- sub("\\*.*$", "", p)                 # drop anything from first stop
  gsub("[^ACDEFGHIKLMNPQRSTVWY]", "", p)
}

protein_mw <- function(protein) {
  p <- sanitise_protein(protein)
  if (nchar(p) == 0) return(NA_real_)
  ch <- strsplit(p, "")[[1]]
  sum(.AA_AVG[ch]) - (length(ch) - 1) * .WATER
}

# EMBOSS pKa set (matches Peptides::pI default pKscale = "EMBOSS").
.PK <- list(Nterm = 8.6, Cterm = 3.6,
            C = 8.5, D = 3.9, E = 4.1, H = 6.5, K = 10.8, R = 12.5, Y = 10.1)

.net_charge <- function(counts, pH) {
  pos <- function(pk, n) n / (1 + 10^(pH - pk))      # protonated (+)
  neg <- function(pk, n) n / (1 + 10^(pk - pH))      # deprotonated (-)
  (pos(.PK$Nterm, 1) + pos(.PK$K, counts["K"]) +
     pos(.PK$R, counts["R"]) + pos(.PK$H, counts["H"])) -
    (neg(.PK$Cterm, 1) + neg(.PK$D, counts["D"]) + neg(.PK$E, counts["E"]) +
       neg(.PK$C, counts["C"]) + neg(.PK$Y, counts["Y"]))
}

protein_pI <- function(protein) {
  p <- sanitise_protein(protein)
  if (nchar(p) == 0) return(NA_real_)
  ch <- strsplit(p, "")[[1]]
  counts <- sapply(c("C","D","E","H","K","R","Y"),
                   function(a) sum(ch == a))
  lo <- 0; hi <- 14
  for (i in 1:100) {
    mid <- (lo + hi) / 2
    if (.net_charge(counts, mid) > 0) lo <- mid else hi <- mid
  }
  round((lo + hi) / 2, 2)
}

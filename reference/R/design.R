# =====================================================================
# design.R  --  primer design + LIC construct assembly (base R)
# Depends on core.R (translate_codons, reverse_complement, calculate_tm,
# protein_mw, protein_pI, sanitise_protein).
# =====================================================================

# Forward primer: num_nucleotides from start_pos (5'->3').
extract_forward_primer <- function(sequence, start_pos, num_nucleotides) {
  start_pos <- max(1, start_pos)
  end_pos <- min(nchar(sequence), start_pos + num_nucleotides - 1)
  substr(sequence, start_pos, end_pos)
}

# Reverse primer: reverse complement of num_nucleotides ending at end_pos.
extract_reverse_primer <- function(sequence, end_pos, num_nucleotides) {
  end_pos <- max(1, end_pos)
  start_pos <- max(1, end_pos - num_nucleotides + 1)
  reverse_complement(substr(sequence, start_pos, end_pos))
}

# Design a matching primer pair for an amplicon window, extending each
# primer until Tm >= threshold. FIXES the original reverse-loop bug
# (it shortened the primer, lowering Tm; now both loops extend).
design_primer_pair <- function(seq, start_pos, final_pos,
                               tm_threshold = 45, min_len = 18) {
  # forward
  nf <- min_len
  fwd <- extract_forward_primer(seq, start_pos, nf)
  while (calculate_tm(fwd) <= tm_threshold && (start_pos + nf - 1) < nchar(seq)) {
    nf <- nf + 1
    fwd <- extract_forward_primer(seq, start_pos, nf)
  }
  # reverse (extend upstream from final_pos)
  nr <- min_len
  rev <- extract_reverse_primer(seq, final_pos, nr)
  while (calculate_tm(rev) <= tm_threshold && nr < final_pos) {
    nr <- nr + 1
    rev <- extract_reverse_primer(seq, final_pos, nr)
  }
  list(forward = fwd, reverse = rev)
}

# Longest suffix of `five` that is a prefix of `three` (fixed strings).
.overlap_len <- function(five, three) {
  ov <- 0L
  for (s in seq_len(min(nchar(five), nchar(three)))) {
    if (substr(three, 1, s) == substr(five, nchar(five) - s + 1, nchar(five))) ov <- s
  }
  ov
}

# Merge the primer extension with the vector arm, collapsing any overlap.
# stream = "up"   -> returns vector-5' .. (f_extension) merged
# stream = "down" -> returns (rc reverse extension) .. vector-3' merged
merge_overlaping_sequences <- function(five, three, stream) {
  pos <- regexpr(three, five, fixed = TRUE)[1]      # fixed, not regex
  if (pos > 0) {
    end <- pos + nchar(three) - 1
    seqq_five  <- substr(five, 1, end)
    seqq_three <- substr(five, 1, end)
  } else {
    ov <- .overlap_len(five, three)
    if (ov > 0) {
      three_noov <- substr(three, ov + 1, nchar(three))
    } else {
      three_noov <- three
    }
    seqq_five  <- paste0(five, three_noov)
    seqq_three <- paste0(five, three_noov)
  }
  if (stream == "up") seqq_five else seqq_three
}

# Assemble one construct for one vector row.
# `vrow` is a one-row data.frame from Template_vectors_SGC.csv (read.csv).
prep_extension <- function(vrow, amplicon, forward_primer, reverse_primer) {
  f_extension <- toupper(vrow$Forward.Primer.5..Extension)
  r_extension <- toupper(vrow$Reverse.Primer.5..Extension)
  vec5 <- toupper(vrow$Vector.5..Sequence)
  vec3 <- toupper(vrow$Vector.3..Sequence)

  # conditional ATG if the insert does not already start with a Met codon
  if (substr(forward_primer, 1, 3) != "ATG") {
    f_extension <- paste0(f_extension, toupper(vrow$Forward.Primer.5..Conditional.Extension))
  }
  # conditional stop if the insert does not already end on a stop codon
  if (!(substr(reverse_primer, 1, 3) %in% c("TTA", "TCA", "CTA"))) {
    r_extension <- paste0(r_extension, toupper(vrow$Reverse.Primer.5..Conditional.Extension))
  }

  rc_r_ext <- reverse_complement(r_extension)
  full_amplicon <- paste0(f_extension, amplicon, rc_r_ext)

  five_seq  <- merge_overlaping_sequences(vec5, f_extension, "up")
  three_seq <- merge_overlaping_sequences(rc_r_ext, vec3, "down")
  wholeCDS  <- paste0(five_seq, amplicon, three_seq)

  cds_start <- as.integer(vrow$Vector.CDS.Start.Index)
  translated <- translate_codons(substr(wholeCDS, cds_start, nchar(wholeCDS)))

  # trim at the first stop codon (if any)
  final_pos <- nchar(wholeCDS)
  star <- regexpr("*", translated, fixed = TRUE)[1]
  if (star > 0) final_pos <- star * 3 - 1
  cds <- substr(wholeCDS, cds_start, cds_start + final_pos)
  protein <- translate_codons(cds)

  ntag <- as.integer(vrow$Vector.N.Terminal.Tag.Length)
  ctag <- as.integer(vrow$Vector.C.Terminal.Tag.Length)
  # FIX L1: start at ntag+1 so the last tag residue is not kept
  protein_notag <- substr(protein, ntag + 1, nchar(protein) - ctag)

  list(
    full_f_primer = paste0(f_extension, forward_primer), extension_f = f_extension,
    full_r_primer = paste0(r_extension, reverse_primer), extension_r = r_extension,
    full_amplicon = full_amplicon, product_length = nchar(full_amplicon),
    constructCDS = cds, protein_with_tag = protein, protein_without_tag = protein_notag,
    mw_with_tag = protein_mw(protein),     mw_without_tag = protein_mw(protein_notag),
    pi_with_tag = protein_pI(protein),     pi_without_tag = protein_pI(protein_notag),
    f_tm = calculate_tm(forward_primer),   r_tm = calculate_tm(reverse_primer)
  )
}

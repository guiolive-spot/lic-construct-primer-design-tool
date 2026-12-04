# Changelog

## v2.0.0 — 2026-12-04

Complete rewrite as a **static, browser-based** tool (no server, no install),
hosted on GitHub Pages. The scientific engine was reimplemented from scratch and
**validated to give identical results** to the original R implementation and to
Biopython.

**Live app:** https://guiolive-spot.github.io/lic-construct-primer-design-tool/
**Source:** https://github.com/guiolive-spot/lic-construct-primer-design-tool
**DOI:** https://doi.org/10.5281/zenodo.24837903

### New
- Runs entirely in the browser; nothing to install.
- Pre-filled **NCBI BLAST** links (blastn for PCR products, blastp for proteins).
- **3D structure viewer** (3Dmol.js): AlphaFold by UniProt accession, RCSB by PDB
  code, or uploaded PDB/CIF.
- **Structure ↔ sequence check**: the loaded structure's per-chain Cα sequence is
  automatically compared to the protein being analysed (identity, matched residues,
  residue range).
- Self-contained **HTML report** listing the designed combinations and the distinct
  **trimmed protein-of-interest versions** (no-tag sequence, length, mass, pI, region,
  vectors). Clicking a construct **highlights only its portion** on the 3D structure.
- Oligo **order forms** filled in-browser: Thermo, Exxtend, IDT, plus a generic CSV.
- Institutional branding (UNICAMP, IB-UNICAMP, CQMED, CNPq) and grant acknowledgment.

### Fixed (relative to v1)
- Reverse-primer Tm optimisation.
- Per-primer GC% and Tm (previously taken from the first row only).
- Mass/pI no longer crash on partial codons or read-through constructs.
- No-tag protein off-by-one.
- IDT CSV no longer writes an unwanted header row.
- The residue-range slider no longer offers the template's **stop codon** as a
  cloneable residue — stop handling is per-vector (N-terminal-tag vectors add a stop;
  C-terminal-tag vectors read through into the tag), so C-terminal-tagged constructs
  are no longer truncated before their tag.
- AlphaFold models are fetched via the AlphaFold API (the file version moved v4 → v6).

### Validation
| Quantity | Method | Agreement |
|---|---|---|
| Primer Tm | Nearest-neighbour, SantaLucia 1998 (`DNA_NN4`), salt method 5 | exact (< 10⁻⁶ °C vs Biopython `Tm_NN`) |
| Molecular weight | Average residue masses | < 0.01 Da vs Biopython |
| pI | Henderson–Hasselbalch, EMBOSS pKa set | matches R `Peptides::pI` (EMBOSS) |
| Construct assembly | — | identical across all 15 vectors |

The R reference implementation and the cross-validation harness are kept under
`reference/` for transparency and reproducibility.

## v1.0.0 — 2023

Original R/Shiny application.
Zenodo: [10.5281/zenodo.8272379](https://doi.org/10.5281/zenodo.8272379)

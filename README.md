# LIC construct & primer design tool

A browser-based tool to design primers and **multi-vector ligation-independent-cloning
(LIC)** constructs for the vector collection available at **CQMED / UNICAMP** (largely
from the **SGC**). It runs entirely in your browser — no install, no server.

**▶ Live app:** https://guiolive-spot.github.io/lic-construct-primer-design-tool/
**DOI:** [10.5281/zenodo.24837903](https://doi.org/10.5281/zenodo.24837903)

This is version 2 of the tool. It supersedes the original 2023 R/Shiny release
([doi:10.5281/zenodo.8272379](https://doi.org/10.5281/zenodo.8272379)).

---

## What it does

1. Paste an **in-frame template DNA** sequence and pick a target name / plate.
2. Select the **vectors** available for your project (15 CQMED/SGC LIC vectors included).
3. For each construct variant, drag a slider to choose the **amino-acid range** to clone and
   assign one or more vectors.
4. Click **Make primers** — the tool designs the matching primers (with vector-specific LIC
   overhangs and conditional ATG / stop codons), assembles the full construct, and reports:
   - forward/reverse primers (named, with Tm and GC%),
   - PCR product and full construct coding sequence,
   - translated protein (with and without tags),
   - predicted **mass** and **pI**.

### Then
- **Download** the construct workbook (`.xlsx`), a Scarab import file, and oligo order forms
  for **Thermo**, **Exxtend** and **IDT** (filled in your browser), or a generic CSV.
- **BLAST** any PCR product (blastn) or construct protein (blastp) at NCBI with one click.
- Load a **3D structure** (upload a PDB/CIF, fetch by PDB code from RCSB, or fetch an
  **AlphaFold** model by UniProt accession) and view it with 3Dmol.js. The structure's sequence
  is **automatically checked against the protein being analysed** (per-chain % identity, matched
  residues, and the residue range it maps to).
- Generate a self-contained **HTML report** of the designed combinations, including the distinct
  **trimmed protein-of-interest versions** (no-tag sequence, length, mass, pI, region and the
  vectors producing each), the structure↔sequence check, and the 3D structure. **Click any
  construct row in the report to highlight only that construct's portion of the protein on the
  3D model** (each construct gets its own colour).

---

## Scientific validation

The Tm, molecular-weight and pI calculations were reimplemented from scratch (no external
scientific packages) and **validated against Biopython** and against the original R
implementation:

| Quantity | Method | Agreement |
|----------|--------|-----------|
| Primer Tm | Nearest-neighbour, SantaLucia 1998 (`DNA_NN4`), salt correction method 5 | exact (< 10⁻⁶ °C vs Biopython `Tm_NN`) |
| Molecular weight | Average residue masses | < 0.01 Da vs Biopython |
| pI | Henderson–Hasselbalch, EMBOSS pKa set | matches R `Peptides::pI` (EMBOSS) |
| Construct assembly | — | identical across all 15 vectors |

The R reference implementation and the cross-validation harness are kept in
[`reference/`](reference/) for transparency and reproducibility.

### Fixes over v1.0
- Reverse-primer Tm optimisation (previously shortened the primer, lowering Tm).
- GC% and whole-primer Tm are now computed **per primer** (were taken from the first row only).
- Mass/pI no longer crash on partial codons or read-through constructs.
- No-tag protein off-by-one corrected.
- IDT CSV no longer writes an unwanted header row.
- The residue-range slider no longer offers the template's **stop codon** as a cloneable residue.
  Stop handling is left to each vector — N-terminal-tag vectors add a stop; C-terminal-tag vectors
  read through into the tag — so a C-terminal-tagged construct is no longer truncated before its tag.
- AlphaFold models are fetched via the AlphaFold API (the file version moved from v4 to v6).

---

## Project layout

```
index.html            the app
css/style.css         styles
js/core.js            scientific engine (Tm, MW, pI, translation, primer design, assembly)
js/vectors.js         vector data (generated from data/Template_vectors_SGC.csv)
js/app.js             UI + wiring
vendor/               pinned third-party libs (Bootstrap/Bootswatch, SheetJS, 3Dmol.js)
templates/            Thermo & Exxtend order-form .xlsx templates
assets/logos/         institutional logos
assets/vectors/       per-vector information sheets (PDF)
data/                 vector table (CSV, source of truth)
reference/            R reference implementation + validation tests (not served)
```

## Developing

It's a static site — just open `index.html` through any local web server:

```bash
python3 -m http.server 8000      # then visit http://localhost:8000
```

To regenerate `js/vectors.js` after editing `data/Template_vectors_SGC.csv`, re-run the small
generator in the commit history, or edit the CSV and the JS in step.

To re-run the cross-validation (needs R + Node + Biopython):

```bash
Rscript reference/tests/dump.R          # writes /tmp/r_ref.json
node reference/tests/validate.mjs       # compares the JS engine to the R reference
```

---

## Acknowledgments

**Bolsista:** Guilherme Oliveira Barbosa
**Projeto:** 465651/2014-3 — Centro de Química Medicinal de Acesso Aberto (CQMED)
**Modalidade de bolsa:** DTI-A · **Vigência:** 01/03/2023 a 30/09/2023
Projeto desenvolvido no Centro de Química Medicinal (CQMED), UNICAMP, SP.
**Coordenador:** Paulo Arruda · **Orientadora:** Katlin Brauer Massirer

Funded by **CNPq**. **UNICAMP** · **Instituto de Biologia** · **CQMED**.

## Citing

Please cite this version:
Barbosa, G. O. (2026). *LIC construct & primer design tool (CQMED/SGC)*, v2.0.0. Zenodo.
[doi:10.5281/zenodo.24837903](https://doi.org/10.5281/zenodo.24837903)

See [`CITATION.cff`](CITATION.cff) for machine-readable metadata. This release supersedes the
original 2023 R/Shiny release:
Barbosa, G. O. (2023). *CQMED – LIC construct and primer design tool.* Zenodo.
[doi:10.5281/zenodo.8272379](https://doi.org/10.5281/zenodo.8272379)

## License

[MIT](LICENSE) © Guilherme O. Barbosa.

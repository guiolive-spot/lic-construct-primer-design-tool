# =====================================================================
# CQMED - LIC construct & primer design tool  (v2)
# Shinylive-compatible rebuild. Scientific core is base R (see R/core.R,
# R/design.R) so the app runs fully in the browser via webR.
#
# CQMED / Instituto de Biologia / UNICAMP.  CNPq 465651/2014-3.
# =====================================================================

library(shiny)
library(bslib)
library(DT)
library(dplyr)
library(stringr)
library(openxlsx)

source("R/core.R")
source("R/design.R")

# ---- Static data ----------------------------------------------------
VECTORS <- read.csv("data/Template_vectors_SGC.csv",
                    stringsAsFactors = FALSE, check.names = TRUE)

PLATE_POSITIONS <- as.vector(t(outer(
  LETTERS[1:8], sprintf("%02d", 1:12), paste0)))

DEMO_SEQ <- paste0(
  "ATGGCGGAACTGAAATTTGATCCGCAGAGCTGGGAAAACAAACATGGCACCTATGTGATT",
  "CGTGATGAAGGCAGCGGCAGCCTGAGCCCGGAAGATTTTATGAAACTGCTGAACGAAGCG",
  "AAACAGCTGGAAGATAAACTGAAAGCGAAAGGCTAA")

# NCBI BLAST auto-submit URL (pre-filled). program = blastn | blastp
blast_url <- function(seq, program) {
  base <- "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
  paste0(base, "?PAGE_TYPE=BlastSearch&CMD=Put&PROGRAM=", program,
         if (program == "blastn") "&MEGABLAST=on&DATABASE=nt"
         else "&DATABASE=nr",
         "&QUERY=", utils::URLencode(seq, reserved = TRUE))
}
blast_button <- function(seq, program, label) {
  if (is.na(seq) || seq == "") return("")
  sprintf('<a class="btn btn-sm btn-outline-primary" target="_blank" href="%s">%s</a>',
          blast_url(gsub("\\*", "", seq), program), label)
}

# Empty templates for the output tables -------------------------------
CONSTRUCT_COLS <- c(
  "Position","Target_Name","Vector_Name","Template_DNA_ID",
  "N_Terminal_Residue","C_Terminal_Residue","N_Terminal_Extension_DNA",
  "C_Terminal_Extension_DNA","Forward_Primer_Name","Reverse_Primer_Name",
  "PCR_Product_Name","PCR_Product_Sequence","PCR_Product_Length",
  "Construct_Name","Construct_Coding_DNA_Sequence","Construct_Protein_Sequence",
  "Construct_Protein_Sequence_no_tags","Expected_Mass","Predicted_PI",
  "Expected_Mass_no_tags","Predicted_PI_no_tags")

# =====================================================================
# UI
# =====================================================================
ui <- page_fluid(
  theme = bs_theme(version = 5, bootswatch = "journal"),
  tags$head(tags$style(HTML("
    .logo-bar img { height: 46px; margin: 4px 14px 4px 0; vertical-align: middle; }
    .logo-bar { padding: 6px 0 2px 0; }
    .app-title { font-weight: 700; }
    .seqmono { font-family: 'Courier New', monospace; font-size: 12px;
               word-break: break-all; }
    .credit-logos img { height: 60px; margin: 10px 20px 10px 0; }
  "))),

  div(class = "logo-bar",
      img(src = "logos/unicamp.svg", alt = "UNICAMP"),
      img(src = "logos/ib.png", alt = "Instituto de Biologia - UNICAMP"),
      img(src = "logos/cqmed.png", alt = "CQMED"),
      img(src = "logos/govbr.png", alt = "CNPq / gov.br",
          style = "height:40px;")
  ),
  h2(class = "app-title", "LIC construct & primer design tool"),
  p(class = "text-muted",
    "Design primers and multi-vector LIC constructs for CQMED / SGC vectors."),

  navset_tab(
    # ---- Step 1-2 -------------------------------------------------
    nav_panel(
      "1-2 · Template & vectors",
      br(),
      layout_columns(
        col_widths = c(3, 3, 3, 3),
        textInput("author", "Project author"),
        textInput("plate_id", "Plate"),
        textInput("targetName", "Target name"),
        textInput("templateId", "Template DNA ID")
      ),
      textAreaInput("templateSequence",
                    "Template DNA sequence (in frame, starting at the first codon):",
                    value = DEMO_SEQ, width = "100%", height = "110px"),
      layout_columns(
        col_widths = c(5, 4, 3),
        textAreaInput("proteinSequence",
                      "Reference protein sequence (optional, for validation):",
                      width = "100%", height = "70px"),
        textInput("notes", "Notes (optional)"),
        numericInput("num", "Number of construct variants", value = 1,
                     min = 1, max = 96, step = 1)
      ),
      uiOutput("seq_check"),
      hr(),
      h5("Select the vectors available for this project"),
      uiOutput("vector_choices")
    ),

    # ---- Step 3 ---------------------------------------------------
    nav_panel(
      "3 · Set up constructs",
      br(),
      card(
        card_header("Translated template (reading frame from nt 1)"),
        div(class = "seqmono", verbatimTextOutput("protein"))
      ),
      uiOutput("interaction_slider"),
      uiOutput("selectedValues"),
      uiOutput("vecchoices"),
      br(),
      layout_columns(
        col_widths = c(4, 4, 4),
        actionButton("makeprimer", "Make primers", class = "btn-primary", width = "100%"),
        downloadButton("downloadExcel", "Download construct file (.xlsx)"),
        downloadButton("downloadScarab", "Download Scarab file (.xlsx)")
      ),
      br(),
      div(style = "text-align:center;", h5("Download oligo order forms")),
      layout_columns(
        col_widths = c(3, 3, 3, 3),
        downloadButton("downloadThermo",
          div(img(src = "logos/thermo.png", height = "26px"))),
        downloadButton("downloadExxtend",
          div(img(src = "logos/exxtend.png", height = "26px"))),
        downloadButton("downloadCSVidt",
          div(img(src = "logos/idt.png", height = "26px"))),
        downloadButton("downloadFormCSV", "Generic CSV + instructions")
      )
    ),

    # ---- Construct design table ----------------------------------
    nav_panel("Construct design",
              br(),
              helpText("BLAST links open NCBI in a new tab with the sequence pre-loaded."),
              DTOutput("data_table_construct")),

    # ---- Primer table --------------------------------------------
    nav_panel("Primers", br(), DTOutput("data_table_primer")),

    # ---- 3D structure (built next) --------------------------------
    nav_panel("3D structure",
              br(),
              layout_columns(
                col_widths = c(4, 4, 4),
                textInput("uniprot_acc", "AlphaFold: UniProt accession", placeholder = "e.g. P0DTD1"),
                textInput("pdb_code", "PDB code", placeholder = "e.g. 6LU7"),
                fileInput("pdb_file", "Upload PDB/CIF", accept = c(".pdb", ".cif", ".ent"))
              ),
              actionButton("load_structure", "Load structure", class = "btn-primary"),
              br(), br(),
              div(id = "viewer3d", style = "width:100%; height:520px; position:relative;"),
              helpText("Powered by 3Dmol.js. Fetches from AlphaFold DB / RCSB PDB.")),

    # ---- Report (built next) --------------------------------------
    nav_panel("Report",
              br(),
              p("Generate a self-contained HTML report of the designed construct",
                "combinations, primers and (optionally) the 3D structure."),
              downloadButton("downloadReport", "Download report (.html)", class = "btn-primary")),

    # ---- Vector sheets --------------------------------------------
    nav_panel("Vector sheets",
              br(),
              tags$iframe(style = "height:800px; width:100%;", src = "Vector_CQMED.pdf")),

    # ---- About / credits -----------------------------------------
    nav_panel("About & credits", uiOutput("about_tab"))
  ),
  # 3Dmol.js (loaded from CDN; used by the 3D structure tab)
  tags$script(src = "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.0/3Dmol-min.js")
)

# =====================================================================
# SERVER
# =====================================================================
server <- function(input, output, session) {

  rv_construct <- reactiveVal(NULL)
  rv_primer <- reactiveVal(NULL)

  processed_template <- reactive({
    toupper(gsub("[^A-Za-z]", "", input$templateSequence))
  })

  protein_translation <- reactive({
    req(nchar(processed_template()) >= 3)
    translate_codons(processed_template())
  })

  aa_list <- reactive(generate_amino_acid_list(protein_translation()))
  n_aa <- reactive(length(aa_list()))

  output$protein <- renderText({
    req(protein_translation())
    protein_translation()
  })

  # reference-protein sanity check
  output$seq_check <- renderUI({
    seqp <- processed_template()
    if (nchar(seqp) == 0) return(NULL)
    msgs <- list()
    if (grepl("[^ACGT]", seqp))
      msgs <- c(msgs, "Sequence contains non-ACGT characters; they are ignored.")
    if (nchar(seqp) %% 3 != 0)
      msgs <- c(msgs, sprintf("Sequence length (%d nt) is not a multiple of 3; the last partial codon is dropped.", nchar(seqp)))
    ref <- toupper(gsub("[^A-Za-z*]", "", input$proteinSequence))
    if (nchar(ref) > 0) {
      tr <- gsub("\\*.*$", "", protein_translation())
      refc <- gsub("\\*.*$", "", ref)
      if (identical(tr, refc)) msgs <- c(msgs, "Reference protein matches the translated template.")
      else msgs <- c(msgs, "Reference protein does NOT match the translated template - check the reading frame.")
    }
    if (length(msgs) == 0) return(NULL)
    div(class = "alert alert-info py-2", HTML(paste(msgs, collapse = "<br>")))
  })

  output$vector_choices <- renderUI({
    checkboxGroupInput("selected_vectors", NULL,
                       choices = unique(VECTORS$Vector.Name),
                       inline = TRUE, width = "100%")
  })

  output$interaction_slider <- renderUI({
    req(input$num >= 1, n_aa() >= 1)
    tagList(lapply(seq_len(input$num), function(i) {
      sliderInput(paste0("slider", i),
                  paste("Construct", i, "- amino-acid range to clone:"),
                  min = 1, max = n_aa(), value = c(1, n_aa()),
                  step = 1, dragRange = TRUE, width = "95%")
    }))
  })

  output$selectedValues <- renderUI({
    req(input$num >= 1)
    txt <- lapply(seq_len(input$num), function(i) {
      r <- input[[paste0("slider", i)]]
      if (is.null(r)) return("")
      paste0("Construct ", i, ": ", aa_list()[[r[1]]], " to ", aa_list()[[r[2]]])
    })
    HTML(paste(unlist(txt), collapse = "<br>"))
  })

  output$vecchoices <- renderUI({
    req(input$num >= 1)
    tagList(lapply(seq_len(input$num), function(i) {
      checkboxGroupInput(paste0("selected_vectors_construct", i),
                         paste0("Vectors for construct ", i),
                         choices = input$selected_vectors,
                         inline = TRUE, width = "100%")
    }))
  })

  # ---- Make primers ---------------------------------------------
  observeEvent(input$makeprimer, {
    validate(need(nchar(input$targetName) > 0, "Enter a target name."),
             need(length(input$selected_vectors) > 0, "Select at least one vector."))
    seq <- processed_template()

    per_construct <- lapply(seq_len(input$num), function(i) {
      rng <- input[[paste0("slider", i)]]
      vecs <- input[[paste0("selected_vectors_construct", i)]]
      if (is.null(rng) || is.null(vecs) || length(vecs) == 0) return(NULL)
      start_pos <- (rng[1] - 1) * 3 + 1
      final_pos <- rng[2] * 3
      amplicon <- substr(seq, start_pos, final_pos)
      pp <- design_primer_pair(seq, start_pos, final_pos)

      rows <- lapply(vecs, function(vn) {
        vrow <- VECTORS[VECTORS$Vector.Name == vn, ][1, ]
        ex <- prep_extension(vrow, amplicon, pp$forward, pp$reverse)
        data.frame(
          Target_Name = input$targetName, Vector_Name = vn,
          Template_DNA_ID = input$templateId,
          N_Terminal_Residue = aa_list()[[rng[1]]],
          C_Terminal_Residue = aa_list()[[rng[2]]],
          N_Terminal_Extension_DNA = ex$extension_f,
          C_Terminal_Extension_DNA = ex$extension_r,
          Forward_Primer_Seq = ex$full_f_primer,
          Reverse_Primer_Seq = ex$full_r_primer,
          PCR_Product_Sequence = ex$full_amplicon,
          PCR_Product_Length = ex$product_length,
          Construct_Coding_DNA_Sequence = ex$constructCDS,
          Construct_Protein_Sequence = ex$protein_with_tag,
          Construct_Protein_Sequence_no_tags = ex$protein_without_tag,
          Expected_Mass = round(ex$mw_with_tag, 1),
          Predicted_PI = ex$pi_with_tag,
          Expected_Mass_no_tags = round(ex$mw_without_tag, 1),
          Predicted_PI_no_tags = ex$pi_without_tag,
          Matching_tm_f = round(ex$f_tm, 1), Matching_tm_r = round(ex$r_tm, 1),
          stringsAsFactors = FALSE)
      })
      bind_rows(rows)
    })

    cd <- bind_rows(per_construct)
    validate(need(!is.null(cd) && nrow(cd) > 0,
                  "Assign at least one vector to a construct before making primers."))
    cd <- cd[order(cd$Vector_Name), ]
    n <- nrow(cd)
    cd$Position <- PLATE_POSITIONS[seq_len(n)]
    cd$PCR_Product_Name <- paste0(input$targetName, "-", sprintf("ab%03d", seq_len(n)))
    cd$Construct_Name <- paste0(input$targetName, "-", sprintf("cb%03d", seq_len(n)))

    # ---- primer table (unique oligos) ----
    pf <- data.frame(role = "F", seq = cd$Forward_Primer_Seq,
                     tm_match = cd$Matching_tm_f, tmpl = cd$Template_DNA_ID,
                     pos = cd$N_Terminal_Residue, stringsAsFactors = FALSE)
    pr <- data.frame(role = "R", seq = cd$Reverse_Primer_Seq,
                     tm_match = cd$Matching_tm_r, tmpl = cd$Template_DNA_ID,
                     pos = cd$C_Terminal_Residue, stringsAsFactors = FALSE)
    pall <- rbind(pf, pr)
    pall <- pall[!duplicated(pall$seq), ]
    nF <- sum(pall$role == "F"); nR <- sum(pall$role == "R")
    pall$Primer_name <- c(paste0(input$targetName, "-", sprintf("fb%03d", seq_len(nF))),
                          paste0(input$targetName, "-", sprintf("rb%03d", seq_len(nR))))
    primer_df <- data.frame(
      Primer_name = pall$Primer_name, Primer_sequence = pall$seq,
      Primer_length = nchar(pall$seq),
      Template_DNA_ID = pall$tmpl, Amplification_position = pall$pos,
      Tm_whole_primer = round(calculate_tm(pall$seq), 1),
      Tm_matching_sequence = round(pall$tm_match, 1),
      GC_percent = round(cg_percentage(pall$seq), 1),
      stringsAsFactors = FALSE)

    # map sequences -> names in the construct table
    name_of <- setNames(pall$Primer_name, pall$seq)
    cd$Forward_Primer_Name <- name_of[cd$Forward_Primer_Seq]
    cd$Reverse_Primer_Name <- name_of[cd$Reverse_Primer_Seq]

    rv_construct(cd)
    rv_primer(primer_df)
    nav_select_tab <- tryCatch(nav_select("Construct design"), error = function(e) NULL)
  })

  # ---- Construct design table (with BLAST) ----------------------
  output$data_table_construct <- renderDT({
    cd <- rv_construct()
    req(cd)
    disp <- cd[, c("Position","Target_Name","Vector_Name","Forward_Primer_Name",
                   "Reverse_Primer_Name","PCR_Product_Name","PCR_Product_Length",
                   "Construct_Name","Expected_Mass","Predicted_PI",
                   "Construct_Protein_Sequence")]
    disp$BLAST_DNA <- vapply(cd$PCR_Product_Sequence,
                             blast_button, character(1), program = "blastn", label = "DNA")
    disp$BLAST_protein <- vapply(cd$Construct_Protein_Sequence,
                                 blast_button, character(1), program = "blastp", label = "Protein")
    datatable(disp, escape = FALSE, rownames = FALSE,
              options = list(pageLength = 25, scrollX = TRUE))
  })

  output$data_table_primer <- renderDT({
    req(rv_primer())
    datatable(rv_primer(), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  # ---- Downloads ------------------------------------------------
  construct_for_export <- reactive({
    cd <- rv_construct(); req(cd)
    cd[, intersect(CONSTRUCT_COLS, names(cd))]
  })

  output$downloadExcel <- downloadHandler(
    filename = function() paste(input$author, input$targetName, input$templateId,
                                Sys.Date(), "Construct_Design.xlsx", sep = "_"),
    content = function(file) {
      wb <- createWorkbook()
      addWorksheet(wb, "Template DNA")
      writeData(wb, 1, data.frame(
        Author = input$author, Target_Name = input$targetName,
        Template_DNA_ID = input$templateId,
        Template_DNA_Sequence = processed_template(),
        Reference_Protein = input$proteinSequence, Notes = input$notes))
      addWorksheet(wb, "Construct Design"); writeData(wb, 2, construct_for_export())
      addWorksheet(wb, "Primers"); writeData(wb, 3, rv_primer())
      saveWorkbook(wb, file, overwrite = TRUE)
    })

  output$downloadScarab <- downloadHandler(
    filename = function() paste(input$plate_id, input$author, Sys.Date(),
                                "Export_to_Scarab.xlsx", sep = "_"),
    content = function(file) {
      cd <- rv_construct(); req(cd); n <- nrow(cd)
      alleles <- data.frame(
        Allele_ID = cd$PCR_Product_Name, Plate = input$plate_id,
        Entry_Clone_ID = cd$Template_DNA_ID,
        Forward_Primer_ID = cd$Forward_Primer_Name,
        Reverse_Primer_ID = cd$Reverse_Primer_Name,
        DNA_Sequence = "", Protein_Sequence = "", Allele_Status = "In Progress",
        Location = "", Comments = paste("Region:", cd$N_Terminal_Residue, "to", cd$C_Terminal_Residue),
        ELN_Experiment = "", Date_Record = "", Person = "",
        Plate_Well = cd$Position, DNA_Sequence_Length = "", stringsAsFactors = FALSE)
      constructs <- data.frame(
        Construct_ID = cd$Construct_Name, Construct_Plate_ID = input$plate_id,
        Construct_Plate_Well = cd$Position, Vector_ID = cd$Vector_Name,
        Allele_ID = cd$PCR_Product_Name, Construct_Status = "",
        Construct_Protein_Sequence = "", Expected_Mass = "",
        Restriction_Enzyme_1_ID = "", Restriction_Enzyme_2_ID = "",
        Construct_Protein_Sequence_no_tag = "", Expected_Mass_no_tag = "",
        Construct_DNA_Sequence = "", Construct_Location = "",
        Construct_ELN_Reference = "",
        Construct_Comments = paste("Region:", cd$N_Terminal_Residue, "to", cd$C_Terminal_Residue),
        stringsAsFactors = FALSE)
      wb <- createWorkbook()
      addWorksheet(wb, "Alleles"); writeData(wb, "Alleles", alleles)
      addWorksheet(wb, "Constructs"); writeData(wb, "Constructs", constructs)
      saveWorkbook(wb, file, overwrite = TRUE)
    })

  fill_order_form <- function(file, template, sheet, start_row, start_col) {
    wb <- loadWorkbook(template)
    df <- data.frame(researcher = input$author,
                     name = rv_primer()$Primer_name,
                     sequence = rv_primer()$Primer_sequence,
                     stringsAsFactors = FALSE)
    writeData(wb, sheet = sheet, x = df, startCol = start_col,
              startRow = start_row, colNames = FALSE)
    saveWorkbook(wb, file, overwrite = TRUE)
  }

  output$downloadThermo <- downloadHandler(
    filename = function() paste(input$author, input$targetName, Sys.Date(),
                                "Thermo_oligo_form.xlsx", sep = "_"),
    content = function(file) { req(rv_primer())
      fill_order_form(file, "templates/thermo_form.xlsx", "Formulário", 29, 1) })

  output$downloadExxtend <- downloadHandler(
    filename = function() paste(input$author, input$targetName, Sys.Date(),
                                "Exxtend_oligo_form.xlsx", sep = "_"),
    content = function(file) { req(rv_primer())
      fill_order_form(file, "templates/exxtend_form.xlsx", "Pedido e Cotação", 13, 3) })

  # IDT bulk-entry CSV: no header row (fixes the write.csv col.names bug)
  output$downloadCSVidt <- downloadHandler(
    filename = function() paste0(input$author, "_", input$targetName, "_IDT_Primers.csv"),
    content = function(file) { req(rv_primer())
      idt <- data.frame(rv_primer()$Primer_name, rv_primer()$Primer_sequence,
                        "25nm", "STD")
      write.table(idt, file, sep = ",", row.names = FALSE, col.names = FALSE, quote = FALSE)
    })

  output$downloadFormCSV <- downloadHandler(
    filename = function() paste0(input$targetName, "_primers_for_ordering.csv"),
    content = function(file) { req(rv_primer())
      hdr <- c("# Oligo order sheet - paste the rows below into your supplier's form.",
               "# Thermo form: paste Name+Sequence from row 29.  Exxtend: from row 13, column C.",
               "# IDT: use the dedicated IDT CSV button (no header, 25nm/STD).")
      writeLines(hdr, file)
      suppressWarnings(write.table(rv_primer(), file, sep = ",", row.names = FALSE,
                                   append = TRUE, quote = FALSE))
    })

  # ---- Report (basic; 3D embedding added next build) ------------
  output$downloadReport <- downloadHandler(
    filename = function() paste0(input$targetName, "_LIC_report_", Sys.Date(), ".html"),
    content = function(file) {
      cd <- rv_construct(); req(cd)
      rows <- apply(cd, 1, function(r) paste0(
        "<tr><td>", r["Construct_Name"], "</td><td>", r["Vector_Name"],
        "</td><td>", r["N_Terminal_Residue"], " – ", r["C_Terminal_Residue"],
        "</td><td>", r["Expected_Mass"], "</td><td class='seq'>",
        r["Construct_Protein_Sequence"], "</td></tr>"))
      html <- paste0(
        "<!doctype html><html><head><meta charset='utf-8'><title>LIC report</title>",
        "<style>body{font-family:sans-serif;margin:2rem;}table{border-collapse:collapse;width:100%;}",
        "td,th{border:1px solid #ccc;padding:4px 8px;font-size:12px;}",
        ".seq{font-family:monospace;word-break:break-all;max-width:420px;}</style></head><body>",
        "<h1>LIC construct report - ", htmltools::htmlEscape(input$targetName), "</h1>",
        "<p>Author: ", htmltools::htmlEscape(input$author), " · Date: ", Sys.Date(),
        " · Constructs: ", nrow(cd), "</p>",
        "<table><thead><tr><th>Construct</th><th>Vector</th><th>Region</th>",
        "<th>Mass (Da)</th><th>Protein (with tag)</th></tr></thead><tbody>",
        paste(rows, collapse = ""), "</tbody></table></body></html>")
      writeLines(html, file)
    })

  # ---- About tab ------------------------------------------------
  output$about_tab <- renderUI({
    tagList(
      br(),
      div(class = "credit-logos",
          img(src = "logos/unicamp.svg", alt = "UNICAMP"),
          img(src = "logos/ib.png", alt = "IB-UNICAMP"),
          img(src = "logos/cqmed.png", alt = "CQMED"),
          img(src = "logos/govbr.png", alt = "gov.br / CNPq", style = "height:48px;")),
      h4("About"),
      p("This tool designs primers and multi-vector constructs for ligation-independent",
        "cloning (LIC) using the vector collection available at CQMED/UNICAMP (largely SGC)."),
      h4("What's new (v2)"),
      tags$ul(
        tags$li("Runs fully in the browser (shinylive / webR) - hosted on GitHub Pages."),
        tags$li("Tm, molecular weight and pI reimplemented in base R, validated against Biopython (Tm exact, MW < 0.01 Da)."),
        tags$li("Fixed: reverse-primer Tm optimisation, per-primer GC% and Tm, mass/pI on partial codons, no-tag off-by-one, IDT CSV header."),
        tags$li("New: NCBI BLAST links, 3D structure viewer (AlphaFold/PDB/upload), HTML report, reference-protein check.")),
      h4("Acknowledgments"),
      p(tags$b("Bolsista: "), "Guilherme Oliveira Barbosa"),
      p(tags$b("Projeto: "), "465651/2014-3 — Centro de Química Medicinal de Acesso Aberto (CQMED)"),
      p(tags$b("Modalidade: "), "DTI-A · ", tags$b("Vigência: "), "01/03/2023 a 30/09/2023"),
      p("Projeto desenvolvido no Centro de Química Medicinal (CQMED), UNICAMP, SP."),
      p(tags$b("Coordenador: "), "Paulo Arruda · ", tags$b("Orientadora: "), "Katlin Brauer Massirer"),
      p("Funded by CNPq. UNICAMP · Instituto de Biologia · CQMED."),
      hr(),
      p(class = "text-muted",
        "Original tool: Barbosa, G.O. (2023), Zenodo, doi:10.5281/zenodo.8272379."),
      br()
    )
  })

  # ---- 3D structure (client-side 3Dmol via custom message) ------
  observeEvent(input$load_structure, {
    session$sendCustomMessage("load3d", list(
      uniprot = input$uniprot_acc, pdb = input$pdb_code,
      file = if (!is.null(input$pdb_file)) {
        paste(readLines(input$pdb_file$datapath, warn = FALSE), collapse = "\n")
      } else ""
    ))
  })
}

shinyApp(ui, server)

// =====================================================================
// app.js -- UI + wiring for the LIC construct & primer design tool.
// Uses the validated engine in core.js and the vector data in vectors.js.
// Third-party globals: XLSX (SheetJS), $3Dmol (3Dmol.js).
// =====================================================================
import * as E from "./core.js";
import { VECTORS } from "./vectors.js";

const $ = id => document.getElementById(id);
const esc = s => String(s ?? "").replace(/[&<>"]/g, c => ({ "&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;" }[c]));

const DEMO_SEQ =
  "ATGGCGGAACTGAAATTTGATCCGCAGAGCTGGGAAAACAAACATGGCACCTATGTGATT" +
  "CGTGATGAAGGCAGCGGCAGCCTGAGCCCGGAAGATTTTATGAAACTGCTGAACGAAGCG" +
  "AAACAGCTGGAAGATAAACTGAAAGCGAAAGGCTAA";

const PLATE = [];
for (const r of "ABCDEFGH") for (let c = 1; c <= 12; c++) PLATE.push(r + String(c).padStart(2, "0"));

const state = { constructs: [], primers: [], structure: null };

// ---------- tabs ----------
function showTab(name) {
  document.querySelectorAll(".tabpane").forEach(p => p.classList.remove("active"));
  document.querySelectorAll("#tabs .nav-link").forEach(b => b.classList.remove("active"));
  $("tab-" + name).classList.add("active");
  document.querySelector(`#tabs .nav-link[data-tab="${name}"]`).classList.add("active");
}
document.querySelectorAll("#tabs .nav-link").forEach(b =>
  b.addEventListener("click", () => showTab(b.dataset.tab)));

// ---------- sequence helpers ----------
const cleanSeq = () => $("templateSequence").value.toUpperCase().replace(/[^A-Za-z]/g, "");
const translation = () => E.translate(cleanSeq());

function refreshProtein() {
  const prot = translation();
  $("proteinOut").textContent = prot || "(enter a DNA sequence)";
  renderSeqCheck();
  renderSliders();
}

function renderSeqCheck() {
  const seq = cleanSeq(), msgs = [];
  if (!seq.length) { $("seqCheck").innerHTML = ""; return; }
  if (/[^ACGT]/.test(seq)) msgs.push("Sequence contains non-ACGT characters; they are ignored.");
  if (seq.length % 3 !== 0) msgs.push(`Sequence length (${seq.length} nt) is not a multiple of 3; the last partial codon is dropped.`);
  if (/\*/.test(translation())) msgs.push("The template contains a stop codon; only residues up to the first stop are offered for cloning. Each vector then adds a stop (N-terminal-tag vectors) or reads through into its C-terminal tag, as appropriate.");
  const ref = $("proteinSequence").value.toUpperCase().replace(/[^A-Z*]/g, "");
  if (ref.length) {
    const tr = translation().replace(/\*.*$/, ""), rc = ref.replace(/\*.*$/, "");
    msgs.push(tr === rc
      ? "✓ Reference protein matches the translated template."
      : "⚠ Reference protein does NOT match the translated template — check the reading frame.");
  }
  $("seqCheck").innerHTML = msgs.length
    ? `<div class="alert alert-info py-2 mb-0">${msgs.map(esc).join("<br>")}</div>` : "";
}

// ---------- vector selection ----------
function renderVectorChoices() {
  $("vectorChoices").innerHTML = VECTORS.map(v =>
    `<div class="form-check"><input class="form-check-input vec-main" type="checkbox" value="${esc(v.name)}" id="vm_${esc(v.name)}">
     <label class="form-check-label" for="vm_${esc(v.name)}">${esc(v.name)}</label></div>`).join("");
  document.querySelectorAll(".vec-main").forEach(c => c.addEventListener("change", renderVecChoices));
}
const selectedVectors = () => [...document.querySelectorAll(".vec-main:checked")].map(c => c.value);

// ---------- per-construct sliders + vector choice ----------
// Number of real amino acids to offer in the range sliders: the protein of interest up to
// (but not including) the first stop codon. The stop is never a residue you clone — whether a
// stop is placed is decided per vector (N-terminal-tag vectors add one via revCond; C-terminal-tag
// vectors omit it so the ORF reads through into the tag). Letting the slider reach the template's
// own stop would truncate C-terminal-tagged constructs before their tag.
function proteinAAcount() {
  const t = translation().replace(/\*.*$/, "");
  return t.length || 1;
}
function renderSliders() {
  const n = Math.max(1, parseInt($("num").value, 10) || 1);
  const naa = proteinAAcount();
  let html = "";
  for (let i = 1; i <= n; i++) {
    html += `<div class="card slider-row"><div class="card-body py-2">
      <b>Construct ${i}</b> — amino-acid range to clone:
      <div class="row g-2 align-items-center mt-1">
        <div class="col-auto">from</div>
        <div class="col"><input type="range" class="form-range sl-start" data-i="${i}" min="1" max="${naa}" value="1"></div>
        <div class="col-auto">to</div>
        <div class="col"><input type="range" class="form-range sl-end" data-i="${i}" min="1" max="${naa}" value="${naa}"></div>
        <div class="col-auto"><output id="slout${i}" class="small"></output></div>
      </div></div></div>`;
  }
  $("sliders").innerHTML = html;
  document.querySelectorAll(".sl-start,.sl-end").forEach(s => s.addEventListener("input", () => updateSliderLabel(s.dataset.i)));
  for (let i = 1; i <= n; i++) updateSliderLabel(i);
  renderVecChoices();
}
function sliderRange(i) {
  let s = +document.querySelector(`.sl-start[data-i="${i}"]`).value;
  let e = +document.querySelector(`.sl-end[data-i="${i}"]`).value;
  if (s > e) [s, e] = [e, s];
  return [s, e];
}
function updateSliderLabel(i) {
  const [s, e] = sliderRange(i);
  const list = E.aminoAcidList(translation());
  $("slout" + i).textContent = `${list[s - 1] || s} → ${list[e - 1] || e}`;
}
function renderVecChoices() {
  const n = Math.max(1, parseInt($("num").value, 10) || 1);
  const vecs = selectedVectors();
  let html = "";
  for (let i = 1; i <= n; i++) {
    const boxes = vecs.map(v =>
      `<div class="form-check form-check-inline"><input class="form-check-input vc" type="checkbox" data-i="${i}" value="${esc(v)}" id="vc_${i}_${esc(v)}">
       <label class="form-check-label" for="vc_${i}_${esc(v)}">${esc(v)}</label></div>`).join("");
    html += `<div class="mb-2"><div class="small text-muted">Vectors for construct ${i}</div>${boxes || "<i class='text-muted'>select vectors above first</i>"}</div>`;
  }
  $("vecChoices").innerHTML = html;
}
const vectorsForConstruct = i => [...document.querySelectorAll(`.vc[data-i="${i}"]:checked`)].map(c => c.value);

// ---------- make primers ----------
function makePrimers() {
  const target = $("targetName").value.trim();
  if (!target) { alert("Enter a target name (Step 1)."); return; }
  if (selectedVectors().length === 0) { alert("Select at least one vector (Step 2)."); return; }
  const seq = cleanSeq();
  const n = Math.max(1, parseInt($("num").value, 10) || 1);
  const list = E.aminoAcidList(E.translate(seq));
  let rows = [];
  for (let i = 1; i <= n; i++) {
    const vecs = vectorsForConstruct(i);
    if (!vecs.length) continue;
    const [s, e] = sliderRange(i);
    const startPos = (s - 1) * 3 + 1, finalPos = e * 3;
    const amplicon = seq.slice(startPos - 1, finalPos);
    const pp = E.designPrimerPair(seq, startPos, finalPos);
    for (const vn of vecs) {
      const v = VECTORS.find(x => x.name === vn);
      const ex = E.prepExtension(v, amplicon, pp.forward, pp.reverse);
      rows.push({
        Target_Name: target, Vector_Name: vn, Template_DNA_ID: $("templateId").value,
        aaStart: s, aaEnd: e,
        N_Terminal_Residue: list[s - 1], C_Terminal_Residue: list[e - 1],
        N_Terminal_Extension_DNA: ex.extensionF, C_Terminal_Extension_DNA: ex.extensionR,
        Forward_Primer_Seq: ex.fullFPrimer, Reverse_Primer_Seq: ex.fullRPrimer,
        PCR_Product_Sequence: ex.fullAmplicon, PCR_Product_Length: ex.productLength,
        Construct_Coding_DNA_Sequence: ex.constructCDS,
        Construct_Protein_Sequence: ex.proteinWithTag,
        Construct_Protein_Sequence_no_tags: ex.proteinWithoutTag,
        Expected_Mass: round1(ex.mwWithTag), Predicted_PI: ex.piWithTag,
        Expected_Mass_no_tags: round1(ex.mwWithoutTag), Predicted_PI_no_tags: ex.piWithoutTag,
        Matching_tm_f: round1(ex.fTm), Matching_tm_r: round1(ex.rTm)
      });
    }
  }
  if (!rows.length) { alert("Assign at least one vector to a construct (Step 3)."); return; }
  rows.sort((a, b) => a.Vector_Name.localeCompare(b.Vector_Name));
  rows.forEach((r, k) => {
    r.Position = PLATE[k];
    r.PCR_Product_Name = `${target}-ab${String(k + 1).padStart(3, "0")}`;
    r.Construct_Name = `${target}-cb${String(k + 1).padStart(3, "0")}`;
  });

  // unique primers (F block then R block)
  const seen = new Set(), pall = [];
  for (const r of rows) if (!seen.has(r.Forward_Primer_Seq)) { seen.add(r.Forward_Primer_Seq); pall.push({ role: "F", seq: r.Forward_Primer_Seq, tm: r.Matching_tm_f, tmpl: r.Template_DNA_ID, pos: r.N_Terminal_Residue }); }
  for (const r of rows) if (!seen.has(r.Reverse_Primer_Seq)) { seen.add(r.Reverse_Primer_Seq); pall.push({ role: "R", seq: r.Reverse_Primer_Seq, tm: r.Matching_tm_r, tmpl: r.Template_DNA_ID, pos: r.C_Terminal_Residue }); }
  let fi = 0, ri = 0;
  const nameOf = {};
  const primers = pall.map(p => {
    const nm = p.role === "F" ? `${target}-fb${String(++fi).padStart(3, "0")}` : `${target}-rb${String(++ri).padStart(3, "0")}`;
    nameOf[p.seq] = nm;
    return { Primer_name: nm, Primer_sequence: p.seq, Primer_length: p.seq.length,
             Template_DNA_ID: p.tmpl, Amplification_position: p.pos,
             Tm_whole_primer: round1(E.tm(p.seq)), Tm_matching_sequence: round1(p.tm),
             GC_percent: round1(E.gcPercent(p.seq)) };
  });
  rows.forEach(r => { r.Forward_Primer_Name = nameOf[r.Forward_Primer_Seq]; r.Reverse_Primer_Name = nameOf[r.Reverse_Primer_Seq]; });

  state.constructs = rows; state.primers = primers;
  renderConstructTable(); renderPrimerTable();
  showTab("constructs");
}
const round1 = x => (x == null || isNaN(x)) ? "" : Math.round(x * 10) / 10;

// ---------- tables ----------
function blastUrl(seq, program) {
  const q = encodeURIComponent((seq || "").replace(/\*/g, ""));
  const db = program === "blastn" ? "&MEGABLAST=on&DATABASE=nt" : "&DATABASE=nr";
  return `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch&CMD=Put&PROGRAM=${program}${db}&QUERY=${q}`;
}
function blastLink(seq, program, label) {
  if (!seq) return "";
  return `<a class="btn btn-sm btn-outline-primary py-0" target="_blank" rel="noopener" href="${blastUrl(seq, program)}">${label}</a>`;
}
function renderConstructTable() {
  const cols = ["Position","Vector_Name","Forward_Primer_Name","Reverse_Primer_Name",
    "PCR_Product_Name","PCR_Product_Length","Construct_Name","Expected_Mass","Predicted_PI"];
  const head = cols.concat(["Protein (with tag)", "BLAST"]).map(c => `<th>${esc(c)}</th>`).join("");
  const body = state.constructs.map(r => {
    const tds = cols.map(c => `<td>${esc(r[c])}</td>`).join("");
    const blast = blastLink(r.PCR_Product_Sequence, "blastn", "DNA") + " " +
                  blastLink(r.Construct_Protein_Sequence, "blastp", "Prot");
    return `<tr>${tds}<td class="seq">${esc(r.Construct_Protein_Sequence)}</td><td>${blast}</td></tr>`;
  }).join("");
  $("constructTable").innerHTML = `<table class="data"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}
function renderPrimerTable() {
  const cols = Object.keys(state.primers[0] || {});
  const head = cols.map(c => `<th>${esc(c)}</th>`).join("");
  const body = state.primers.map(p => `<tr>${cols.map(c => `<td${c === "Primer_sequence" ? ' class="seq"' : ""}>${esc(p[c])}</td>`).join("")}</tr>`).join("");
  $("primerTable").innerHTML = `<table class="data"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}

// ---------- downloads ----------
const today = () => new Date().toISOString().slice(0, 10);
function needData() { if (!state.constructs.length) { alert("Click “Make primers” first."); return false; } return true; }

function dlConstruct() {
  if (!needData()) return;
  const wb = XLSX.utils.book_new();
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet([{
    Author: $("author").value, Target_Name: $("targetName").value, Template_DNA_ID: $("templateId").value,
    Template_DNA_Sequence: cleanSeq(), Reference_Protein: $("proteinSequence").value, Notes: $("notes").value
  }]), "Template DNA");
  const cCols = ["Position","Target_Name","Vector_Name","Template_DNA_ID","N_Terminal_Residue","C_Terminal_Residue",
    "N_Terminal_Extension_DNA","C_Terminal_Extension_DNA","Forward_Primer_Name","Reverse_Primer_Name","PCR_Product_Name",
    "PCR_Product_Sequence","PCR_Product_Length","Construct_Name","Construct_Coding_DNA_Sequence","Construct_Protein_Sequence",
    "Construct_Protein_Sequence_no_tags","Expected_Mass","Predicted_PI","Expected_Mass_no_tags","Predicted_PI_no_tags"];
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(state.constructs.map(r => pick(r, cCols))), "Construct Design");
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(state.primers), "Primers");
  XLSX.writeFile(wb, `${$("author").value}_${$("targetName").value}_${today()}_Construct_Design.xlsx`);
}
const pick = (o, ks) => Object.fromEntries(ks.map(k => [k, o[k]]));

function dlScarab() {
  if (!needData()) return;
  const plate = $("plate_id").value, cd = state.constructs;
  const alleles = cd.map(r => ({
    Allele_ID: r.PCR_Product_Name, Plate: plate, Entry_Clone_ID: r.Template_DNA_ID,
    Forward_Primer_ID: r.Forward_Primer_Name, Reverse_Primer_ID: r.Reverse_Primer_Name,
    DNA_Sequence: "", Protein_Sequence: "", Allele_Status: "In Progress", Location: "",
    Comments: `Region: ${r.N_Terminal_Residue} to ${r.C_Terminal_Residue}`,
    ELN_Experiment: "", Date_Record: "", Person: "", Plate_Well: r.Position, DNA_Sequence_Length: ""
  }));
  const constructs = cd.map(r => ({
    Construct_ID: r.Construct_Name, Construct_Plate_ID: plate, Construct_Plate_Well: r.Position,
    Vector_ID: r.Vector_Name, Allele_ID: r.PCR_Product_Name, Construct_Status: "",
    Construct_Protein_Sequence: "", Expected_Mass: "", Restriction_Enzyme_1_ID: "", Restriction_Enzyme_2_ID: "",
    Construct_Protein_Sequence_no_tag: "", Expected_Mass_no_tag: "", Construct_DNA_Sequence: "",
    Construct_Location: "", Construct_ELN_Reference: "",
    Construct_Comments: `Region: ${r.N_Terminal_Residue} to ${r.C_Terminal_Residue}`
  }));
  const wb = XLSX.utils.book_new();
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(alleles), "Alleles");
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(constructs), "Constructs");
  XLSX.writeFile(wb, `${plate}_${$("author").value}_${today()}_Export_to_Scarab.xlsx`);
}

function setCell(ws, row, col, val) { // 1-based
  const addr = XLSX.utils.encode_cell({ r: row - 1, c: col - 1 });
  ws[addr] = { t: "s", v: String(val) };
  const range = XLSX.utils.decode_range(ws["!ref"] || "A1");
  range.e.r = Math.max(range.e.r, row - 1); range.e.c = Math.max(range.e.c, col - 1);
  ws["!ref"] = XLSX.utils.encode_range(range);
}
async function fillOrderForm(path, sheet, startRow, startCol, filename) {
  if (!needData()) return;
  try {
    const buf = await (await fetch(path)).arrayBuffer();
    const wb = XLSX.read(buf, { type: "array", cellStyles: true });
    const ws = wb.Sheets[sheet];
    if (!ws) throw new Error(`sheet "${sheet}" not found`);
    state.primers.forEach((p, i) => {
      const row = startRow + i;
      setCell(ws, row, startCol, $("author").value);
      setCell(ws, row, startCol + 1, p.Primer_name);
      setCell(ws, row, startCol + 2, p.Primer_sequence);
    });
    XLSX.writeFile(wb, filename);
  } catch (e) { alert("Could not fill order form: " + e.message + "\nUse the generic CSV instead."); }
}

function dlIdt() {
  if (!needData()) return;
  const rows = state.primers.map(p => [p.Primer_name, p.Primer_sequence, "25nm", "STD"]);
  downloadText(rows.map(r => r.join(",")).join("\n"), `${$("author").value}_${$("targetName").value}_IDT_Primers.csv`);
}
function dlCsv() {
  if (!needData()) return;
  const hdr = [
    "# Oligo order sheet — paste the rows below into your supplier's form.",
    "# Thermo form: paste Name + Sequence starting at row 29 (columns A–C: researcher, name, sequence).",
    "# Exxtend form: paste starting at row 13, column C (researcher, name, sequence).",
    "# IDT: use the dedicated IDT CSV button (no header; scale 25nm, purification STD).", ""
  ].join("\n");
  const cols = Object.keys(state.primers[0]);
  const csv = [cols.join(","), ...state.primers.map(p => cols.map(c => p[c]).join(","))].join("\n");
  downloadText(hdr + csv, `${$("targetName").value}_primers_for_ordering.csv`);
}
function downloadText(text, filename) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type: "text/plain" }));
  a.download = filename; a.click(); URL.revokeObjectURL(a.href);
}

// ---------- 3D structure ----------
const THREE2ONE = { ALA:"A",ARG:"R",ASN:"N",ASP:"D",CYS:"C",GLN:"Q",GLU:"E",GLY:"G",HIS:"H",
  ILE:"I",LEU:"L",LYS:"K",MET:"M",PHE:"F",PRO:"P",SER:"S",THR:"T",TRP:"W",TYR:"Y",VAL:"V",
  MSE:"M",SEC:"U",PYL:"O" };

// Extract one-letter sequences (one per chain) from a parsed 3Dmol model, using Cα atoms.
function chainSeqsFromModel(model) {
  let cas = [];
  try { cas = model.selectedAtoms({ atom: "CA" }); } catch (e) { cas = []; }
  const byChain = {};
  for (const a of cas) {
    const aa = THREE2ONE[String(a.resn || "").toUpperCase().trim()];
    if (!aa) continue;                       // skip waters, ligands, ions (e.g. resn CA = calcium)
    const ch = a.chain || "?";
    byChain[ch] = byChain[ch] || {};
    if (!(a.resi in byChain[ch])) byChain[ch][a.resi] = aa;   // dedup alternate locations
  }
  const out = {};
  for (const ch in byChain) {
    const resis = Object.keys(byChain[ch]).map(Number).sort((x, y) => x - y);
    if (resis.length) out[ch] = { seq: resis.map(r => byChain[ch][r]).join(""),
      first: resis[0], last: resis[resis.length - 1], n: resis.length, resis };
  }
  return out;
}

// The protein the user is analysing: reference protein if given, else the translated template.
function analysedProtein() {
  const ref = $("proteinSequence").value.toUpperCase().replace(/[^A-Z]/g, "").replace(/\*.*$/, "");
  if (ref.length) return { seq: ref, src: "reference protein" };
  return { seq: translation().toUpperCase().replace(/\*.*$/, ""), src: "translated template" };
}

// Approximate, ungapped best-offset identity of a fragment against a full sequence.
function bestAlign(frag, full) {
  if (!frag.length || !full.length) return { identity: 0, matches: 0, len: 0, offset: 0, exact: false };
  const exact = full.indexOf(frag);
  if (exact >= 0) return { identity: 1, matches: frag.length, len: frag.length, offset: exact, exact: true };
  let best = { identity: 0, matches: 0, len: 0, offset: 0, exact: false };
  for (let off = -(frag.length - 1); off <= full.length - 1; off++) {
    let m = 0, len = 0;
    for (let i = 0; i < frag.length; i++) {
      const j = off + i;
      if (j < 0 || j >= full.length) continue;
      len++; if (frag[i] === full[j]) m++;
    }
    if (len && m > best.matches) best = { identity: m / len, matches: m, len, offset: off, exact: false };
  }
  return best;
}

function checkStructureVsSequence(model) {
  const chains = chainSeqsFromModel(model);
  const tgt = analysedProtein();
  const names = Object.keys(chains);
  if (!names.length) return { verdict: "none", target: tgt, chains: [],
    note: "No protein chain (Cα atoms) found in the structure — nothing to compare." };
  if (!tgt.seq.length) return { verdict: "noseq", target: tgt,
    chains: names.map(ch => ({ chain: ch, ...chains[ch], identity: 0 })),
    note: "No analysed protein yet — enter a template DNA sequence or a reference protein to enable the check." };
  const results = names.map(ch => {
    const c = chains[ch], a = bestAlign(c.seq, tgt.seq);
    return { chain: ch, seq: c.seq, n: c.n, identity: a.identity, matches: a.matches,
      len: a.len, exact: a.exact, covStart: a.offset + 1, covEnd: a.offset + c.n,
      offset: a.offset, resis: c.resis };
  }).sort((a, b) => b.identity - a.identity || b.n - a.n);
  const top = results[0];
  const verdict = top.identity >= 0.98 ? "match" : top.identity >= 0.70 ? "partial" : "mismatch";
  return { verdict, target: tgt, chains: results, top };
}

function renderStructCheck(check) {
  const el = $("structCheck");
  if (!check) { el.innerHTML = ""; return; }
  if (check.verdict === "none")  { el.innerHTML = `<div class="alert alert-warning py-2 mb-0">${esc(check.note)}</div>`; return; }
  if (check.verdict === "noseq") { el.innerHTML = `<div class="alert alert-secondary py-2 mb-0">${esc(check.note)}</div>`; return; }
  const tgt = check.target;
  const badge = { match:  ["alert-success", "✓ Structure matches the analysed protein"],
                  partial:["alert-warning", "⚠ Partial match — some residues differ or are unresolved"],
                  mismatch:["alert-danger", "✗ Structure does NOT match the analysed protein"] }[check.verdict];
  const rows = check.chains.map(c => `<tr>
    <td>${esc(c.chain)}</td><td>${c.n}</td><td>${(c.identity * 100).toFixed(1)}%</td>
    <td>${c.matches}/${c.len}</td><td>${c.exact ? "exact" : "approx."}</td>
    <td>${c.covStart}–${c.covEnd}</td></tr>`).join("");
  el.innerHTML = `<div class="alert ${badge[0]} py-2 mb-2"><b>${esc(badge[1])}</b>
      &nbsp;— best chain ${esc(check.top.chain)}: <b>${(check.top.identity * 100).toFixed(1)}%</b>
      identity vs the ${esc(tgt.src)} (${tgt.seq.length} aa).</div>
    <table class="data"><thead><tr><th>Chain</th><th>Residues</th><th>Identity</th>
      <th>Matched</th><th>Type</th><th>Maps to analysed aa</th></tr></thead><tbody>${rows}</tbody></table>
    <p class="text-muted small mb-0">Approximate, ungapped comparison of each chain's Cα sequence against the
      ${esc(tgt.src)}. An AlphaFold model of the same protein reads ~100%; experimental PDBs can be lower where
      loops are unresolved, tags are present, or the construct differs.</p>`;
}

let viewer = null;
function ensureViewer() {
  if (!viewer) viewer = $3Dmol.createViewer($("viewer3d"), { backgroundColor: "white" });
  return viewer;
}
async function loadStructure() {
  const v = ensureViewer(); v.removeAllModels();
  const up = $("uniprot").value.trim(), pc = $("pdbCode").value.trim(), f = $("pdbFile").files[0];
  $("structMsg").textContent = "Loading…"; renderStructCheck(null);
  try {
    let data, format = "pdb", label;
    if (f) { data = await f.text(); format = f.name.toLowerCase().endsWith(".cif") ? "cif" : "pdb"; label = f.name; }
    else if (pc) { const r = await fetch(`https://files.rcsb.org/download/${pc.toUpperCase()}.pdb`); if (!r.ok) throw new Error(`PDB ${pc} not found`); data = await r.text(); label = "PDB " + pc.toUpperCase(); }
    else if (up) {
      const acc = up.toUpperCase();
      // Ask the AlphaFold API for the current model URL (the file version changes over time,
      // e.g. v4 -> v6; the API is CORS-enabled and always points at the latest file).
      const api = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${encodeURIComponent(acc)}`);
      if (!api.ok) throw new Error(`AlphaFold has no entry for ${acc} (check the UniProt accession)`);
      const meta = await api.json();
      const entry = Array.isArray(meta) ? meta[0] : null;
      const url = entry && (entry.pdbUrl || entry.cifUrl);
      if (!url) throw new Error(`No AlphaFold model available for ${acc}`);
      const r = await fetch(url);
      if (!r.ok) throw new Error(`Could not download the AlphaFold model for ${acc}`);
      data = await r.text();
      format = url.toLowerCase().endsWith(".cif") ? "cif" : "pdb";
      const ver = (url.match(/model_v(\d+)/) || [])[1];
      label = "AlphaFold " + acc + (ver ? " (v" + ver + ")" : "");
    }
    else { $("structMsg").textContent = "Enter a UniProt accession, a PDB code, or upload a file."; return; }
    const model = v.addModel(data, format);
    v.setStyle({}, { cartoon: { color: "spectrum" } });
    v.zoomTo(); v.render();
    const check = checkStructureVsSequence(model);
    state.structure = { data, format, label, check };
    $("structMsg").textContent = "Loaded: " + label;
    renderStructCheck(check);
  } catch (e) { $("structMsg").textContent = "Could not load structure: " + e.message; renderStructCheck(null); }
}

// ---------- report ----------
function dlReport() {
  if (!needData()) return;

  // --- distinct trimmed protein-of-interest versions (grouped by the no-tag sequence) ---
  const trim = new Map();
  for (const r of state.constructs) {
    const key = (r.Construct_Protein_Sequence_no_tags || "") + "|" + r.aaStart + "-" + r.aaEnd;
    if (!trim.has(key)) trim.set(key, {
      aaStart: r.aaStart, aaEnd: r.aaEnd,
      region: `${esc(r.N_Terminal_Residue)} – ${esc(r.C_Terminal_Residue)}`,
      seq: r.Construct_Protein_Sequence_no_tags || "",
      len: (r.Construct_Protein_Sequence_no_tags || "").replace(/\*/g, "").length,
      mass: r.Expected_Mass_no_tags, pi: r.Predicted_PI_no_tags,
      vectors: new Set(), constructs: []
    });
    const t = trim.get(key); t.vectors.add(r.Vector_Name); t.constructs.push(r.Construct_Name);
  }
  const versions = [...trim.values()].sort((a, b) => a.aaStart - b.aaStart || a.aaEnd - b.aaEnd);
  const cov = (state.structure && state.structure.check && state.structure.check.top) ? state.structure.check.top : null;
  const protLen = (state.structure && state.structure.check && state.structure.check.target)
    ? state.structure.check.target.seq.length : Infinity;
  const haveStruct = !!state.structure;

  // Map each construct to the structure residues of its trimmed region (best chain) + a colour,
  // so rows in the report can highlight their own portion on the 3D model.
  const PALETTE = ["#e6194B","#3cb44b","#4363d8","#f58231","#911eb4","#008080","#f032e6",
    "#9A6324","#000075","#808000","#e8590c","#1098ad","#c2255c","#2b8a3e","#5f3dc4"];
  const cmap = {};
  state.constructs.forEach((r, k) => {
    if (!cov || !cov.resis || !cov.resis.length) return;
    const effEnd = Math.min(r.aaEnd, protLen);                 // drop a trailing stop codon
    let iS = r.aaStart - 1 - cov.offset, iE = effEnd - 1 - cov.offset;
    iS = Math.max(0, iS); iE = Math.min(cov.resis.length - 1, iE);
    if (iS <= iE) cmap[r.Construct_Name] = { chain: cov.chain,
      resi: cov.resis.slice(iS, iE + 1), color: PALETTE[k % PALETTE.length] };
  });
  const interactive = haveStruct && Object.keys(cmap).length > 0;

  const trimRows = versions.map((t, i) => {
    let scov = "";
    if (haveStruct) {
      if (cov) {
        const effEnd = Math.min(t.aaEnd, protLen);   // ignore a trailing stop codon (Ter)
        const within = t.aaStart >= cov.covStart && effEnd <= cov.covEnd;
        scov = `<td>${within ? `✓ covered by chain ${esc(cov.chain)} (aa ${cov.covStart}–${cov.covEnd})`
                              : `⚠ outside resolved span (aa ${cov.covStart}–${cov.covEnd})`}</td>`;
      } else scov = `<td>—</td>`;
    }
    return `<tr>
      <td><b>v${i + 1}</b></td>
      <td>${t.region}<br><span style="color:#777">aa ${t.aaStart}–${t.aaEnd}</span></td>
      <td>${t.len}</td><td>${esc(t.mass)}</td><td>${esc(t.pi)}</td>
      <td>${esc([...t.vectors].join(", "))}</td>${scov}
      <td class="seq">${esc(t.seq)}</td></tr>`;
  }).join("");
  const trimTable = `
    <h2>Trimmed protein versions <span style="font-weight:400;color:#777">(protein of interest, without vector tags)</span></h2>
    <p>${versions.length} distinct trimmed version${versions.length === 1 ? "" : "s"} across
       ${state.constructs.length} construct${state.constructs.length === 1 ? "" : "s"}.</p>
    <table><thead><tr><th>Version</th><th>Region</th><th>Length (aa)</th><th>Mass no tag (Da)</th>
      <th>pI no tag</th><th>Vectors</th>${haveStruct ? "<th>Structure coverage</th>" : ""}
      <th>Trimmed protein sequence (no tags)</th></tr></thead><tbody>${trimRows}</tbody></table>`;

  // --- designed constructs (full, with tag) ---
  const rows = state.constructs.map(r => {
    const hl = cmap[r.Construct_Name];
    const nameCell = hl ? `<span class="sw" style="background:${hl.color}"></span>${esc(r.Construct_Name)}`
                        : esc(r.Construct_Name);
    return `<tr${hl ? ` data-construct="${esc(r.Construct_Name)}" class="clk"` : ""}>
    <td>${nameCell}</td><td>${esc(r.Vector_Name)}</td>
    <td>${esc(r.N_Terminal_Residue)} – ${esc(r.C_Terminal_Residue)}</td>
    <td>${esc(r.Expected_Mass)}</td><td>${esc(r.Predicted_PI)}</td>
    <td class="seq">${esc(r.Construct_Protein_Sequence)}</td></tr>`;
  }).join("");
  const primerRows = state.primers.map(p => `<tr><td>${esc(p.Primer_name)}</td><td class="seq">${esc(p.Primer_sequence)}</td>
    <td>${esc(p.Primer_length)}</td><td>${esc(p.Tm_whole_primer)}</td><td>${esc(p.GC_percent)}</td></tr>`).join("");

  // --- structure <-> sequence check summary ---
  let structCheckHtml = "";
  if (state.structure && state.structure.check &&
      ["match", "partial", "mismatch"].includes(state.structure.check.verdict)) {
    const c = state.structure.check;
    const word = { match: "matches", partial: "partially matches", mismatch: "does NOT match" }[c.verdict];
    const color = { match: "#1a7f37", partial: "#9a6700", mismatch: "#b42318" }[c.verdict];
    const chRows = c.chains.map(ch => `<tr><td>${esc(ch.chain)}</td><td>${ch.n}</td>
      <td>${(ch.identity * 100).toFixed(1)}%</td><td>${ch.matches}/${ch.len}</td>
      <td>${ch.covStart}–${ch.covEnd}</td></tr>`).join("");
    structCheckHtml = `
      <h2>Structure ↔ sequence check</h2>
      <p>The loaded structure (<b>${esc(state.structure.label)}</b>)
         <b style="color:${color}">${word}</b> the ${esc(c.target.src)} —
         best chain ${esc(c.top.chain)} at <b>${(c.top.identity * 100).toFixed(1)}%</b> identity.</p>
      <table><thead><tr><th>Chain</th><th>Residues</th><th>Identity</th><th>Matched</th>
        <th>Maps to analysed aa</th></tr></thead><tbody>${chRows}</tbody></table>`;
  }

  const struct = state.structure ? `
    <h2>3D structure — ${esc(state.structure.label)}</h2>
    ${interactive ? `<p class="hint">Click a construct row in “Designed constructs” above to highlight only that
      construct's portion of the protein. <button type="button" id="resetHl">Show full structure</button>
      <span id="hlNow" class="hlnow"></span></p>` : ""}
    <div id="rv" style="width:100%;height:480px;position:relative;border:1px solid #ccc"></div>
    <script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.0/3Dmol-min.js"><\/script>
    <script>(function(){
      var CMAP = ${JSON.stringify(cmap)};
      var DATA = ${JSON.stringify(state.structure.data)}, FMT = ${JSON.stringify(state.structure.format)};
      var RV;
      function base(){ RV.setStyle({}, {cartoon:{color:'spectrum'}}); }
      function show(name){
        var m = CMAP[name];
        if(!m){ base(); RV.zoomTo(); RV.render(); return; }
        RV.setStyle({}, {cartoon:{color:'lightgrey'}});
        RV.setStyle({chain:m.chain, resi:m.resi}, {cartoon:{color:m.color}});
        RV.render();
        try{ RV.zoomTo({chain:m.chain, resi:m.resi}); }catch(e){}
        var now=document.getElementById('hlNow');
        if(now) now.textContent='Highlighting '+name+' — chain '+m.chain+', '+m.resi.length+' residues';
      }
      window.addEventListener('load', function(){
        RV = $3Dmol.createViewer(document.getElementById('rv'), {backgroundColor:'white'});
        RV.addModel(DATA, FMT); base(); RV.zoomTo(); RV.render();
        document.querySelectorAll('tr[data-construct]').forEach(function(tr){
          tr.addEventListener('click', function(){
            document.querySelectorAll('tr[data-construct]').forEach(function(x){x.classList.remove('sel');});
            tr.classList.add('sel'); show(tr.getAttribute('data-construct'));
          });
        });
        var rb=document.getElementById('resetHl');
        if(rb) rb.addEventListener('click', function(){
          document.querySelectorAll('tr[data-construct]').forEach(function(x){x.classList.remove('sel');});
          base(); RV.zoomTo(); RV.render();
          var now=document.getElementById('hlNow'); if(now) now.textContent='';
        });
      });
    })();<\/script>` : "";

  const html = `<!doctype html><html><head><meta charset="utf-8"><title>LIC report — ${esc($("targetName").value)}</title>
    <style>body{font-family:system-ui,sans-serif;margin:2rem;color:#222}h1{color:#a6093d}h2{color:#a6093d;margin-top:1.6rem}
    table{border-collapse:collapse;width:100%;margin:1rem 0}td,th{border:1px solid #ccc;padding:4px 8px;font-size:12px;text-align:left;vertical-align:top}
    th{background:#f6f6f6}.seq{font-family:monospace;word-break:break-all;max-width:420px}
    .clk{cursor:pointer}.clk:hover{background:#fbf2f5}tr.sel>td{background:#fff3cd}
    .sw{display:inline-block;width:11px;height:11px;border-radius:2px;margin-right:6px;vertical-align:middle;border:1px solid rgba(0,0,0,.2)}
    .hint{color:#555;font-size:13px}.hlnow{margin-left:8px;color:#333;font-weight:600}
    button{font:inherit;padding:2px 10px;cursor:pointer}</style></head><body>
    <h1>LIC construct report — ${esc($("targetName").value)}</h1>
    <p><b>Author:</b> ${esc($("author").value)} &middot; <b>Date:</b> ${today()} &middot;
       <b>Template:</b> ${esc($("templateId").value)} &middot; <b>Constructs:</b> ${state.constructs.length}
       &middot; <b>Trimmed versions:</b> ${versions.length}</p>
    ${trimTable}
    <h2>Designed constructs <span style="font-weight:400;color:#777">(full, with vector tags)</span></h2>
    ${interactive ? `<p class="hint">Rows with a colour swatch are clickable — click one to highlight only that construct's portion on the 3D structure below.</p>` : ""}
    <table><thead><tr><th>Construct</th><th>Vector</th><th>Region</th><th>Mass (Da)</th><th>pI</th><th>Protein (with tag)</th></tr></thead><tbody>${rows}</tbody></table>
    <h2>Primers</h2>
    <table><thead><tr><th>Name</th><th>Sequence</th><th>Len</th><th>Tm (°C)</th><th>GC %</th></tr></thead><tbody>${primerRows}</tbody></table>
    ${structCheckHtml}
    ${struct}
    <hr><p style="color:#777;font-size:12px">Generated by the CQMED LIC construct &amp; primer design tool.
    CQMED · Instituto de Biologia · UNICAMP · CNPq 465651/2014-3.</p></body></html>`;
  downloadText(html, `${$("targetName").value}_LIC_report_${today()}.html`);
}

// ---------- vector sheets dropdown ----------
const SHEETS = ["01pNIC28-Bsa4t.pdf","02pGTvL1-SGC.pdf","03pNIC-CTHF.pdf","04pNIC-CTHO.pdf",
  "05pFB-LIC-Bse.pdf","06pFB-CT10HF-LIC.pdf","07pNIC-Bio3.pdf","08pFB-6HZB.pdf","09pNIC-ZB.pdf",
  "10pHTBV1.1-CT10H-SIII-LIC-vector-sheet.pdf","11pFB-GST3C-LIC Vector information sheet.pdf",
  "12pFB-Bio5 Vector sheet.pdf","13pSUMO-LIC Vector information sheet.pdf",
  "14pSUMO2-LIC Vector information sheet.pdf","15pGTVL2.pdf"];
function renderSheetSelect() {
  $("sheetSelect").innerHTML = `<option value="assets/Vector_CQMED.pdf">All vectors (overview)</option>` +
    SHEETS.map(s => `<option value="assets/vectors/${encodeURI(s)}">${esc(s.replace(/\.pdf$/, ""))}</option>`).join("");
  $("sheetSelect").addEventListener("change", e => { $("sheetFrame").src = e.target.value; });
}

// ---------- init ----------
function init() {
  $("templateSequence").value = DEMO_SEQ;
  renderVectorChoices();
  refreshProtein();
  renderSheetSelect();
  $("templateSequence").addEventListener("input", refreshProtein);
  $("proteinSequence").addEventListener("input", renderSeqCheck);
  $("num").addEventListener("input", renderSliders);
  $("makePrimer").addEventListener("click", makePrimers);
  $("dlConstruct").addEventListener("click", dlConstruct);
  $("dlScarab").addEventListener("click", dlScarab);
  $("dlThermo").addEventListener("click", () => fillOrderForm("templates/thermo_form.xlsx", "Formulário", 29, 1, `${$("author").value}_${$("targetName").value}_${today()}_Thermo_oligo_form.xlsx`));
  $("dlExxtend").addEventListener("click", () => fillOrderForm("templates/exxtend_form.xlsx", "Pedido e Cotação", 13, 3, `${$("author").value}_${$("targetName").value}_${today()}_Exxtend_oligo_form.xlsx`));
  $("dlIdt").addEventListener("click", dlIdt);
  $("dlCsv").addEventListener("click", dlCsv);
  $("loadStruct").addEventListener("click", loadStructure);
  $("dlReport").addEventListener("click", dlReport);
}
init();

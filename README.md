# GOATER-OWL
**GO and Any Term Enrichment Analysis Resource On the Web (Lite)**

<p align="center">
  <img src="goater-owl.png" alt="GOATER-OWL Logo" width="150">
</p>

![WebAssembly](https://img.shields.io/badge/WebAssembly-Powered-654FF0)
![Client-Side](https://img.shields.io/badge/Execution-Client--Side-brightgreen)
![Ontology](https://img.shields.io/badge/Ontology-GO%20%7C%20PO%20%7C%20DO-orange)
![License: MIT](https://img.shields.io/badge/License-MIT-blue)

🌐 **Live Web App (Full Version with Six Model Species Available for CHOMP):**  
👉 **[https://park.itc.u-tokyo.ac.jp/lgpr/goater-owl/](https://park.itc.u-tokyo.ac.jp/lgpr/goater-owl/)**

**GOATER-OWL** is a browser-based, serverless functional enrichment analysis and protein ortholog annotation workbench powered by WebAssembly. It integrates multi-mode statistical enrichment testing (**GO**, **PO**, **DO**, and custom terms) with **CHOMP** (*Character-level Hash Orchestration for Mapping Protein*)—a C++17/Wasm k-mer protein mapper—enabling researchers to annotate sequences and run downstream enrichment analyses 100% client-side without uploading sensitive data to external servers.

---

## ✨ Key Features

* **🔒 Client-Side & Privacy-Secure:** All statistical tests, vector plot generation, and sequence alignments run locally in your browser via Web Workers and WebAssembly. Your datasets never leave your machine.
* **📊 Dual-Mode Functional Enrichment Engine:**
  * **Mode 1 (Over-Representation Analysis):** Evaluates discrete target gene/protein lists against a background population using a one-sided upper-tail **Hypergeometric Test** with Benjamini-Hochberg (BH) FDR correction.
  * **Mode 2 (Continuous Score & Rank Analysis):** Evaluates whole-dataset numerical matrices (e.g., Log2 Fold Change, Z-scores) using non-parametric **Mann-Whitney U** distribution shift tests or a **DRIMust-like minimum Hypergeometric (mHG)** dynamic rank threshold test.
* **🕵️ Integrated CHOMP Protein Ortholog Mapper (Wasm):**
  * Maps query protein sequences (`.fasta` / `.faa` / `.fastq`) against pre-built reference indexes (`.chk`) for 6 model organisms (*Homo sapiens*, *Mus musculus*, *Arabidopsis thaliana*, *Oryza sativa*, *Saccharomyces cerevisiae*, and *Escherichia coli*).
  * Uses **Murphy-10 reduced amino acid alphabet** encoding and an open-addressing flat hash map (`SuperFastFlatMap`) for memory-safe streaming alignment.
* **🔄 Live ID Transformation & One-Click Injection:** Clean query IDs in real time (strip/prepend prefixes, suffixes, or isoform decimals `.1`, `.2`) and inject mapped orthologs or multi-ontology annotations (`GO`, `PO`, `DO`) directly into the enrichment panels.
* **📈 Interactive OBO Dictionary & Publication-Ready Plots:** Automatically resolves term names and definitions from local `.obo` files (`go-basic.obo`, `HumanDO.obo`, `plant-ontology-21.obo`) and exports `-log10(FDR)` horizontal bar charts as high-resolution (3x scale) PNGs or TSV tables.

---

## 🚀 Quick Start & Local Hosting

Because GOATER-OWL uses Web Workers, `fetch()`, and WebAssembly, **it must be served over HTTP/HTTPS**. Opening `index.html` directly via `file://` will fail due to browser CORS and security restrictions.

```bash
# Clone the repository
git clone https://github.com<your-username>/goater-owl.git
cd goater-owl

# Start a local static HTTP server (Python 3 or Node.js)
python3 -m http.server 8080
# OR: npx serve .
```
Open `http://localhost:8080` in any modern browser (Chrome, Edge, Firefox, Safari).

### Directory & Asset Requirements
Ensure the compiled Wasm files and reference asset folder (`sequences_GO_PO_DO/`) are placed alongside `index.html`:

```text
goater-owl/
├── index.html
├── app.js
├── chomp_worker.js
├── chomp-owl.js
├── chomp-owl.wasm
├── chomp-owl.cpp
└── sequences_GO_PO_DO/
    ├── go-basic.obo
    ├── HumanDO.obo
    ├── plant-ontology-21.obo
    ├── human_w_terms.chk       & human_integrated.tsv
    ├── mouse_w_terms.chk       & mouse_integrated.tsv
    ├── arabidopsis_w_terms.chk & arabidopsis_integrated.tsv
    ├── rice_w_terms.chk        & rice_integrated.tsv
    ├── yeast_w_terms.chk       & yeast_integrated.tsv
    └── ecoli_w_terms.chk       & ecoli_integrated.tsv
```

---

## 📖 Step-by-Step Usage Guide

### Workflow 1: Standard Enrichment Analysis (Already Annotated Datasets)
1. **Select Analysis Mode:**
   * Choose **Mode 1** to test a subset of target genes (e.g., DEGs) against a background.
   * Choose **Mode 2** to test a full table of continuous values (e.g., all genes with `log2FoldChange` or `t-statistic`).
2. **Load Query Data (Left Panel):**
   * Upload a TSV/CSV/TXT file or paste text directly.
   * Set the **1-based column indices** (`Gene ID Column` and, for Mode 2, `Score Column`).
3. **Load Master DB Annotation (Right Panel):**
   * Upload or paste your background annotation table mapping each ID to one or more terms (separated by commas, semicolons, or whitespace).
   * Example format:
     ```text
     GeneA	GO:0008150,GO:0003674,PO:0009001
     GeneB	GO:0005575;DOID:4
     ```
4. **Configure & Run:**
   * Set the **FDR Cutoff** (default: `0.05`) and click the statistical test button (**Hypergeometric Test**, **Mann-Whitney U**, or **DRIMust-like mHG**).
5. **Inspect & Export:**
   * Click any term row in the results table to inspect its full definition from the loaded `.obo` ontology dictionaries.
   * Export the table as a `.tsv` file or download the `-log10(FDR)` bar chart as a high-resolution `.png`.

---

### Workflow 2: Annotating Uncharacterized Sequences via CHOMP (Non-Model Organisms)
If your organism lacks pre-existing functional annotations, use the bottom **CHOMP Ortholog Identification** module to transfer annotations from a model species:

1. **Select Reference Species:** Choose the closest model organism from the dropdown. Wait until the `.chk` binary index and integrated term table finish loading.
2. **Upload Query Sequences:** Select one or more protein sequence files (`.fasta`, `.fa`, `.faa`, or `.fastq`).
3. **Adjust Mapping Thresholds & Run:**
   * `Min Coverage`: Minimum fraction of query protein covered by matching k-mers (default: `0.2`).
   * `Min Hits`: Minimum number of offset-consistent k-mer hits (default: `2`).
   * Click **Run Ultra-Fast Wasm Mapping**.
4. **Harmonize Gene/Protein IDs (Important):**
   * Use the **Ortholog ID Transformation Matrix** to align the mapped query IDs with the IDs in your expression dataset (e.g., check **Strip `.1`, `.2` isoform suffix** or enter custom prefixes/suffixes to strip or prepend). Verify the result in the **Live Preview** box.
5. **Inject into Enrichment Pipeline:**
   * Select the ontology categories you want to transfer (`GO`, `PO`, `DO`).
   * Click **Mount Functional Terms into [Master DB Annotation]** to populate the right-hand database panel automatically.
   * *(Optional)* Click **Inject Query IDs into [Mode 1 Target List]** to test the mapped genes directly.
6. **Run Enrichment:** Return to the upper panel and execute the statistical test.

---

## ⚠️ Important Notes & Troubleshooting

* **1-Based Column Indexing:** All column number inputs (`Gene ID Column`, `Score Column`, `Term Column`) use **1-based indexing** (the first column is `1`, not `0`).
* **Automatic ID Normalization & Strict Matching:**
  * During enrichment analysis, GOATER-OWL automatically normalizes common transcript/isoform suffixes (e.g., `.1`, `_1`, `-RA`, `-PA`) if an exact match is not found, and performs case-insensitive matching.
  * However, major prefix/suffix differences (such as `gene:` or species prefixes) will cause `0 overlapping genes`. Always use the **ID Transformation Matrix** or check that your Query IDs match your Master DB IDs.
* **Custom Ontologies ("Any Term"):** You are not restricted to `GO:`, `PO:`, or `DOID:` identifiers. Any arbitrary category string (e.g., `Pathway_A`, `TF_Target`, `Pfam0001`) works in the enrichment engine; terms not found in the `.obo` files will simply display as `Custom / External Term`.
* **Browser Memory & Large Files:**
  * Sequence mapping streams files in 4 MB chunks to prevent Out-Of-Memory crashes, making it safe for large proteomes.
  * When loading large reference `.chk` indexes (such as *Human* or *Mouse*), allow a few seconds for the file to fetch and mount into WebAssembly memory before starting a run.

---

## 🛠️ Compiling `chomp-owl.wasm` (For Developers)

If you modify `chomp-owl.cpp`, recompile it using the [Emscripten SDK (`emsdk`)](https://emscripten.org):

```bash
emcc chomp-owl.cpp -o chomp-owl.js \
  -O3 \
  -s WASM=1 \
  -s ALLOW_MEMORY_GROWTH=1 \
  -s INITIAL_MEMORY=3221225472 \
  -s MAXIMUM_MEMORY=4294967296 \
  -s "EXPORTED_RUNTIME_METHODS=['UTF8ToString','stringToUTF8','ccall','cwrap','HEAPU8','HEAP32']" \
  -s "EXPORTED_FUNCTIONS=['_wasm_load_index_stream','_wasm_load_fasta_stream','_wasm_reset_quant_counters','_run_chomvc_wasm_chunk','_wasm_get_final_counts_tsv','_wasm_prepare_index_export','_wasm_pump_index_chunk','_wasm_get_final_vcf','_wasm_prepare_protein_export','_wasm_pump_protein_chunk','_wasm_flush_protein_stream','_malloc','_free']" \
  --js-library library.js
```

---

## 📜 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

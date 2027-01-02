# Independent Replication and External Validation of Biomedical Bets V.86 (GSE198520 TNF-Blocker Synovial Biopsy Visit Swap)

**Target publication:** Wang J, Conlon D, Rivellese F, Nerviani A, Lewis MJ, Housley W, Levesque MC, Cao X, Cuff C, Long A, Pitzalis C, Ruzek MC. *Synovial Inflammatory Pathways Characterize Anti-TNF-Responsive Rheumatoid Arthritis Patients.* **Arthritis & Rheumatology** 2022; 74(12):1916-1927. DOI: [`10.1002/art.42295`](https://doi.org/10.1002/art.42295) | PMID: [`35854416`](https://pubmed.ncbi.nlm.nih.gov/35854416/) | GEO: [`GSE198520`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198520) | BioProject: [`PRJNA815686`](https://www.ebi.ac.uk/ena/browser/view/PRJNA815686).

**Original discovery credit:** This discrepancy was first identified and published by **Brian Hie** in **[Biomedical Bets V.86 ("Raw reads and GEO2R may swap the visits in a TNF-blocker biopsy series, reversing apparent drug effects")](https://bets.evodesign.org/bets/synovium-visit-swap/)**.

**Erratum / Corrigendum status:** Checked via Crossref (`updated-by: None`, `relation: {}`), PubMed (`PMID 35854416`), and EuropePMC (`commentCorrectionList: None`) on 2027-01-01; no correction or GEO metadata update was identified in the records checked. (Direct PubPeer API requests were Cloudflare-gated; web search returned no PubPeer threads.)

![Summary of V.86 Independent Audit](figures/tnf_synovium_v86_v1.png)

## Headline Findings

1. **Universal 91/91 opposite-visit reversal verified from scratch:** Every single one of the `91` sample profiles in NCBI's GRCh38.p13 recount (`GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz`, which powers GEO2R) matches the **same patient's opposite visit** in the submitters' deposited count matrix (`GSE198520_Raw_gene_count_matrix.txt.gz`), with `0/91` matching the same-labeled column, `91/91` unique untied best matches, mathematically verified global 1-to-1 bipartite optimality, median opposite-visit Pearson `r = 0.8947` (range `0.8155` to `0.9679`) vs same-visit `r = 0.2963`, and minimum margin `+0.0796`. All `45/45` complete patient pairs show strongly negative Post-minus-Pre change-vector correlation between the two tables (median `r = -0.8783`, range `-0.9494` to `-0.7586`). The missing 92nd sample in NCBI's recount is `GSM5949984` (`mr_013_pre`, `SRR18313358`, 34,743,314 reads in ENA `PRJNA815686`).
2. **Complete pharmacodynamic direction flip in Good Responders (`n = 19`):** Gene-wise Post-minus-Pre `log2FC` across `13,268` expressed genes correlates at `r = -0.9274` between the submitted matrix and the NCBI/GEO2R table. Among nominally significant genes (`p < 0.05`), `1,058/1,068` (`99.06%`) flip sign; among `p < 0.05` and `|log2FC| >= 0.5`, `428/428` (`100.0%`) flip sign. All `15/15` canonical RA synovial inflammatory markers (`MMP3`, `S100A8`, `S100A9`, `CD79A`, `CXCL9`, `MMP1`, `PTPRC`, `CXCL13`, `CD3D`, `ISG15`, `SLAMF7`, `STAT1`, `CXCL10`, `MZB1`, `MS4A1`) flip from down-regulated after anti-TNF therapy in the submitted matrix to falsely up-regulated in NCBI/GEO2R.
3. **Strictly blind external validation on `GSE97165` (`n = 19` paired RA synovial biopsies, absent from V.86):** After excluding 25 immediate-early biopsy injury genes and filtering gene expression strictly inside `GSE97165` (zero peeking at `GSE198520` counts), a locked 200-gene treatment-direction signature (LOPO CV: `15/19` positive, mean `+0.8451`, refitted-within-permutation Monte Carlo `p = 0.0010`) orients `30/45` (`66.7%`) `GSE198520` pairs positively in the submitted matrix (mean `+0.2317`, 95% CI `[+0.0973, +0.3733]`, Monte Carlo sign-flip `p = 0.0028`) vs `15/45` (`33.3%`) in the NCBI/GEO2R table (mean `-0.2666`, 95% CI `[-0.4204, -0.1154]`, Monte Carlo sign-flip `p = 0.0014`).
4. **Histology, clinical DAS28, and RNA quality checks:** The 15-gene canonical synovial immune score correlates strongly with per-visit biopsy histology (`n = 84`, Spearman `rho = +0.5864` submitted vs `+0.3346` swapped, 10,000-draw Monte Carlo `p = 0.0028`) and clinical DAS28 (`n = 92`, `rho = +0.2193` submitted vs `-0.2933` swapped, `p = 0.0003`). No statistically significant Pre-vs-Post shift was detected in `RIN` (`p = 0.4297`) or `RNA yield` (`p = 0.8826`).
5. **Synthetic injection-recovery calibration:** Across `600` Monte Carlo trials (`100` each at `0%, 10%, 25%, 50%, 75%, 100%` injected swaps) with empirical cross-table noise (`SD = 0.7004` log2 CPM) applied to both swap detection and external orientation scoring, the cross-table detector achieved `600/600` exact recoveries (`sensitivity = 1.0000`, `FPR = 0.0000`).

## What This Independent Study Adds Beyond Biomedical Bets V.86

- **Zero-shared-code reproduction** (`scripts/audit_v86.py`, runs under `python3 -O` with `ast.Assert == 0`), adding global 1-to-1 bipartite optimality verification, split-half gene checks, and ENA run-level reconciliation for the omitted 92nd sample (`GSM5949984`).
- **Fresh strictly blind external cohort (`GSE97165`)** not included in V.86's five-cohort panel or R4RA check, with expression filtering restricted strictly to `GSE97165`, exclusion of 25 immediate-early biopsy-stress genes, refitted-within-permutation Monte Carlo LOPO inference, and sensitivity checks across `K = 50, 100, 200`.
- **Full clinical and batch stratification** across EULAR response status, biologic (`Certolizumab`, `Etanercept`), synovial pathotype (`Lymphoid`, `Myeloid`, `Fibroid`), clinical `DAS28`, `SJC28`, `CRP`, `RIN`, and `RNA yield`.
- **Synthetic injection-recovery calibration** verifying exact swap-count recovery and linear noisy orientation calibration from `0%` to `100%` swaps.

## Classification and Scope

Under the ERROR taxonomy, this is a **Major** public-repository metadata defect (requiring a **GEO/SRA Metadata Correction** on `GSE198520` / `PRJNA815686` and warnings for downstream GEO2R reanalyses). Because the original paper's reported down-modulation of synovial inflammatory pathways in good responders aligns with the submitted count matrix, the primary biological conclusions of Wang et al. (2022) appear consistent with the submitted table. Statistical and clinical evidence strongly favors the submitted count matrix over the NCBI/GEO2R recount; definitive physical resolution of where the inversion occurred rests with the original sample-tracking records or re-sequencing of archived RNA.

## Reproduction

```bash
python3 -O scripts/audit_v86.py --data-dir /path/to/raw_downloads --out-json data/v86_audit_results.json
```

See [REPORT.md](REPORT.md) for full methodology, SHA-256 input provenance, complete tables, and limitations.

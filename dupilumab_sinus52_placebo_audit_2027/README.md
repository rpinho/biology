# What was the starting point for the SINUS-52 placebo group?

**Claim → Reality** · The [paper](https://doi.org/10.1016/j.jaci.2024.05.030) describes measuring each person's change from their own starting point. That works for all 197 drug entries. For placebo, **zero of 187** numbers match that calculation. Using a single extra sample as the reference in a patient model matches **187 of 187**.

Think of checking how much a class grew. You would subtract each child's starting height from their final height. Here, one extra measurement enters every reported placebo estimate at full weight. A small error in that measurement can move the entire comparison for a gene.

This study independently replicates [Brian Hie's Biomedical Bets V.65](https://bets.evodesign.org/bets/sinus52-placebo-reference/). Hie first reported that using one early-termination sample as the reference reproduces 187/187 placebo estimates. Pairing each person with their own baseline shrinks 177/187 contrasts, lowers the median absolute contrast from 2.53 to 0.635 log₂ units and reduces qualifying probes from 140 to 23. Hie also identified 49 placebo values outside the range of individual paired changes and a sex-marker mismatch between the extra sample and the two regular visits. He proposed that alphabetical sorting made “Early Termination” the default reference. The arithmetic alone cannot confirm how the reference was chosen.

**What this study adds**

* Independent Python and R/limma reproductions with no shared code.
* Genome-wide Benjamini-Hochberg (BH) correction of moderated tests and a sensitivity analysis adjusting for scan day.
* An external test of whether the nasal signature transfers to the GSE130588 skin trial.
* A synthetic injection-recovery test that recovered 20/20 injected effects.

The [second independent reviewer](referee/referee.md) was a blinded computational AI referee. Cross-lab review and author verification remain open.

![Published and paired nasal drug effects for 187 probes. The median absolute contrast falls from 2.53 to 0.635 log2 units.](figures/dupilumab_sinus52_v65_v2.png)

## What changes?

* At 5% BH-FDR within the selected panel, the count falls from 174/187 to 49/187. **With matched nulls, it moves from 50 to 49.** The larger drop reflects both the reference change and the apparent mismatch in the paper's permutation null.
* A separate skin study gives no clear improvement in how the corrected signature ranks the probes. The corrected magnitudes are closer to skin, but predicting zero is closer still.
* **Major molecular reporting discrepancy.** These calculations leave the clinical trial outcomes untouched. They cannot establish who provided the extra sample or how the original analysis was programmed.

Read the [technical report](REPORT.md), [analysis plan](PROTOCOL.md), [row-by-row comparison](data/probes.tsv), [genome-wide results](data/genome.tsv.gz) and [input hashes and results](data/v65_audit_results.json).

## Reproduce

From this folder, use Python 3.15, curl and about 2 GB of free disk. The tested environment used Python 3.15.2 on macOS. The script retrieves five public inputs, verifies SHA-256, tests synthetic data and regenerates both tables, the JSON and the figure. Set a different cache with the same flag to reuse downloads.

```sh
python3 -m venv /tmp/sinus52-env
. /tmp/sinus52-env/bin/activate
python3 -m pip install -r requirements.txt
python3 -O scripts/audit_sinus52_v65.py --cache /tmp/sinus52-inputs --output /tmp/sinus52-output
```

Omit the output flag to write into this folder. Different numerical libraries may change trailing digits and file hashes. The independent R review has [separate reproduction instructions](referee/referee.md#reproduction). The Python analysis runs without R. No participant-level inputs are redistributed.

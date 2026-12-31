# Pipeline design

FASTA input → parse and validate → sequence statistics → amino-acid composition and motif scan → metadata and final summary.

Parameters are declared at the top of `scripts/run_pipeline.py`. Intermediate outputs are kept in `results/`. The script stops with a clear error for missing headers, empty sequences, or non-standard residue symbols.

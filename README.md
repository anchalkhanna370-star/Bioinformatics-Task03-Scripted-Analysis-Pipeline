# Bioinformatics Project 03: Scripted Analysis Pipeline

## Aim
Run a multi-step protein-sequence analysis from one command while preserving intermediate files.

## Dataset
Human hemoglobin subunit beta (HBB), *Homo sapiens*, NCBI RefSeq `NP_000509.1`.
Input FASTA: `data/query_HBB_human.fasta`.

## Pipeline steps
1. Parse and validate the FASTA sequence.
2. Calculate sequence length, number of residue types, and most common residue.
3. Calculate amino-acid composition (counts and percentages).
4. Scan two simple patterns: H-x(2)-H and P-x(2)-P.
5. Save metadata and a readable summary.

## Requirements
Python 3.9+; no third-party packages.

## Run from the repository root
```bash
python scripts/run_pipeline.py
```
Optional:
```bash
python scripts/run_pipeline.py --input data/query_HBB_human.fasta --outdir results
```

## Outputs
- `results/sequence_statistics.json`
- `results/amino_acid_composition.tsv`
- `results/motif_scan.tsv`
- `results/run_metadata.json`
- `results/pipeline_summary.md`

## Reproducibility
The script and input are included in the repository. It runs from a clean checkout using the command above. Intermediate files are retained in `results/`. The run timestamp changes each time; sequence calculations are deterministic.

## Limitations
This is a sequence-composition and simple-pattern pipeline, not a BLAST search, structure prediction, or functional diagnosis. Motif matches alone do not establish biological function.

## Source
NCBI RefSeq: https://www.ncbi.nlm.nih.gov/protein/NP_000509.1

# Mammalian QC & Delivery Utilities
#Alexis Wafer 2025



- **RNA QC gates**: RIN/DV200 pass–fail decisions (with stricter long-read mode).
- **Biodistribution math**: compute vector genomes per diploid genome (vg/dg) from qPCR (ΔCt) or ddPCR absolute copies.
- **Off-target summaries**: toy aggregation of genome editor off-target TSVs.

## Usage

```bash
# RNA QC from TSV/CSV
python mammalian_qc_and_delivery.py rna-qc --input rna_qc.tsv --out rna_qc.json

# Biodistribution (ΔCt mode)
python mammalian_qc_and_delivery.py biodist --input biodist_deltaCt.tsv --mode delta_ct --out biodist.json

# Biodistribution (absolute copies mode)
python mammalian_qc_and_delivery.py biodist --input biodist_abs.tsv --mode abs --out biodist_abs.json

# Off-target summary
python mammalian_qc_and_delivery.py offtargets --input offtargets.tsv --out offtargets_summary.json
```

Minimal tests included in `test_mammalian_qc_and_delivery.py`.

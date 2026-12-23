# Data

Large data files are not stored in git (see `.gitignore`).

## Real data: dbPTM

1. Download one or more per-modification files from the dbPTM download page
   (for example `Phosphorylation`, `Acetylation`, `Ubiquitination`).
2. Unzip them into `data/dbptm/`.
3. Point the tools at the folder (all files inside are merged, duplicates dropped):

```
python src/main.py --data data/dbptm
python benchmarks/benchmark.py --data data/dbptm
```

Expected format: tab-separated, no header, six columns:

```
entry_name  accession  position  ptm_type  pmids  sequence_window
```

## Synthetic data

```
python data_scripts/generate_synthetic.py --n 150000 --out data/synthetic_ptm.tsv
```

`sample_ptm.tsv` holds 200 synthetic rows so the repo runs straight after cloning.

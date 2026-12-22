# sta426_subsample

Omnibenchmark **subsample** module for the STA426 replicate benchmark.

Draws `n` replicates per condition (`control` and `case`) without replacement, reproducibly
from `seed`. All genes are kept, so every downstream DE result covers the same
gene set.

## Interface

```
run.R --data.counts counts.tsv.gz --data.coldata coldata.tsv \
      --n N --seed S --output_dir DIR --name ID [--output ID=PATH ...]
```

Each output goes to the path given as `--output ID=PATH` (passed by omnibenchmark
from api 0.8.0), or to its default file name in `--output_dir`. This needs
`optparse` >= 1.8.2.

| Output | Format |
|---|---|
| `counts.tsv.gz` | same as the input count table, restricted to the drawn samples |
| `coldata.tsv` | same as the input sample sheet, restricted to the drawn samples |
| `subsample.json` | `n`, `seed`, RNG settings and the drawn sample ids per condition |

## Reproducibility

- The RNG is fixed to Mersenne-Twister with `sample.kind = "Rejection"` (the R ≥ 3.6
  default), so a seed gives the same draw on every R version.
- Sample ids are sorted before drawing, so the result does not depend on the
  column order of the input.
- The draws for `control` and `case` come from one RNG stream (`control` first).

## Environment

R with `optparse` and `jsonlite` (`envs/r_base.yaml` in the benchmark repository).

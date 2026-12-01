# CTC: Combined Tiberius and Carbon-A

CTC combines Tiberius and Carbon-A in one workflow, routing each input sequence by length. The design is based on the [Benchmark of Fungal Gene Calling](https://github.com/WeStrainGroup/fungal_gene_calling_benchmark).

## Introduction

We benchmarked Helixer, ANNEVO, Tiberius and Carbon-A on 17 fungal genomes, using original assemblies and random fragments spanning 1–100 kb. Tiberius provided a favorable balance of accuracy and runtime on 1–10 kb sequences, while Carbon-A achieved the highest mean complete-CDS F1 on longer inputs. CTC implements this length-based strategy in a small command-line tool that runs both predictors and combines their outputs. Both predictors apply pretrained models to individual sequence records without requiring cross-contig gene linkage, allowing CTC to route each contig independently. CTC groups the routed records into one input per tool; it does not launch a separate process for every contig.

## Installation

CTC requires Python 3.10 or later. Install it from GitHub in your Python or Conda environment (Git is required):

```bash
python -m pip install "git+https://github.com/WeStrainGroup/combined_tiberius_carbon_a.git"
ctc --help
```

This installs CTC and its lightweight Python dependencies, and makes the `ctc` command available in the active environment. Install the predictors and download their models separately using the official instructions:

- [Tiberius installation and models](https://github.com/Gaius-Augustus/Tiberius#readme)
- [Carbon-A installation and model](https://huggingface.co/HuggingFaceBio/Carbon-A-1.2B)

CTC has been tested with Tiberius 2.0.9 and Carbon-A revision `ee6359990109eef6adccfd19aba8ca64b48ae514`. The predictors can remain in separate environments. Follow their documentation for GPU, CUDA and backend requirements; Carbon-A GPU inference requires native BF16 support, available on A100, RTX 3090 and RTX 4090 but not V100 or RTX 20-series GPUs.

## Usage

Provide the Python executable and model directory for each predictor:

```bash
ctc \
  --input assembly.fasta \
  --output ctc_out \
  --tiberius-path /path/to/tiberius/env/bin/python \
  --tiberius-model /path/to/tiberius/fungi_model \
  --carbon-a-path /path/to/carbon_a/env/bin/python \
  --carbon-a-model /path/to/Carbon-A
```

The Carbon-A model directory must also contain `annotation_pipeline/`. Records of 1–10 kb go to Tiberius; longer records go to Carbon-A. Carbon-A uses one GPU with its additional input-length filter disabled. Other native settings can be supplied through `--tiberius-args` and `--carbon-a-args`.

Tiberius 2.0.9 removes predicted CDS shorter than 200 bp, whereas Carbon-A's native minimum is 96 bp. To use a 200 bp minimum in both branches, add `--carbon-a-args="--min-cds-length 200"` to the command above. CDS length is measured after splicing, in nucleotides. This changes Carbon-A's native output; it is not an additional CTC filter.

## Parameters

| Parameter | Required / default | Description |
| --- | --- | --- |
| `--input` | Required | FASTA or FASTA.gz containing one or more sequences. |
| `--output` | Required | New output directory. |
| `--min-length` | `1000` | Minimum record length in bp; shorter records are logged as skipped. |
| `--cutoff-length` | `10000` | Eligible records ≤ this length go to Tiberius; longer records go to Carbon-A. |
| `--tiberius-path` | Required | Python executable in the Tiberius environment. |
| `--tiberius-model` | Required | Tiberius model directory. |
| `--tiberius-args` | Empty | Additional native options, e.g. `--tiberius-args "--batch_size 8"`. |
| `--carbon-a-path` | Required | Python executable in the Carbon-A environment. |
| `--carbon-a-model` | Required | Carbon-A directory containing model files and `annotation_pipeline/`. |
| `--carbon-a-args` | Empty | Additional native Carbon-A options, e.g. `--carbon-a-args="--min-cds-length 200"`. |
| `--codon-table` | `1` | NCBI code for all combined proteins and native Carbon-A; native Tiberius proteins keep the standard code. |
| `--confidence-threshold` | `0.1` | Minimum confidence for Carbon-A complete models, inclusive. Range 0–1; 0 disables score filtering. Incomplete models are always excluded. |
| `--version` | — | Show the CTC version. |
| `--help` | — | Show all options. |

## Outputs

CTC keeps the native predictions in `tiberius/` and `carbon_a/`, and prepares the selected models for downstream analysis in `combined/`. Each directory contains `prediction.gff3`, `cds.fa` and `proteins.fa`.

| Directory | Contents |
| --- | --- |
| `tiberius/` | Native Tiberius annotation, CDS and proteins, with original IDs and attributes. |
| `carbon_a/` | Native Carbon-A annotation, CDS and proteins, including complete and incomplete models. |
| `combined/` | Selected complete models with consistent IDs, unchanged native CDS sequences and uniformly translated proteins. |

### Model selection

The same selected models are used for all three combined files:

- Tiberius: retain its native complete-model output.
- Carbon-A: retain models with `status=complete` and `confidence ≥ --confidence-threshold` (default 0.1). A threshold of 0 disables score filtering.

Incomplete Carbon-A models remain in `carbon_a/` and are always excluded from `combined/`. CTC adds no additional filters.

### GFF3 reconstruction and identifiers

`combined/prediction.gff3` retains only gene, mRNA and CDS rows. Tiberius exon rows are removed, and the attributes in the last column are reduced to ID and Parent. Selection uses the original status and confidence before these attributes are removed. Contig names, source, coordinates, score, strand and CDS phase are preserved; native `transcript` features, if present, are written as `mRNA`.

Genes are numbered `g1`, `g2`, etc., by input FASTA record order, then start, end and strand. Tool name and original ID resolve ties. Numbering is continuous across contigs, without zero padding. Existing isoforms receive `g1.t1`, `g1.t2`, etc.

| Feature or file | Identifier |
| --- | --- |
| GFF3 gene | `ID=g1` |
| GFF3 mRNA | `ID=g1.t1;Parent=g1` |
| GFF3 CDS | `ID=g1.t1.cds;Parent=g1.t1` |
| CDS and protein FASTA | `>g1.t1` |

All CDS segments with the same Parent set share one ID. Shared CDS retain every Parent and use an ID such as `shared_cds1`, following the [GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md). FASTA headers contain only the corresponding transcript ID.

### Genetic code and translation

`combined/cds.fa` uses the selected native CDS sequences unchanged, with the new transcript IDs. These sequences are already spliced and oriented in the coding direction, so no further reverse complementation is needed.

CTC translates these CDS to produce `combined/proteins.fa`, using the same NCBI genetic code for both sources. Set it with `--codon-table` (default 1; for example, 12 for CTG→Ser). Translation uses Biopython `translate(table=code, cds=False, to_stop=False)`, tested with Biopython 1.88.

| Step | Translation rule |
| --- | --- |
| Reading frame | Apply the initial CDS phase once, in transcript direction; complete models normally start at phase 0. |
| Ambiguous codons | Use Biopython's NCBI-table translation: a resolved amino acid, B/Z/J, or X. |
| Trailing 1–2 bases | Record and omit them from translation; leave the CDS sequence unchanged. |
| Terminal stop | Remove one final `*`. |
| Internal stops | Retain `*` and record it; do not discard the model. |

The two native protein files remain as produced by their predictors: Carbon-A receives the selected code, whereas Tiberius uses the standard code because it has no genetic-code option. Combined proteins are therefore regenerated from CDS rather than concatenated from native protein files. With code 12, for example, a CTG codon yields serine in the combined protein even if the native Tiberius protein contains leucine.

### Mapping and run records

`combined/id_map.tsv` links each retained transcript to its native FASTA record. It contains exactly two columns and one row per transcript:

```txt
new_id	original_id
g1.t1	tiberius:g2|g2_t1|contigA:593-1361(+)
g2.t1	carbon_a:gene000036
```

`original_id` is the tool name followed by the original FASTA's first whitespace-delimited token. This table connects the combined GFF3, CDS and proteins back to the native results.

The remaining files in `combined/` record the run settings and counts (`run.json`), input routing (`routing.tsv`), effective codon mapping (`codon_table.json`) and translation diagnostics (`translation.tsv`).

## Contact

Xinyu Wang: [wangxinyu30@westlake.edu.cn](mailto:wangxinyu30@westlake.edu.cn)

## License

Copyright © 2026 WeStrainGroup. CTC code and documentation retain the [CC BY-NC-SA 4.0](LICENSE) license of their original benchmark repository. Tiberius, Carbon-A and their model weights retain their own terms.

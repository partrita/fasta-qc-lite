## fasta-qc-lite — FASTA/FASTQ quality report

**2 file(s)** · **14 sequences** · **5,300 bp** · warnings: **3**

Thresholds: --min-len 100 · --max-n-pct 2%

### Length distribution (bp)

| File | Sequences | Min | Median | P90 | Max | Total bp | N50 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `examples/reads.fastq` | 9 | 60 | 120.0 | 150 | 150 | 1,040 | 120 |
| `examples/contigs.fasta` | 5 | 60 | 900.0 | 1,500 | 1,500 | 4,260 | 1,200 |

### Composition & duplicates

| File | Molecule | GC% | Ambiguous % | N | X | Unique | Duplicates |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `examples/reads.fastq` | DNA | 49.8% | 0.6% | 6 | 0 | 8 | 1 |
| `examples/contigs.fasta` | DNA | 47.5% | 2.8% | 120 | 0 | 5 | 0 |

### Quality (FASTQ)

| File | Reads | Mean Phred | Q<20 reads | Q<20 % |
| --- | ---: | ---: | ---: | ---: |
| `examples/reads.fastq` | 9 | 31.4 | 2 | 22.2% |

### All files (pooled, 2 files)

- **Length**: min 60 · median 130.0 · p90 1,200 · max 1,500 · mean 378.6 · N50 1,200
- **Total**: 5,300 bp · 14 sequences · 13 unique · 1 duplicate
- **Composition**: GC 48.0% · ambiguous 2.4% (N 126 · X 0)
- **Quality**: mean Phred 31.4 · Q<20 reads 2/9 (22.2%)

### Warnings (3)

- `examples/reads.fastq` · **min_len** · 2 sequence(s) shorter than --min-len 100 (min 60 bp)
- `examples/contigs.fasta` · **min_len** · 1 sequence(s) shorter than --min-len 100 (min 60 bp)
- `examples/contigs.fasta` · **max_n_pct** · ambiguous bases 2.8% exceed --max-n-pct 2%

---
<sub>fasta-qc-lite 0.1.0</sub>

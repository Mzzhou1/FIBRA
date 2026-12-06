# FIBRA+ benchmark FASTQ files

The dataset IDs and benchmark filenames below match Supplementary Table S4 of the FIBRA+ paper. Downloads are gzip-compressed. Read counts refer to the uncompressed benchmark inputs. For subsets, the link downloads the parent FASTQ; the record ranges are 1-based and inclusive.

| ID | Benchmark filename | Reads | Run record | Download (.fastq.gz) | Benchmark input |
| --- | --- | ---: | --- | --- | --- |
| DS1 | `SRR125858.fastq` | 674,649 | [SRR037780](https://www.ebi.ac.uk/ena/browser/view/SRR037780) | [SRR037780_1.filt.fastq.gz](https://1000genomes.s3.amazonaws.com/phase3/data/HG00116/sequence_read/SRR037780_1.filt.fastq.gz) | DS8 records 1–674,649 |
| DS2 | `SRR099957.fastq` | 932,868 | [SRR037780](https://www.ebi.ac.uk/ena/browser/view/SRR037780) | [SRR037780_1.filt.fastq.gz](https://1000genomes.s3.amazonaws.com/phase3/data/HG00116/sequence_read/SRR037780_1.filt.fastq.gz) | DS8 records 674,650–1,607,517 |
| DS3 | `SRR077312.filt.fastq` | 1,302,289 | [SRR077312](https://www.ebi.ac.uk/ena/browser/view/SRR077312) | [SRR077312.filt.fastq.gz](https://1000genomes.s3.amazonaws.com/phase3/data/HG00114/sequence_read/SRR077312.filt.fastq.gz) | Filtered FASTQ (unsuffixed file) |
| DS4 | `SRR004364.fastq` | 1,881,839 | [SRR004364](https://www.ebi.ac.uk/ena/browser/view/SRR004364) | [SRR004364.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR004/SRR004364/SRR004364.fastq.gz) | Run FASTQ; convert headers as shown below |
| DS5 | `SRR060981.fastq` | 5,826,980 | [SRR060981](https://www.ebi.ac.uk/ena/browser/view/SRR060981) | [SRR060981.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR060/SRR060981/SRR060981.fastq.gz) | Complete FASTQ |
| DS6 | `SRR035464.filt.fastq` | 17,593,276 | [SRR035464](https://www.ebi.ac.uk/ena/browser/view/SRR035464) | [SRR035464.filt.fastq.gz](https://1000genomes.s3.amazonaws.com/phase3/data/HG00116/sequence_read/SRR035464.filt.fastq.gz) | Complete filtered FASTQ |
| DS7 | `SRR035465.filt.fastq` | 17,988,156 | [SRR035465](https://www.ebi.ac.uk/ena/browser/view/SRR035465) | [SRR035465.filt.fastq.gz](https://1000genomes.s3.amazonaws.com/phase3/data/HG00116/sequence_read/SRR035465.filt.fastq.gz) | Complete filtered FASTQ |
| DS8 | `SRR037780_1.filt.fastq` | 13,894,367 | [SRR037780](https://www.ebi.ac.uk/ena/browser/view/SRR037780) | [SRR037780_1.filt.fastq.gz](https://1000genomes.s3.amazonaws.com/phase3/data/HG00116/sequence_read/SRR037780_1.filt.fastq.gz) | Complete filtered Read 1 FASTQ |
| DS9 | `NA12877_1_1.fastq` | 31,212,283 | [ERR194147](https://www.ebi.ac.uk/ena/browser/view/ERR194147) | [ERR194147_1.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR194/ERR194147/ERR194147_1.fastq.gz) | Read 1 records 1–31,212,283 |
| DS10 | `NA12877_1_2.fastq` | 56,714,393 | [ERR194147](https://www.ebi.ac.uk/ena/browser/view/ERR194147) | [ERR194147_1.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR194/ERR194147/ERR194147_1.fastq.gz) | Read 1 records 31,212,284–87,926,676 |
| DS11 | `ERR15314785_1.fastq` | 106,540,578 | [ERR15314785](https://www.ebi.ac.uk/ena/browser/view/ERR15314785) | [ERR15314785_1.fastq.gz](https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR153/085/ERR15314785/ERR15314785_1.fastq.gz) | Complete Read 1 FASTQ |

## Reproducing the benchmark inputs

**DS1 and DS2.** The filenames `SRR125858.fastq` and `SRR099957.fastq` are local labels. A byte-for-byte comparison showed that they are consecutive slices of the filtered DS8 file from run SRR037780. Use the filtered Read 1 download in the table. Record positions here refer to that filtered file; its original read identifiers have gaps.

**DS9 and DS10.** Both files come from Read 1 of ERR194147 (sample NA12878, project PRJEB3381). The `NA12877` prefix is a historical local label. The `_1` and `_2` endings of these benchmark filenames identify successive chunks of the same mate.

The following shell commands split each downloaded parent in one pass. They assume the four-line FASTQ format used by these files. Run them from the directory containing the downloads.

```sh
gzip -dc SRR037780_1.filt.fastq.gz |
  awk 'NR <= 4*674649 {print > "SRR125858.fastq"; next}
       {print > "SRR099957.fastq"}
       NR == 4*1607517 {exit}'

gzip -dc ERR194147_1.fastq.gz |
  awk 'NR <= 4*31212283 {print > "NA12877_1_1.fastq"; next}
       {print > "NA12877_1_2.fastq"}
       NR == 4*87926676 {exit}'
```

**DS4.** The benchmark uses SRA-style headers with a read length and repeats the identifier on the `+` line. To reproduce the benchmark formatting from the linked ENA download, run:

```sh
gzip -dc SRR004364.fastq.gz |
  awk 'NR % 4 == 1 {id = substr($0, 2); sub(/\/1$/, "", id); next}
       NR % 4 == 2 {label = id " length=" length($0); print "@" label; print; next}
       NR % 4 == 3 {print "+" label; next}
       {print}' > SRR004364.fastq
```

For DS3, DS5–DS8, and DS11, decompress the linked file directly. For example, `gzip -dc SRR077312.filt.fastq.gz > SRR077312.filt.fastq` produces DS3.

# FIBRA: an analysis-ready FASTQ compressor featuring direct pattern matching and fine-grained random access

FIBRA is a high-performance, command-line tool designed for the efficient compression, indexing, and random access of FASTQ data. 

Unlike traditional FASTQ compressors (e.g., gzip) that require full decompression to access specific reads, FIBRA allows for **O(1) random access** to individual bases and quality scores in the compressed domain. It is specifically optimized for bioinformatics pipelines requiring rapid pattern matching and localized data retrieval.

## Key Features

1. **Block-based Architecture**: Sequences are divided into blocks. Only the block containing the queried sequence is decompressed into memory.
2. **Wavelet Trees & Fibonacci Encoding**: Bases and quality scores are encoded using Fibonacci coding and organized via Wavelet Trees, significantly reducing memory footprint while maintaining fast access capabilities.
3. **Hybrid Indexing (Bloom Filter + CSR Dict)**: To accelerate DNA pattern matching, FIBRA employs a two-tier index combining Dynamic Bloom Filters and a Compressed Sparse Row (CSR) dictionary, effectively pruning unneeded data blocks and localizing $k$-mers rapidly.

## Dependencies & Installation

FIBRA is written in Python 3. It requires the following third-party libraries:

- `brotli`
- `mmh3`

To install the dependencies:
```bash
pip install brotli mmh3
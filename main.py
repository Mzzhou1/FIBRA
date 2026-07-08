#!/usr/bin/env python3
import os
import sys
import time
import argparse
import pickle
import struct
import brotli
import multiprocessing

from src.config import NUM_CORES 
from src.block_processor import BlockProcessor, process_single_block, build_index_worker
from src.accessor import RandomAccessor
from src.decompressor import decompress_fastq
from src.pattern_matcher import PatternSearcher
from src.index_PatternMatcher import IndexAccessor

MAJOR_VERS = 1
MINOR_VERS = 0

def _init_compress_worker():
    import pickle
    import brotli
    from src.fibonacci import FibonacciEncoder
    from src.wavelet_tree import WaveletTreeBuilder
    from src.indexer import IndexBuilder

def _init_index_worker():
    import pickle
    import brotli
    from src.block_processor import build_index_worker
    from src.pattern_matcher import MBFIndexBuilder

def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)

def usage(err_code=0):
    fp = sys.stderr if err_code else sys.stdout
    fp.write(f"FIBRA v{MAJOR_VERS}.{MINOR_VERS}. FASTQ Compression & Indexing System\n\n")
    fp.write("To compress:\n  fibra [options] <input.fastq> [output.fibra]\n\n")
    fp.write("Options:\n")
    fp.write("    -d             Decompress mode (fibra -d in.fibra out.fastq)\n")
    fp.write("    -i             Build pattern matching index (.fibra.idx)\n")
    fp.write("    -t <threads>   Number of threads to use [Def. CPU Cores]\n\n")
    fp.write("Query & Search Options:\n")
    fp.write("    -s <pattern>   Search for a DNA pattern (e.g., -s ACGTACGT...)\n")
    fp.write("    -q <read,pos>  Random access single base & quality (e.g., -q 123,45)\n")
    fp.write("    -f <read_id>   Fetch full read sequence by ID\n")
    fp.write("    -b <file>      Batch query from TXT file (format: read_id pos)\n\n")
    sys.exit(err_code)

def compress_mode(input_fastq, output_fibra, threads):
    if not os.path.exists(input_fastq):
        eprint(f"Error: No such file: {input_fastq}")
        sys.exit(1)
        
    eprint(f"Compressing {os.path.basename(input_fastq)} using {threads} threads...")
    processor = BlockProcessor(input_fastq)
    blocks = processor.split_blocks()
    if not blocks:
        sys.exit(1)

    global_info = {
        'read_length': processor.get_read_length(),
        'id_template': processor.get_id_template(),
        'variant_positions': processor.get_id_variant_positions(),
        'num_blocks': len(blocks)
    }
    compressed_global_info = brotli.compress(pickle.dumps(global_info), quality=8, mode=brotli.MODE_GENERIC)
    
    data_toc = {}
    start_time = time.time()
    
    with open(output_fibra, 'wb') as f_data:
        f_data.write(b"FIBRAv01")
        f_data.write(struct.pack('<Q', len(compressed_global_info)))
        f_data.write(compressed_global_info)
        
        with multiprocessing.Pool(processes=threads, initializer=_init_compress_worker) as pool:
            tasks = [(idx, block, processor.get_id_template(), processor.get_id_variant_positions()) 
                     for idx, block in enumerate(blocks)]
            chunksize = max(1, min(10, len(tasks) // (threads * 5)))
            
            for block_idx, compressed_block in pool.imap(process_single_block, tasks, chunksize=chunksize):
                current_data_offset = f_data.tell()
                block_size = len(compressed_block)
                f_data.write(compressed_block)
                data_toc[block_idx] = (current_data_offset, block_size)
                
                eprint(f"\rBlocks: {block_idx + 1}/{len(blocks)}", end="", flush=True)
                
        eprint()
        
        data_toc_offset = f_data.tell()
        compressed_data_toc = brotli.compress(pickle.dumps(data_toc), quality=5, mode=brotli.MODE_GENERIC)
        f_data.write(compressed_data_toc)
        f_data.write(struct.pack('<Q', data_toc_offset))
        
    elapsed = time.time() - start_time
    orig_size = os.path.getsize(input_fastq)
    comp_size = os.path.getsize(output_fibra)
    ratio = comp_size / orig_size if orig_size else 0
    eprint(f"File size {orig_size:10d} -> {comp_size:10d} ({ratio:.3f}) in {elapsed:.2f}s")

def build_index_mode(fibra_file, threads):
    if not os.path.exists(fibra_file):
        eprint(f"Error: No such file: {fibra_file}")
        sys.exit(1)
        
    output_index_path = fibra_file + '.idx'
    eprint(f"Building index for {os.path.basename(fibra_file)} using {threads} threads...")
    
    try:
        accessor = RandomAccessor(fibra_file)
        num_blocks = accessor.total_blocks
        global_info = accessor.global_info
    except Exception as e:
        eprint(f"Error: {e}")
        sys.exit(1)
        
    compressed_global_info = brotli.compress(pickle.dumps(global_info), quality=8, mode=brotli.MODE_GENERIC)
    index_toc = {}
    start_time = time.time()
    
    with open(output_index_path, 'wb') as f_idx:
        f_idx.write(b"FIDXv01")
        f_idx.write(struct.pack('<Q', len(compressed_global_info)))
        f_idx.write(compressed_global_info)
        
        tasks = [(fibra_file, i) for i in range(num_blocks)]
        with multiprocessing.Pool(processes=threads, initializer=_init_index_worker) as pool:
            chunksize = max(1, min(10, num_blocks // (threads * 5)))
            for block_idx, compressed_index in pool.imap(build_index_worker, tasks, chunksize=chunksize):
                current_offset = f_idx.tell()
                f_idx.write(compressed_index)
                index_toc[block_idx] = (current_offset, len(compressed_index))
                eprint(f"\rBlocks: {block_idx + 1}/{num_blocks}", end="", flush=True)
        eprint()
        
        toc_offset = f_idx.tell()
        compressed_toc = brotli.compress(pickle.dumps(index_toc), quality=5, mode=brotli.MODE_GENERIC)
        f_idx.write(compressed_toc)
        f_idx.write(struct.pack('<Q', toc_offset))
        
    elapsed = time.time() - start_time
    idx_size = os.path.getsize(output_index_path)
    eprint(f"Index size {idx_size:10d} bytes in {elapsed:.2f}s")

def pattern_matching_mode(fibra_file, query):
    index_file = fibra_file + '.idx'
    if not os.path.exists(index_file):
        eprint(f"Error: Index file not found ({index_file}). Run '-i' first.")
        sys.exit(1)
        
    if len(query) < 16:
        eprint("Error: Sequence length must be >= 16bp.")
        sys.exit(1)
        
    try:
        accessor = RandomAccessor(fibra_file)
        index_accessor = IndexAccessor(index_file)
        searcher = PatternSearcher(accessor, index_accessor)
        
        results, elapsed_time = searcher.search(query)
        
        print(f"# Pattern: {query} | Matches: {len(results)} | Time: {elapsed_time:.4f}s")
        for read_idx, pos in results:
            print(f"{read_idx}\t{pos}")
            
    except Exception as e:
        eprint(f"Error: {e}")
        sys.exit(1)

def random_access_mode(fibra_file, query_str):
    try:
        parts = query_str.split(',')
        if len(parts) != 2: raise ValueError
        read_idx, pos = int(parts[0]), int(parts[1])
    except ValueError:
        eprint("Error: Format must be -q <read_id,pos>")
        sys.exit(1)

    accessor = RandomAccessor(fibra_file)
    base = accessor.access_base(read_idx, pos)
    qual = accessor.access_quality(read_idx, pos)
    
    if base and qual:

        print(f"{read_idx}\t{pos}\t{base}\t{qual}")
    else:
        sys.exit(1)

def fetch_full_read(fibra_file, read_idx):
    accessor = RandomAccessor(fibra_file)
    read_data = accessor.get_full_read(read_idx)
    if read_data:

        print(f"@{read_data['id']}\n{read_data['sequence']}\n+\n{read_data['quality']}")
    else:
        sys.exit(1)

def batch_query_mode(fibra_file, batch_txt):
    if not os.path.exists(batch_txt):
        eprint(f"Error: Batch file not found: {batch_txt}")
        sys.exit(1)
        
    accessor = RandomAccessor(fibra_file)
    with open(batch_txt, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                try:
                    r_id, pos = int(parts[0]), int(parts[1])
                    base = accessor.access_base(r_id, pos)
                    qual = accessor.access_quality(r_id, pos)
                    if base and qual:
                        print(f"{r_id}\t{pos}\t{base}\t{qual}")
                except ValueError:
                    continue

def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('-h', '--help', action='store_true')
    parser.add_argument('-d', action='store_true')
    parser.add_argument('-i', action='store_true')
    parser.add_argument('-t', type=int, default=NUM_CORES)
    parser.add_argument('-s', type=str)
    parser.add_argument('-q', type=str)
    parser.add_argument('-f', type=int)
    parser.add_argument('-b', type=str)
    parser.add_argument('files', nargs='*')
    
    try:
        args = parser.parse_args()
    except:
        usage(1)

    if args.help or len(sys.argv) == 1:
        usage(0)

    input_file = args.files[0] if len(args.files) > 0 else None
    output_file = args.files[1] if len(args.files) > 1 else None

    if not input_file:
        usage(1)

    if args.i:
        build_index_mode(input_file, args.t)
    elif args.s:
        pattern_matching_mode(input_file, args.s.strip().upper())
    elif args.q:
        random_access_mode(input_file, args.q.strip())
    elif args.f:
        fetch_full_read(input_file, args.f)
    elif args.b:
        batch_query_mode(input_file, args.b)
    elif args.d:
        if not output_file:
            output_file = input_file.replace('.fibra', '') + '.fastq'
        eprint(f"Decompressing {os.path.basename(input_file)} using {args.t} threads...")
        decompress_fastq(input_file, output_file, args.t)
    else:
        if not output_file:
            output_file = os.path.basename(input_file).split('.')[0] + ".fibra"
        compress_mode(input_file, output_file, args.t)

if __name__ == "__main__":
    multiprocessing.freeze_support()
    main()
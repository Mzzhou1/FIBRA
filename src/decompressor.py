import os
import sys
import time
import multiprocessing
from .accessor import RandomAccessor

def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)

def _decompress_and_format_block(args):
    block_idx, accessor = args
    ids, bases, qualities = accessor.decompress_block(block_idx)
    if ids is None:
        return block_idx, None
        
    read_length = accessor.read_length
    block_text_lines = []
    
    for i, id_line in enumerate(ids):
        start = i * read_length
        end = start + read_length
        base_seq = ''.join(bases[start:end]) if bases else 'N' * read_length
        qual_seq = ''.join(qualities[start:end]) if qualities else '!' * read_length
        block_text_lines.append(f"{id_line}\n{base_seq}\n+\n{qual_seq}\n")
        
    full_block_text = "".join(block_text_lines)
    return block_idx, full_block_text

def decompress_fastq(fibra_file, output_file, threads):
    out_dir = os.path.dirname(output_file)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    
    try:
        accessor = RandomAccessor(fibra_file) 
        total_blocks = accessor.total_blocks
    except Exception as e:
        eprint(f"Error: {e}")
        sys.exit(1)

    tasks = [(i, accessor) for i in range(total_blocks)]
    start_time = time.time()
    
    with multiprocessing.Pool(processes=threads) as pool:
        results = pool.map(_decompress_and_format_block, tasks)
    
    results.sort(key=lambda x: x[0])
    
    with open(output_file, 'w') as f_out:
        for res in results:
            block_idx, block_text = res
            if block_text:
                f_out.write(block_text)
                
    elapsed = time.time() - start_time
    
    comp_size = os.path.getsize(fibra_file)
    decomp_size = os.path.getsize(output_file)
    ratio = decomp_size / comp_size if comp_size else 0
    eprint(f"File size {comp_size:10d} -> {decomp_size:10d} ({ratio:.3f}) in {elapsed:.2f}s")
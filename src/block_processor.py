import os
import re
import pickle
import brotli
from .config import BLOCK_SIZE, BROTLI_QUALITY
from .wavelet_tree import WaveletTreeBuilder
from .indexer import IndexBuilder
from .fibonacci import FibonacciEncoder

class BlockProcessor:
    ID_DELIMITERS = ['.', ' ', '_', '-', '/', '=', ':']
    
    def __init__(self, fastq_path):
        self.fastq_path = fastq_path 
        
        if not os.path.exists(self.fastq_path):
            raise FileNotFoundError(f"FASTQ文件不存在: {self.fastq_path}")
        
        self.block_size = BLOCK_SIZE
        self.read_length = self._detect_read_length()
        self.id_template = None
        self.id_variant_positions = None
        
        self._analyze_id_pattern()
    
    def _detect_read_length(self):
        with open(self.fastq_path, 'r') as f:
            f.readline() 
            seq_line = f.readline().strip()
            return len(seq_line) if seq_line else 100
    
    def _analyze_id_pattern(self):
        id_samples = []
        with open(self.fastq_path, 'r') as f:
            for _ in range(10):
                id_line = f.readline().strip()
                if not id_line: break
                id_samples.append(id_line)
                f.readline()
                f.readline()
                f.readline()
        
        if not id_samples: return
        
        delimiter_pattern = '|'.join([re.escape(d) for d in self.ID_DELIMITERS])
        pattern = f'([{delimiter_pattern}])'
        split_samples = [re.split(pattern, id_line) for id_line in id_samples]
        
        template = []
        variant_positions = []
        
        for i in range(len(split_samples[0])):
            part = split_samples[0][i]
            if part in self.ID_DELIMITERS:
                template.append(part)
                continue
                
            is_fixed = True
            for sample in split_samples[1:]:
                if i >= len(sample) or sample[i] != part:
                    is_fixed = False
                    break
            
            if is_fixed: template.append(part)
            else:
                template.append(None)
                variant_positions.append(i)
        
        self.id_template = template
        self.id_variant_positions = variant_positions
    
    def _extract_id_variants(self, id_line):
        if not self.id_template: return [id_line]
        delimiter_pattern = '|'.join([re.escape(d) for d in self.ID_DELIMITERS])
        pattern = f'([{delimiter_pattern}])'
        parts = re.split(pattern, id_line)
        
        variants = []
        for pos in self.id_variant_positions:
            if pos < len(parts): variants.append(parts[pos])
        return variants

    def split_blocks(self):

        blocks = []
        current_block = []
        with open(self.fastq_path, 'r') as f:
            while True:
                id_line = f.readline().strip()
                if not id_line: break
                seq_line = f.readline().strip()
                f.readline() 
                qual_line = f.readline().strip()
                
                id_variants = self._extract_id_variants(id_line)
                current_block.append((id_variants, seq_line, qual_line))
                
                if len(current_block) >= self.block_size:
                    blocks.append(current_block)
                    current_block = []
            
            if current_block: blocks.append(current_block)
        return blocks


def process_single_block(args):
    block_idx, block_data, id_template, variant_positions = args
    
    id_variants_list = [read[0] for read in block_data]
    bases = [read[1] for read in block_data]
    qualities = [read[2] for read in block_data]
    
    base_encoder, _ = FibonacciEncoder.encode_bases(bases)
    qual_encoder, qual_decoder = FibonacciEncoder.encode_quality_scores()
    
    base_bits = [base_encoder[base] for seq in bases for base in seq]
    base_tree = WaveletTreeBuilder.build_tree(base_bits)
    
    qual_bits = [FibonacciEncoder.GLOBAL_QUAL_ENCODER[q] for qual in qualities for q in qual]
    qual_tree = WaveletTreeBuilder.build_tree(qual_bits)
    
    base_access_index = IndexBuilder._build_access_index(base_tree) if base_tree else None
    qual_access_index = IndexBuilder._build_access_index(qual_tree) if qual_tree else None
    
    block_package = {
        'metadata': {
            'base_map': base_encoder, 
            'id_variants': id_variants_list, 
            'base_tree': base_tree.to_dict() if base_tree else None, 
            'qual_tree': qual_tree.to_dict() if qual_tree else None 
        },
        'base_access': base_access_index,
        'qual_access': qual_access_index
    }
    
    pickled_data = pickle.dumps(block_package)
    compressed_block = brotli.compress(pickled_data, quality=7, mode=brotli.MODE_GENERIC)
    
    return block_idx, compressed_block


def build_index_worker(args):
    fibra_file, block_idx = args
    from .accessor import RandomAccessor
    from .pattern_matcher import MBFIndexBuilder
    
    accessor = RandomAccessor(fibra_file)
    block_data = accessor._load_block(block_idx)
    
    pattern_index = {}
    if block_data:
        meta = block_data.get('metadata', {})
        base_tree = meta.get('base_tree_obj')
        
        if base_tree and hasattr(base_tree, 'bv') and base_tree.bv:
            csr_tuple, mbf_tuple = MBFIndexBuilder.build_index(base_tree.bv, kmer_len=16)
            if csr_tuple and mbf_tuple:
                pattern_index = {
                    'type': 'hybrid_bf_csr',
                    'heads_bytes': csr_tuple[0],
                    'flat_pos_bytes': csr_tuple[1],
                    'mbf': mbf_tuple
                }
            
    pickled_index = pickle.dumps(pattern_index, protocol=pickle.HIGHEST_PROTOCOL)
    compressed_index = brotli.compress(pickled_index, quality=4, mode=brotli.MODE_GENERIC)
    
    return block_idx, compressed_index
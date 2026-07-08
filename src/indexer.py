import os
import pickle
from .config import MINIBLOCK_SIZE

class IndexBuilder:
    @staticmethod
    def build_global_index(num_blocks, output_fibra_path):
        base_dir = os.path.dirname(output_fibra_path)
        path = os.path.join(base_dir, "global_index.bin")
        with open(path, 'wb') as f:
            pickle.dump(num_blocks, f)
        return path

    @staticmethod
    def _build_access_index(node):
        if not node or not hasattr(node, 'bv'):
            return None
        
        bv = node.bv
        n = len(bv)
        block_size = MINIBLOCK_SIZE
        num_blocks = (n + block_size - 1) // block_size
        
        access_index = {
            'Brank': [0] * num_blocks 
        }
        
        total_ones = 0
        for block_idx in range(num_blocks):
            block_start = block_idx * block_size
            access_index['Brank'][block_idx] = total_ones
            
            block_end = min(block_start + block_size, n)
            total_ones += bv[block_start:block_end].count('1')
        
        if hasattr(node, 'l') and node.l:
            access_index['l'] = IndexBuilder._build_access_index(node.l)
        if hasattr(node, 'r') and node.r:
            access_index['r'] = IndexBuilder._build_access_index(node.r)
        
        return access_index

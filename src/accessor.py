import os
import struct
import pickle
import brotli
from collections import OrderedDict
from .config import BLOCK_SIZE, MINIBLOCK_SIZE
from .wavelet_tree import WaveletTreeNode

class RandomAccessor:
    def __init__(self, fibra_file_path):
        self.fibra_path = fibra_file_path
        if not os.path.exists(self.fibra_path):
            raise FileNotFoundError(f"找不到压缩文件: {self.fibra_path}")
            
        self.file_handle = open(self.fibra_path, 'rb')
        self.block_cache = OrderedDict()
        self.cache_hits = 0
        self.cache_misses = 0
        
        from src.fibonacci import FibonacciEncoder
        _, self.global_qual_decoder = FibonacciEncoder.encode_quality_scores()
        
        self._load_global_structure()

    def __getstate__(self):
        state = self.__dict__.copy()
        if 'file_handle' in state: del state['file_handle']
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self.file_handle = open(self.fibra_path, 'rb')

    def _load_global_structure(self):
        f = self.file_handle
        f.seek(0)
        magic = f.read(8)
        if magic != b"FIBRAv01": raise ValueError("不是有效的 FIBRA 文件格式")
            
        global_info_size = struct.unpack('<Q', f.read(8))[0]
        self.global_info = pickle.loads(brotli.decompress(f.read(global_info_size)))
        
        self.read_length = self.global_info['read_length']
        self.id_template = self.global_info['id_template']
        self.variant_positions = self.global_info['variant_positions']
        self.total_blocks = self.global_info['num_blocks']
        
        f.seek(-8, os.SEEK_END)
        toc_offset = struct.unpack('<Q', f.read(8))[0]
        file_size = os.path.getsize(self.fibra_path)
        
        f.seek(toc_offset)
        self.toc = pickle.loads(brotli.decompress(f.read(file_size - toc_offset - 8)))

    def _reconstruct_id(self, variants):
        if not self.id_template: return variants[0] if variants else ""
        parts = list(self.id_template)
        for i, pos in enumerate(self.variant_positions):
            if i < len(variants) and pos < len(parts):
                parts[pos] = variants[i]
        return ''.join(parts)

    def _load_block(self, block_idx):
        if block_idx in self.block_cache:
            self.cache_hits += 1
            self.block_cache.move_to_end(block_idx)
            return self.block_cache[block_idx]
            
        self.cache_misses += 1
        if block_idx not in self.toc: return None
            
        offset, size = self.toc[block_idx]
        self.file_handle.seek(offset)
        block_data = pickle.loads(brotli.decompress(self.file_handle.read(size)))
        
        meta = block_data['metadata']
        if meta.get('base_tree'): meta['base_tree_obj'] = WaveletTreeNode.from_dict(meta['base_tree'])
        if meta.get('qual_tree'): meta['qual_tree_obj'] = WaveletTreeNode.from_dict(meta['qual_tree'])
        if 'base_map' in meta: meta['base_decoder'] = {v: k for k, v in meta['base_map'].items()}
            
        if len(self.block_cache) >= 10: self.block_cache.popitem(last=False)
        self.block_cache[block_idx] = block_data
        return block_data

    def access_base(self, read_idx, base_pos):
        block_idx = (read_idx - 1) // BLOCK_SIZE
        position_in_block = ((read_idx - 1) % BLOCK_SIZE * self.read_length) + (base_pos - 1)
        block_data = self._load_block(block_idx)
        if not block_data: return None
        meta = block_data['metadata']
        code = self._traverse_wavelet_tree(meta.get('base_tree_obj'), block_data.get('base_access'), position_in_block, meta.get('base_map', {}))
        return meta.get('base_decoder', {}).get(code, 'N')

    def access_quality(self, read_idx, pos):
        block_idx = (read_idx - 1) // BLOCK_SIZE
        position_in_block = ((read_idx - 1) % BLOCK_SIZE * self.read_length) + (pos - 1)
        block_data = self._load_block(block_idx)
        if not block_data: return None
        meta = block_data['metadata']
        code = self._traverse_wavelet_tree(meta.get('qual_tree_obj'), block_data.get('qual_access'), position_in_block, {}, is_quality=True)
        return self.global_qual_decoder.get(code, '!')

    def _traverse_wavelet_tree(self, node, access_index, position, encoder_map, current_code="", is_quality=False):
        if hasattr(node, 's') and node.s: return current_code + node.s
        bv = node.bv if hasattr(node, 'bv') else ''
        if position >= len(bv): return current_code
        bit = bv[position]
        new_code = current_code + bit
        if new_code.endswith("11"): return new_code
        if not is_quality and encoder_map and new_code in encoder_map.values(): return new_code
        
        block_idx = position // MINIBLOCK_SIZE
        ones_before_block = access_index['Brank'][block_idx] if access_index else 0
        chunk = bv[block_idx * MINIBLOCK_SIZE:position] 
        total_ones_before = ones_before_block + (chunk.count('1') if chunk else 0)
        
        if bit == '0': return self._traverse_wavelet_tree(node.l, access_index.get('l'), position - total_ones_before, encoder_map, new_code, is_quality)
        else: return self._traverse_wavelet_tree(node.r, access_index.get('r'), total_ones_before, encoder_map, new_code, is_quality)

    def get_full_read(self, read_idx):
        block_idx = (read_idx - 1) // BLOCK_SIZE
        in_block_idx = (read_idx - 1) % BLOCK_SIZE
        block_data = self._load_block(block_idx)
        if not block_data: return None
        meta = block_data['metadata']
        id_line = self._reconstruct_id(meta['id_variants'][in_block_idx])
        base_seq = "".join([self.access_base(read_idx, p) or 'N' for p in range(1, self.read_length + 1)])
        qual_seq = "".join([self.access_quality(read_idx, p) or '!' for p in range(1, self.read_length + 1)])
        return {'id': id_line, 'sequence': base_seq, 'quality': qual_seq}

    def _sequential_decode(self, root_node, total_symbols, decoder_map, is_quality=False):
        if not root_node: return []
        pointers = {}
        result = [None] * total_symbols
        fast_decoder = decoder_map if not is_quality else self.global_qual_decoder
        default_char = 'N' if not is_quality else '!'

        for i in range(total_symbols):
            node, code = root_node, ""
            while True:
                if hasattr(node, 's') and node.s: code += node.s; break
                node_id = id(node)
                ptr = pointers.get(node_id, 0)
                if ptr >= len(node.bv): break
                bit = node.bv[ptr]
                pointers[node_id] = ptr + 1
                code += bit
                if code[-2:] == "11" or (not is_quality and code in fast_decoder): break
                node = node.l if bit == '0' else node.r
                if not node: break
            result[i] = fast_decoder.get(code, default_char)
        return result

    def decompress_block(self, block_idx):
        block_data = self._load_block(block_idx)
        if not block_data: return None, None, None
        meta = block_data['metadata']
        total_positions = len(meta['id_variants']) * self.read_length
        ids = [self._reconstruct_id(v) for v in meta['id_variants']]
        bases = self._sequential_decode(meta.get('base_tree_obj'), total_positions, meta.get('base_decoder', {}), False)
        quals = self._sequential_decode(meta.get('qual_tree_obj'), total_positions, {}, True)
        return ids, bases, quals

    def __del__(self):
        if hasattr(self, 'file_handle') and self.file_handle:
            try: self.file_handle.close()
            except: pass
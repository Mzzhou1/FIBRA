import time
import array
import mmh3
from .config import BLOCK_SIZE

class DynamicBloomFilter:
    def __init__(self, n_items, num_hashes=3, bits_per_item=8):
        actual_items = max(1, min(n_items, 65536))
        self.m = max(64, int(actual_items * bits_per_item))
        self.k = num_hashes
        self.byte_arr = bytearray((self.m + 7) // 8)

    def add(self, item_id):
        h1, h2 = mmh3.hash64(item_id.to_bytes(4, 'little'))
        m = self.m
        for i in range(self.k):
            idx = (h1 + i * h2) % m
            self.byte_arr[idx >> 3] |= (1 << (idx & 7))

    def to_tuple(self):
        return (self.m, int.from_bytes(self.byte_arr, 'little'))

    @classmethod
    def from_tuple(cls, data, num_hashes=3):
        bf = cls.__new__(cls)
        bf.m = data[0]
        bf.k = num_hashes
        bf.bit_vector = data[1] 
        return bf

    def __contains__(self, item_id):
        h1, h2 = mmh3.hash64(item_id.to_bytes(4, 'little'))
        m = self.m
        bv = self.bit_vector
        for i in range(self.k):
            idx = (h1 + i * h2) % m
            if not (bv & (1 << idx)): 
                return False
        return True

class MBFIndexBuilder:
    @staticmethod
    def build_index(root_bv, kmer_len=16):
        BF_K = 16
        DICT_K = 12
        STEP = 5
        N = len(root_bv)
        
        if not root_bv or N < max(BF_K, DICT_K):
            return None, None

        unique_16mers = {root_bv[i : i + BF_K] for i in range(N - BF_K + 1)}
        
        block_bf = DynamicBloomFilter(n_items=len(unique_16mers), num_hashes=2, bits_per_item=6)
        for kmer_str in unique_16mers:
            block_bf.add(int(kmer_str, 2))

        buckets = [[] for _ in range(4096)]
        for i in range(0, N - DICT_K + 1, STEP):
            kmer_id = int(root_bv[i : i + DICT_K], 2)
            buckets[kmer_id].append(i)

        heads = array.array('I', [0] * 4097)
        flat_pos = array.array('I')
        
        current_offset = 0
        for i in range(4096):
            heads[i] = current_offset
            pos = buckets[i]
            if pos:
                deltas = [pos[0]] + [b - a for a, b in zip(pos[:-1], pos[1:])]
                flat_pos.extend(deltas)
                current_offset += len(pos)
        heads[4096] = current_offset

        return (heads.tobytes(), flat_pos.tobytes()), block_bf.to_tuple()

class PatternSearcher:
    def __init__(self, accessor, index_accessor):
        self.accessor = accessor
        self.index_accessor = index_accessor
        
        self.total_blocks = accessor.total_blocks
        self.read_length = accessor.read_length
        self.BLOCK_SIZE = BLOCK_SIZE
        self.BF_K = 16
        self.DICT_K = 12
        self.STEP = 5
        self.min_query = 16

    def search(self, query_seq):
        query_seq = query_seq.upper()
        if len(query_seq) < self.min_query:
            print(f"提示: 查询序列长度必须 >= {self.min_query} bp。")
            return [], 0.0

        all_results = []
        start_time = time.perf_counter()

        for block_idx in range(self.total_blocks):
            block_results = self._search_in_block(block_idx, query_seq)
            all_results.extend(block_results)

        total_time = time.perf_counter() - start_time
        return all_results, total_time

    def _search_in_block(self, block_idx, query_seq):
        pattern_index = self.index_accessor.get_block_index(block_idx)
        if not pattern_index: return []
            
        bf_tuple = pattern_index.get('mbf')
        heads_bytes = pattern_index.get('heads_bytes')
        flat_pos_bytes = pattern_index.get('flat_pos_bytes')
        
        if not bf_tuple or not heads_bytes:
            return []

        block_data = self.accessor._load_block(block_idx)
        if not block_data:
            return []
        
        meta = block_data['metadata']
        base_map = meta.get('base_map', {})
        root_bv = meta['base_tree_obj'].bv if meta.get('base_tree_obj') else ""
            
        query_bits = ""
        for base in query_seq:
            if base not in base_map: return [] 
            query_bits += base_map[base][0]
        
        block_bf = DynamicBloomFilter.from_tuple(bf_tuple, num_hashes=2)
        query_kmer_id = int(query_bits[:self.BF_K], 2)
        if query_kmer_id not in block_bf:
            return []  
        
        heads = array.array('I')
        heads.frombytes(heads_bytes)
        flat_pos = array.array('I')
        flat_pos.frombytes(flat_pos_bytes)
        
        survivors = set()
        for i in range(len(query_bits) - self.DICT_K + 1):
            kmer_id = int(query_bits[i : i + self.DICT_K], 2)
            start_idx = heads[kmer_id]
            end_idx = heads[kmer_id + 1]
            
            if start_idx < end_idx:
                deltas = flat_pos[start_idx:end_idx]
                p_abs = 0
                for delta in deltas:
                    p_abs += delta
                    start_pos = p_abs - i
                    if start_pos >= 0:
                        survivors.add(start_pos)
        
        final_results = []
        for start_pos in survivors:
            end_pos = start_pos + len(query_seq) - 1
            if start_pos // self.read_length != end_pos // self.read_length:
                continue
            
            if root_bv:
                actual_bits = root_bv[start_pos : start_pos + len(query_bits)]
                if actual_bits != query_bits: continue 
            
            read_idx_in_block = start_pos // self.read_length
            global_read_idx = (block_idx * self.BLOCK_SIZE) + read_idx_in_block + 1
            base_pos_start = (start_pos % self.read_length) + 1

            verified = True
            for i_pos, expected_base in enumerate(query_seq):
                actual_base = self.accessor.access_base(global_read_idx, base_pos_start + i_pos)
                if actual_base != expected_base:
                    verified = False
                    break
            
            if verified:
                final_results.append((global_read_idx, base_pos_start))

        return final_results
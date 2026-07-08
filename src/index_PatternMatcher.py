import os
import struct
import pickle
import brotli
from collections import OrderedDict
from .config import BLOCK_SIZE

class IndexAccessor:
    
    def __init__(self, index_file_path):
        self.index_path = index_file_path
        if not os.path.exists(self.index_path):
            raise FileNotFoundError(f"找不到索引文件: {self.index_path}")
            
        self.file_handle = open(self.index_path, 'rb')
        self.index_cache = OrderedDict()
        
        self._load_index_structure()
    
    def __del__(self):
        if hasattr(self, 'file_handle') and self.file_handle:
            try:
                self.file_handle.close()
            except:
                pass
    
    def _load_index_structure(self):
        f = self.file_handle
        f.seek(0)
        magic = f.read(7)
        if magic != b"FIDXv01":
            raise ValueError("不是有效的 FIBRA 索引文件格式")
        
        global_info_size = struct.unpack('<Q', f.read(8))[0]
        compressed_global_info = f.read(global_info_size)
        self.global_info = pickle.loads(brotli.decompress(compressed_global_info))
        
        self.read_length = self.global_info['read_length']
        self.total_blocks = self.global_info['num_blocks']
        
        f.seek(-8, os.SEEK_END)
        toc_offset = struct.unpack('<Q', f.read(8))[0]
        file_size = os.path.getsize(self.index_path)
        
        f.seek(toc_offset)
        compressed_toc = f.read(file_size - toc_offset - 8)
        self.toc = pickle.loads(brotli.decompress(compressed_toc))
    
    def get_block_index(self, block_idx):
        if block_idx in self.index_cache:
            self.index_cache.move_to_end(block_idx)
            return self.index_cache[block_idx]
        
        if block_idx not in self.toc:
            return None
        
        offset, size = self.toc[block_idx]
        self.file_handle.seek(offset)
        compressed_data = self.file_handle.read(size)
        index_data = pickle.loads(brotli.decompress(compressed_data))
        
        if len(self.index_cache) >= 20:
            self.index_cache.popitem(last=False)
        self.index_cache[block_idx] = index_data
        
        return index_data
    
    def has_index_for_block(self, block_idx):
        return block_idx in self.toc
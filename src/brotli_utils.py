import brotli
import pickle
import os
import re
from .config import BROTLI_QUALITY, BROTLI_LGWIN, BROTLI_MODE, BROTLI_LGBLOCK

class BrotliUtils:
    FILE_TYPE_PATTERNS = {
        "metadata": re.compile(r"metadata_\d+\.bin$"),
        "index": re.compile(r"(global_index|block_index|node_index|access_index)"),
        "read_length": re.compile(r"read_length\.bin$")
    }
    
    COMPRESSION_PROFILES = {
        "metadata": {
            "quality": 8, 
            "lgwin": 22, 
            "mode": "text",  
            "lgblock": 24   
        },
        "index": {
            "quality": 5,    
            "lgwin": 20,       
            "mode": "generic",  
            "lgblock": 0    
        },
        "default": {
            "quality": BROTLI_QUALITY,
            "lgwin": BROTLI_LGWIN,
            "mode": BROTLI_MODE,
            "lgblock": BROTLI_LGBLOCK
        }
    }

    @staticmethod
    def _detect_file_type(file_path):
        filename = os.path.basename(file_path)
        
        for file_type, pattern in BrotliUtils.FILE_TYPE_PATTERNS.items():
            if pattern.search(filename):
                return file_type
        return "default"

    @staticmethod
    def compress_file(file_path, quality=None, lgwin=None, mode=None, lgblock=None):
        file_type = BrotliUtils._detect_file_type(file_path)
        profile = BrotliUtils.COMPRESSION_PROFILES.get(file_type, 
                     BrotliUtils.COMPRESSION_PROFILES["default"])
        
        quality = quality if quality is not None else profile["quality"]
        lgwin = lgwin if lgwin is not None else profile["lgwin"]
        mode_str = mode if mode is not None else profile["mode"]
        lgblock = lgblock if lgblock is not None else profile["lgblock"]
        
        MODE_MAP = {
            "generic": brotli.MODE_GENERIC,
            "text": brotli.MODE_TEXT,
            "font": brotli.MODE_FONT
        }
        mode_val = MODE_MAP.get(mode_str.lower(), brotli.MODE_GENERIC)
        
        with open(file_path, 'rb') as f:
            data = f.read()
        
        if file_type == "metadata":
            compressor = brotli.Compressor(
                quality=quality,
                lgwin=lgwin,
                mode=mode_val,
                lgblock=lgblock
            )
            compressed_data = compressor.process(data)
            compressed_data += compressor.finish()
        else:
            compressed_data = brotli.compress(
                data,
                quality=quality,
                lgwin=lgwin,
                mode=mode_val,
                lgblock=lgblock
            )
        
        compressed_path = file_path + '.br'
        with open(compressed_path, 'wb') as f:
            f.write(compressed_data)
        
        os.remove(file_path)
        return compressed_path

    @staticmethod
    def decompress_file(compressed_path):
        if not compressed_path.endswith('.br'):
            raise ValueError("文件必须以 .br 结尾")
        
        output_path = compressed_path[:-3]
        
        with open(compressed_path, 'rb') as f:
            compressed_data = f.read()
        
        data = brotli.decompress(compressed_data)
        
        with open(output_path, 'wb') as f:
            f.write(data)
        
        return output_path

    @staticmethod
    def load_compressed_pickle(compressed_path):
        if not compressed_path.endswith('.br'):
            compressed_path += '.br'
        
        with open(compressed_path, 'rb') as f:
            compressed_data = f.read()
        
        try:
            decompressed_data = brotli.decompress(compressed_data)
            return pickle.loads(decompressed_data)
        except (brotli.error, pickle.UnpicklingError) as e:
            try:
                temp_file = compressed_path[:-3] if compressed_path.endswith('.br') else compressed_path
                with open(temp_file, 'wb') as f:
                    f.write(compressed_data)
                return BrotliUtils.decompress_file(temp_file)
            except:
                raise IOError(f"解压失败: {e}")

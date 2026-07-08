from .config import MINIBLOCK_SIZE

class WaveletTreeNode:
    def __init__(self, bv, s=None):
        self.bv = bv
        self.l = None
        self.r = None
        self.s = s
    
    def to_dict(self):
        return {
            'bv': self.bv,
            's': self.s,
            'l': self.l.to_dict() if self.l else None,
            'r': self.r.to_dict() if self.r else None
        }
    
    @classmethod
    def from_dict(cls, data):
        if not data:
            return None
        
        node = cls(data['bv'], data.get('s'))
        if data.get('l'):
            node.l = cls.from_dict(data['l'])
        if data.get('r'):
            node.r = cls.from_dict(data['r'])
        return node

class WaveletTreeBuilder:
    @staticmethod
    def build_tree(bit_sequences):
        if not bit_sequences:
            return None

        if len(bit_sequences) > 0 and all(seq.endswith("011") for seq in bit_sequences):
            prefixes = [seq[:-3] for seq in bit_sequences]
            
            node = WaveletTreeNode('', s="011") 
            
            if any(len(seq) > 0 for seq in prefixes):
                node.l = WaveletTreeBuilder.build_tree(prefixes)
            return node

        root_bits = [seq[0] if len(seq) > 0 else '0' for seq in bit_sequences]
        root = WaveletTreeNode(''.join(root_bits))
        
        l_sequences = []
        r_sequences = []
        
        for seq in bit_sequences:
            if len(seq) > 1:
                if seq[0] == '0':
                    l_sequences.append(seq[1:])
                else:
                    r_sequences.append(seq[1:])
        
        if l_sequences:
            root.l = WaveletTreeBuilder.build_tree(l_sequences)
        if r_sequences:
            root.r = WaveletTreeBuilder.build_tree(r_sequences)
        
        return root

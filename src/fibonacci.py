class FibonacciEncoder:
    FIB_SEQ = [1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144]
    GLOBAL_QUAL_ENCODER = None
    GLOBAL_QUAL_DECODER = None
    
    @staticmethod
    def encode_bases(sequences):
        freq = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'N': 0}
        
        for seq in sequences:
            for base in seq:
                if base not in freq:
                    base = 'N'
                freq[base] += 1
        
        sorted_bases = sorted(
            [(b, f) for b, f in freq.items() if b != 'N'],
            key=lambda x: x[1],
            reverse=True
        )
        
        encoding_map = {
            sorted_bases[0][0]: "11",       
            sorted_bases[1][0]: "011",      
            sorted_bases[2][0]: "0011",     
            sorted_bases[3][0]: "1011",     
            'N': "00011"                    
        }
        
        decoder_map = {code: base for base, code in encoding_map.items()}
        return encoding_map, decoder_map
    
    @staticmethod
    def init_global_quality_encoder():
        if FibonacciEncoder.GLOBAL_QUAL_ENCODER is None:
            encoder = {}
            decoder = {}
            
            for ascii_val in range(33, 127):
                q_char = chr(ascii_val)
                q_val = ascii_val - 32
                
                encoding = ""
                temp = q_val
                for fib in reversed(FibonacciEncoder.FIB_SEQ):
                    if temp >= fib:
                        encoding += "1"
                        temp -= fib
                    else:
                        encoding += "0"
                encoding += "1"
                
                encoder[q_char] = encoding
                decoder[encoding] = q_char
            
            FibonacciEncoder.GLOBAL_QUAL_ENCODER = encoder
            FibonacciEncoder.GLOBAL_QUAL_DECODER = decoder
        
        return FibonacciEncoder.GLOBAL_QUAL_ENCODER, FibonacciEncoder.GLOBAL_QUAL_DECODER
    
    @staticmethod
    def encode_quality_scores():
        if FibonacciEncoder.GLOBAL_QUAL_ENCODER is None:
            FibonacciEncoder.init_global_quality_encoder()
        return FibonacciEncoder.GLOBAL_QUAL_ENCODER, FibonacciEncoder.GLOBAL_QUAL_DECODER

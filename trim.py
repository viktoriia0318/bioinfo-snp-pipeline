from fastq_io import FastqRead, phred_score

def trim_read(read:FastqRead, min_q:int=20, min_length:int=30)-> FastqRead | None:
    qs = phred_score(read.qual)
    cut = len(qs)

    while cut > 0 and qs[cut-1] < min_q:
        cut -= 1
    
    if cut < min_length:
        return None
    
    return FastqRead(name=read.name, seq=read.seq[:cut], qual=read.qual[:cut])

def trim_reads(reads:list[FastqRead], min_q:int=20, min_length:int=30)-> list[FastqRead] :
    out = []
    for r in reads:
        t = trim_read(r, min_q=min_q, min_length=min_length)
        if t is not None:
            out.append(t)
    return out
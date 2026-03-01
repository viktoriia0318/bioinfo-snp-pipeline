from dataclasses import dataclass
from collections import Counter
from align import Alignment

@dataclass
class Variant:
    pos: int
    ref: str
    alt: str
    depth: int
    alt_count: int
    alt_freq: float

def build_pileup(ref: str, alns: list[Alignment]) -> list[Counter]:
    pileup = [Counter() for _ in ref] 
    #Counter({'A':5, 'G':12, ...}, {'A':2, "C":4...},...)
    #           position 0          position 1 ...
    for a in alns:
        for i, base in enumerate(a.read_seq):
            ref_pos = a.ref_start + i
            if 0 <= ref_pos < len(ref):
                pileup[ref_pos][base]+=1
    return pileup

def call_snps(
    ref:str, 
    pileup:list[Counter], 
    min_depth:int=10,
    min_alt_freq:float=0.7) -> list[Variant]:
#min_depth: how many reads cover a specific position in the reference
#ex. reference: A C G T A C G
#    read1:         G T A G
#    read2:       C G T A G
#    read3:       A G T A G
#   3 reads overlap at position 2
    vars=[]
    for pos, counts in enumerate(pileup):
        depth = sum(counts.values())
        if depth < min_depth:
            continue
        ref_base = ref[pos]
        alt_base, alt_count = None, 0
        for b, c in counts.items():
            if b != ref_base and c > alt_count:
                alt_base, alt_count = b, c
            if alt_base is None:
                continue
            alt_freq = alt_count / depth
            if alt_freq >= min_alt_req:
                variant = Variant(
                    pos=pos, 
                    ref=ref_base, 
                    alt=alt_base,
                    depth=depth,
                    alt_count=alt_count,
                    alt_freq=alt_freq)
                vars.append(variant)
        return vars 
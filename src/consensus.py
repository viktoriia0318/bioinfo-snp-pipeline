from collections import Counter
from variant_call import Variant
def apply_variants(ref:str, variants:list[Variant])-> str:
    seq = list(ref)
    for v in variants:
        seq[v.pos] = v.alt
    return "".join(seq)

    
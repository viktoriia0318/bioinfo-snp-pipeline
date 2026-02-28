from dataclasses import dataclass
from fastq_io import FastqRead

@dataclass
class Alignment:
    read_name: str
    ref_start: int
    mismatches: int
    read_seq: str


def best_hamming_alignment(
    ref: str,
    read: FastqRead,
    max_mismatches: int = 6
) -> Alignment | None:

    seq = read.seq
    seq_length = len(seq)
    best = None

    for start in range(0, len(ref) - seq_length + 1):
        window = ref[start:start + seq_length]

        mm = sum(1 for a, b in zip(seq, window) if a != b)

        if best is None or mm < best.mismatches:
            best = Alignment(
                read_name=read.name,
                ref_start=start,
                mismatches=mm,
                read_seq=seq
            )

    if best is None or best.mismatches > max_mismatches:
        return None

    return best


def align_reads(
    ref: str,
    reads: list[FastqRead],
    max_mismatches: int = 6
) -> list[Alignment]:

    alns = []

    for r in reads:
        b = best_hamming_alignment(ref, r, max_mismatches=max_mismatches)
        if b is not None:
            alns.append(b)

    return alns
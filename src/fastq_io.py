from dataclasses import dataclass
from pathlib import Path
from typing import Iterator


@dataclass
class FastqRead:
    name: str
    seq: str
    qual: str


def read_fastq(path: Path) -> Iterator[FastqRead]:
    with path.open("r", encoding="utf-8") as f:
        while True:
            name = f.readline().rstrip()
            if not name:
                break

            seq = f.readline().rstrip()
            plus = f.readline().rstrip()
            qual = f.readline().rstrip()

            if not name.startswith("@") or not plus.startswith("+"):
                raise ValueError("Invalid FASTQ format")

            if len(seq) != len(qual):
                raise ValueError("Length of sequence and quality differ")

            yield FastqRead(name=name[1:], seq=seq, qual=qual)


def phred_score(qual: str) -> list[int]:
    return [ord(c) - 33 for c in qual]


# Example usage
#path = Path("fastq.txt")

#for read in read_fastq(path):
   # print(phred_scores(read.qual))
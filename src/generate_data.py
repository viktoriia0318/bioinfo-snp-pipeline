import random
from pathlib import Path

DNA = "ACGT"

def random_dna(n:int) -> str:
    return ''.join(random.choice(DNA) for _ in range(n))
  

#insert random mutation
def introduce_snps(dna:str, mutation: dict[int:str]) ->str:
    dna_list = list(dna)
    for pos, nuc in mutation.items():
        dna_list[pos] = nuc
    return ''.join(dna_list)


def phred_char(q: int) -> str:
    # Sanger FASTQ: ASCII = Q + 33
    return chr(q + 33)



#simulate sequester
def simulate_reads(
    template: str,
    n_reads: int = 400,
    read_len: int = 60,
    error_rate: float = 0.01,
    lowq_tail: int = 10
):
    reads = []
    L = len(template)

    for i in range(n_reads):
        start = random.randint(0, L-read_len)
        seq = list(template)[start: start+read_len]

        quals = []

        for j in range(read_len):
            if j >= read_len-lowq_tail:
                q = random.randint(10, 20)
            else:
                q = random.randint(30, 40)
            effective_error = error_rate * (2.5 if q <= 20 else 1)
            if random.random() < effective_error:
                original = seq[j]
                seq[j] = random.choice([b for b in DNA if b != original])
            quals.append(q)
        reads.append((
            f"read_{i}_start_{start}",
            "".join(seq),
            "".join(phred_char(q) for q in quals),
        ))
    return reads

def write_fastq(path: Path, reads) -> None:
    with path.open("w", encoding="utf-8") as f:
        for name, seq, qual in reads:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")



#seq = random_dna(800)
#res = simulate_reads(seq)
#path = Path('fastq.fastq')
#write_fastq(path, res)



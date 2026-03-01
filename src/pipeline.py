import json
from pathlib import Path
from generate_data import write_fastq, simulate_reads, random_dna, introduce_snps

from fastq_io import read_fastq
from qc import qc_report, qc_to_text
from trim import trim_reads
from align import align_reads
from variant_call import build_pileup, call_snps
from consensus import apply_variants

def write_variants_tsv(path: Path, variants):
    lines = ["pos_0based\tpos_1based\tref\talt\tdepth\talt_count\talt_freq"]
    for v in variants:
        lines.append(f"{v.pos}\t{v.pos+1}\t{v.ref}\t{v.alt}\t{v.depth}\t{v.alt_count}\t{v.alt_freq:.3f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")

def main():
    data_dir = Path("data")
    res_dir = Path("results")
    res_dir.mkdir(exist_ok=True)

    #generate data
    ref = random_dna(800)
    snps = {120: "T",
            251: "A",
            613: "C",
            750: "T" }
    sample = introduce_snps(ref, snps)
    reads = simulate_reads(sample)
    write_fastq(data_dir / "reads.fastq", reads)

    #read data
    fastq = list(read_fastq(data_dir / "reads.fastq"))

    

    
    


    



    # QC до trimming
    qc1 = qc_report(fastq)
    (res_dir / "qc_before.txt").write_text(qc_to_text(qc1), encoding="utf-8")

    # trimming
    trimmed = trim_reads(fastq, min_q=20, min_length=30)
    qc2 = qc_report(trimmed)
    (res_dir / "qc_after.txt").write_text(qc_to_text(qc2), encoding="utf-8")

    # alignment
    alns = align_reads(ref, trimmed, max_mismatches=6)
    (res_dir / "alignment_stats.json").write_text(
        json.dumps({
            "reads_total": len(reads),
            "reads_trimmed": len(trimmed),
            "reads_aligned": len(alns),
        }, indent=2),
        encoding="utf-8"
    )

    # variants
    pile = build_pileup(ref, alns)
    vars_ = call_snps(ref, pile, min_depth=10, min_alt_freq=0.7)
    write_variants_tsv(res_dir / "variants.tsv", vars_)

    # consensus
    cons = apply_variants(ref, vars_)
    (res_dir / "consensus.fasta").write_text(">consensus\n" + cons + "\n", encoding="utf-8")

    print("Done. See results/")

if __name__ == "__main__":
    main()
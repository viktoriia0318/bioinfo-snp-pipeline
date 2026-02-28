from dataclasses import dataclass
import numpy as np
from .fastq_io import FastqRead, phred_scores


@dataclass
class QCReport:
    n_reads: int
    mean_len: float
    gc_percent: float
    mean_qual: float
    mean_qual_by_pos: list[float]

    @staticmethod
    def gc_content(seq: str) -> float:
        if not seq:
            return 0.0
        gc = sum(1 for b in seq if b in {"G", "C"})
        return 100 * gc / len(seq)

    @staticmethod
    def gc_report(reads: list[FastqRead]) -> "QCReport":
        n = len(reads)
        lengths = np.array([len(r.seq) for r in reads], dtype=float)

        all_seq = "".join(r.seq for r in reads)
        gc = QCReport.gc_content(all_seq) if all_seq else 0.0

        all_q = []
        max_len = int(lengths.max()) if n else 0
        per_pos = [[] for _ in range(max_len)]

        for r in reads:
            qs = phred_scores(r.qual)
            all_q.extend(qs)
            for i, q in enumerate(qs):
                per_pos[i].append(q)

        mean_q = float(np.mean(all_q)) if all_q else 0.0
        mean_q_by_pos = [
            float(np.mean(p)) if p else 0.0
            for p in per_pos
        ]

        return QCReport(
            n_reads=n,
            mean_len=float(lengths.mean()) if n else 0.0,
            gc_percent=gc,
            mean_qual=mean_q,
            mean_qual_by_pos=mean_q_by_pos,
        )

    @staticmethod
    def qc_to_text(rep: "QCReport") -> str:
        head = [
            f"Reads: {rep.n_reads}",
            f"Mean length: {rep.mean_len:.2f}",
            f"GC%: {rep.gc_percent:.2f}",
            f"Mean Q: {rep.mean_qual:.2f}",
            "Mean Q by position (first 20): "
            + ", ".join(f"{q:.1f}" for q in rep.mean_qual_by_pos[:20]),
        ]
        return "\n".join(head) + "\n"
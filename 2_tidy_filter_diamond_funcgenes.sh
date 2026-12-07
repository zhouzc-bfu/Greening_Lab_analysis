## 本脚本为根据各标记蛋白对比阈值对上一步比对结果进行筛选与丰度计数
#!/usr/bin/env bash
set -euo pipefail

python3 - "${1:-S001}" <<'PY'
import csv
import sys
from collections import Counter
from pathlib import Path

sample = sys.argv[1]
out = Path("results/diamond") / sample
cutoffs = {
    "PsaA": 80, "HbsT": 75, "PrmA": 70,
    **dict.fromkeys("PsbA IsoA AtpA YgfK ARO".split(), 70),
    **dict.fromkeys("CoxL MmoA MmoX AmoA NxrA RbcL NuoF FeFe".split(), 60),
}
pending_markers = set("AcrA HmoA PxmA TmoA DmpN BmoX EtnC ZmoA SmoX".split())

references = {}
with Path("database/greening_markers.tsv").open(encoding="utf-8-sig", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        ref_id = row["reference_id"]
        if ref_id in references:
            raise ValueError(f"Duplicate reference ID: {ref_id}")
        references[ref_id] = (row["marker"], row["subtype"], int(row["length_aa"]))

counts = {mate: Counter() for mate in (1, 2)}
qc = {mate: Counter() for mate in (1, 2)}
pending = Counter()
for mate in (1, 2):
    path = out / f"R{mate}.hits.tsv"
    seen = set()
    with path.open(encoding="utf-8", newline="") as handle:
        for line, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(row) != 7:
                raise ValueError(f"{path}:{line}: expected 7 columns")
            query, ref_id, identity, length, *_ = row
            if query in seen or ref_id not in references:
                raise ValueError(f"{path}:{line}: duplicate query or unknown reference")
            seen.add(query)
            marker, subtype, _ = references[ref_id]
            qc[mate]["input_hits"] += 1
            cutoff = 60 if marker == "NiFe" and subtype.startswith("4") else cutoffs.get(marker, 50)
            if int(length) < 40:
                qc[mate]["below_40aa"] += 1
            elif marker in pending_markers:
                qc[mate]["threshold_pending"] += 1
                pending[marker, mate] += 1
            elif float(identity) < cutoff:
                qc[mate]["below_identity_cutoff"] += 1
            else:
                counts[mate][ref_id] += 1
                qc[mate]["passed"] += 1

def write_table(filename, header, rows):
    with (out / filename).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)

reference_rows = []
marker_counts = Counter()
for ref_id in sorted(counts[1].keys() | counts[2].keys()):
    marker, subtype, length = references[ref_id]
    n1, n2 = counts[1][ref_id], counts[2][ref_id]
    reference_rows.append((sample, ref_id, marker, subtype, length, n1, n2, n1 + n2))
    marker_counts[marker, subtype, 1] += n1
    marker_counts[marker, subtype, 2] += n2

marker_rows = []
for marker, subtype in sorted({(marker, subtype) for marker, subtype, _ in marker_counts}):
    n1, n2 = marker_counts[marker, subtype, 1], marker_counts[marker, subtype, 2]
    marker_rows.append((sample, marker, subtype, n1, n2, n1 + n2))

write_table("filtered_counts_by_reference.tsv",
            "sample_id reference_id marker subtype length_aa r1_reads r2_reads total_reads".split(),
            reference_rows)
write_table("filtered_counts_by_marker.tsv",
            "sample_id marker subtype r1_reads r2_reads total_reads".split(), marker_rows)
status = ("input_hits", "below_40aa", "below_identity_cutoff", "threshold_pending", "passed")
write_table("filter_qc.tsv", ("sample_id", "mate", *status),
            [(sample, f"R{mate}", *(qc[mate][key] for key in status)) for mate in (1, 2)])
print(f"{sample} passed reads: {sum(qc[mate]['passed'] for mate in (1, 2)):,}")
print(f"Pending hits by marker and mate: {dict(pending)}")
PY

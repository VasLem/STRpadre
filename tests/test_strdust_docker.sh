#!/usr/bin/env bash
set -euo pipefail

# Build with: bash containers/build.sh --local strdust
image=${1:-local/strpadre-strdust:0.20.0}
docker run --rm -i --user 0:0 -w /tmp "$image" bash -eu <<'BASH'
python - <<'PY'
from pathlib import Path
import random
import pysam

rng = random.Random(301)
seqs = {
    f"chr{i}": "".join(rng.choices("ACGT", k=6000))
    + "CAG" * (20 * 2 ** (i % 4))
    + "".join(rng.choices("ACGT", k=6000))
    for i in range(1, 129)
}
Path("ref.fa").write_text("".join(f">{chrom}\n{seq}\n" for chrom, seq in seqs.items()))
pysam.faidx("ref.fa")
Path("loci.bed").write_text("".join(
    f"{chrom}\t6000\t{len(seq) - 6000}\n" for chrom, seq in seqs.items()
))
header = {"HD": {"VN": "1.6", "SO": "coordinate"},
          "SQ": [{"SN": chrom, "LN": len(seq)} for chrom, seq in seqs.items()]}
with pysam.AlignmentFile("reads.bam", "wb", header=header) as bam:
    for tid, (chrom, seq) in enumerate(seqs.items()):
        for i in range(12 * (1 + tid % 4)):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"{chrom}-read{i}"
            read.query_sequence = seq[1000:6030] + "CAG" * (2 + i % 2) + seq[6030:-1000]
            read.reference_id, read.reference_start, read.mapping_quality = tid, 1000, 60
            read.cigarstring = f"5030M{6 + i % 2 * 3}I{len(seq) - 7030}M"
            read.query_qualities = [40] * len(read.query_sequence)
            bam.write(read)
pysam.index("reads.bam")
PY

# Both parallel output paths hold a reader while Ward starts nested Rayon work.
# Repetition exercises the scheduling-dependent reentrancy failure.
for mode in unsorted sorted; do
  for attempt in 1 2 3; do
    flags=()
    [[ "$mode" == sorted ]] && flags+=(--sorted)
    STRdust --region-file loci.bed --sample S1 --threads 4 --minlen 1 --support 3 \
      --consensus-reads 20 --max-number-reads 60 --max-locus 100000 \
      --unphased --phasing ward --find-outliers "${flags[@]}" ref.fa reads.bam > calls.vcf
    python - <<'PY'
import pysam

with pysam.VariantFile("calls.vcf") as vcf:
    records = list(vcf)
assert len(records) == 128
assert len({record.contig for record in records}) == 128
for record in records:
    sample = record.samples["S1"]
    assert None not in sample["GT"], str(record)
    length = record.stop - record.start
    assert sorted(sample["FRB"]) == [length + 6, length + 9], str(record)
PY
  done
done
BASH

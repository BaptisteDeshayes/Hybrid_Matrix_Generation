import os
import re
from collections import defaultdict

LP_DIR = "pricing_test"
N_BUCKETS = 8   # nombre de jobs SLURM

pattern = re.compile(r"block_(\d+)_it_(\d+)")

blocks = defaultdict(list)

for f in sorted(os.listdir(LP_DIR)):
    if not f.endswith(".lp"):
        continue
    m = pattern.search(f)
    if m:
        block = int(m.group(1))
        blocks[block].append(os.path.join(LP_DIR, f))

# Répartition round-robin
buckets = [[] for _ in range(N_BUCKETS)]
b = 0
for block in sorted(blocks):
    for lp in blocks[block]:
        buckets[b % N_BUCKETS].append(lp)
        b += 1

os.makedirs("buckets", exist_ok=True)
for i, bucket in enumerate(buckets):
    with open(f"buckets/bucket_{i}.txt", "w") as f:
        for lp in bucket:
            f.write(lp + "\n")

print(f"{N_BUCKETS} buckets créés.")

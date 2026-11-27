import math
import os
import matplotlib.pyplot as plt

fasta_path = os.path.expanduser(r"~\Desktop\bioinfo\lab9\sequence.fasta")

with open(fasta_path, "r") as f:
    lines = [line.strip().upper() for line in f if not line.startswith(">") and line.strip()]

genome = "".join(lines)[1000:6000]

examples = [
    "GAGGTAAAC",
    "TCCGTAAGT",
    "CAGGTTGGA",
    "ACAGTCAGT",
    "TAGGTCATT",
    "TAGGTACTG",
    "ATGGTAACT",
    "CAGGTATAC",
    "TGTGTGAGT",
    "AAGGTAAGT",
]

nucleotides = ["A", "C", "G", "T"]
motif_len = len(examples[0])
num_examples = len(examples)

string_matrix = [list(seq) for seq in examples]

count_matrix = {nuc: [0] * motif_len for nuc in nucleotides}
for col in range(motif_len):
    for row in range(num_examples):
        nuc = string_matrix[row][col]
        if nuc in count_matrix:
            count_matrix[nuc][col] += 1

prob_matrix = {nuc: [0.0] * motif_len for nuc in nucleotides}
log_likelihood_matrix = {nuc: [0.0] * motif_len for nuc in nucleotides}

for nuc in nucleotides:
    for col in range(motif_len):
        p = count_matrix[nuc][col] / num_examples
        if p == 0.0:
            p = 0.00001
        prob_matrix[nuc][col] = p
        log_likelihood_matrix[nuc][col] = math.log(p / 0.25)

window_scores = []
window_positions = []
window_seqs = []

for i in range(len(genome) - motif_len + 1):
    window = genome[i : i + motif_len]
    score = 0.0
    valid = True
    for j, ch in enumerate(window):
        if ch not in log_likelihood_matrix:
            valid = False
            break
        score += log_likelihood_matrix[ch][j]
    if valid:
        window_positions.append(i)
        window_scores.append(score)
        window_seqs.append(window)

top_hits = sorted(
    zip(window_scores, window_positions, window_seqs),
    key=lambda x: x[0],
    reverse=True,
)[:10]

print("Top 10 scoring windows:")
for rank, (score, pos, seq) in enumerate(top_hits, start=1):
    print(f"{rank}. Position: {pos+1000} | Score: {score:.4f} | Sequence: {seq}")

plt.figure(figsize=(12, 5))
plt.plot(window_positions, window_scores, linewidth=1.2)
plt.title("Log-Likelihood Scores Across Sliding Windows 1000-6000 of Genome")
plt.xlabel("Genome Position")
plt.ylabel("Log-Likelihood Score")
plt.grid(True)
plt.tight_layout()
plt.show()
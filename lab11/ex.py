import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

S = "AABCAAAEABBCAEAECDADDBCACCADECABBBCE"
states = ["A", "B", "C", "D", "E"]
idx = {s: i for i, s in enumerate(states)}

counts = np.zeros((len(states), len(states)), dtype=int)
for cur, nxt in zip(S[:-1], S[1:]):
    if cur in idx and nxt in idx:
        counts[idx[cur], idx[nxt]] += 1

probs = np.zeros((len(states), len(states)), dtype=float)
for i in range(len(states)):
    row_sum = counts[i].sum()
    if row_sum > 0:
        probs[i] = counts[i] / row_sum

df = pd.DataFrame(probs, index=states, columns=states)
df.insert(0, "", states)
print(df.to_string(index=False))

steps = 15 #could use less, as i can see, from around step 7 the values converge in all charts
t = np.arange(steps + 1)

fig, axes = plt.subplots(2, 3, figsize=(15, 8))
axes = axes.flatten()

for i, start_state in enumerate(states):
    v = np.zeros(len(states), dtype=float)
    v[idx[start_state]] = 1.0
    traj = np.zeros((steps + 1, len(states)), dtype=float)
    traj[0] = v
    for step in range(1, steps + 1):
        v = v @ probs
        traj[step] = v

    ax = axes[i]
    for j, s in enumerate(states):
        ax.plot(t, traj[:, j], marker="o", markersize=3, label=s)
    ax.set_title(f"Initial State = {start_state}")
    ax.set_xlabel("Step")
    ax.set_ylabel("Probability")
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, linestyle="--", alpha=0.4)
    ax.legend(loc="best", fontsize=8)

axes[-1].axis("off")
plt.tight_layout()
plt.show()
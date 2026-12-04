import numpy as np
import pandas as pd

base = ["A", "C", "G", "T"]
id = {b: i for i, b in enumerate(base)}


def transition_matrix(seq: str) -> pd.DataFrame:
    seq = seq.upper()
    pair_counts = np.zeros((4, 4), dtype=float)
    base_counts = np.zeros(4, dtype=float)

    for i in range(len(seq) - 1):
        curr_b, next_b = seq[i], seq[i + 1]
        if curr_b in id and next_b in id:
            r, c = id[curr_b], id[next_b]
            pair_counts[r, c] += 1.0
            base_counts[r] += 1.0

    probs = np.divide(
        pair_counts,
        base_counts[:, None],
        out=np.zeros_like(pair_counts),
        where=base_counts[:, None] > 0,
    )
    return pd.DataFrame(probs, index=base, columns=base)


def log_likelihood_matrix(observed: pd.DataFrame, expected: pd.DataFrame, eps: float = 1e-18) -> pd.DataFrame:
    obs_vals = np.where(observed.to_numpy(dtype=float) == 0.0, eps, observed.to_numpy(dtype=float))
    exp_vals = np.where(expected.to_numpy(dtype=float) == 0.0, eps, expected.to_numpy(dtype=float))

    llm = np.log2(obs_vals / exp_vals)
    return pd.DataFrame(llm, index=base, columns=base)


if __name__ == "__main__":
    s0 = "ACGTATCGATTCGATATCATACACGTAT"
    s1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC"

    obs_matrix = transition_matrix(s0)
    exp_matrix = transition_matrix(s1)
    llm_matrix = log_likelihood_matrix(obs_matrix, exp_matrix)

    print("Observed Transition Matrix (s0):")
    print(obs_matrix.round(4), "\n")

    print("Expected Transition Matrix (s1):")
    print(exp_matrix.round(4), "\n")

    print("Log-Likelihood Matrix log2(observed / expected):")
    print(llm_matrix.round(4))
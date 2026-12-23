import math


def _insert_gaps(seq, gap_positions):
    if not gap_positions:
        return seq
    gap_set = set(gap_positions)
    out = []
    pos = 0
    for ch in seq:
        while pos in gap_set:
            out.append("-")
            pos += 1
        out.append(ch)
        pos += 1
    while pos in gap_set:
        out.append("-")
        pos += 1
    return "".join(out)


def build_msa(sequences, pairwise_fn):
    # Center-star progressive MSA using Lab 2 global_alignment
    if not sequences:
        return []
    if len(sequences) == 1:
        return [sequences[0]]

    k = len(sequences)
    pair_totals = [0] * k
    for i in range(k):
        for j in range(i + 1, k):
            sc, _, _, _, _ = pairwise_fn(sequences[i], sequences[j], 2, -1, -2)
            pair_totals[i] += sc
            pair_totals[j] += sc

    center_idx = pair_totals.index(max(pair_totals))
    center_seq = sequences[center_idx]

    pair_to_center = {}
    for idx, seq in enumerate(sequences):
        if idx != center_idx:
            _, al_c, al_s, _, _ = pairwise_fn(center_seq, seq, 2, -1, -2)
            pair_to_center[idx] = (al_c, al_s)

    curr_center = center_seq
    merged_others = {}

    for idx, (al_c, al_s) in pair_to_center.items():
        _, mc, ac, _, _ = pairwise_fn(curr_center, al_c.replace("-", ""), 2, -1, -2)

        s_chars = [ch for ch in al_s if ch != "-"]
        ac_positions = [pos for pos, ch in enumerate(ac) if ch != "-"]
        expanded_s = ["-"] * len(mc)
        for ch, pos in zip(s_chars, ac_positions):
            expanded_s[pos] = ch

        extra_gaps = [pos for pos, ch in enumerate(mc) if ch == "-"]
        for prev_idx in list(merged_others.keys()):
            merged_others[prev_idx] = _insert_gaps(merged_others[prev_idx], extra_gaps)

        curr_center = mc
        merged_others[idx] = "".join(expanded_s)

    aligned = []
    for idx in range(k):
        if idx == center_idx:
            aligned.append(curr_center)
        else:
            aligned.append(merged_others[idx])

    max_len = max(len(s) for s in aligned)
    return [s.ljust(max_len, "-") for s in aligned]


def sp_score(alignment, match=2, mismatch=-1, gap=-2):
    if not alignment or len(alignment) < 2:
        return 0
    total = 0
    n_seqs = len(alignment)
    n_cols = len(alignment[0])
    for col in range(n_cols):
        for i in range(n_seqs):
            for j in range(i + 1, n_seqs):
                a = alignment[i][col]
                b = alignment[j][col]
                if a == "-" or b == "-":
                    total += gap
                elif a == b:
                    total += match
                else:
                    total += mismatch
    return total


def column_entropy(column):
    residues = [ch for ch in column if ch != "-"]
    if len(residues) <= 1:
        return 0.0
    total = len(residues)
    counts = {}
    for aa in residues:
        counts[aa] = counts.get(aa, 0) + 1

    entropy = 0.0
    for cnt in counts.values():
        p = cnt / total
        if p > 0:
            entropy -= p * math.log2(p)
    return entropy


def per_column_conservation(alignment):
    if not alignment:
        return []
    n_seqs = len(alignment)
    n_cols = len(alignment[0])
    max_bits = math.log2(20)
    col_scores = []

    for c in range(n_cols):
        col = "".join(seq[c] for seq in alignment)
        if col.count("-") / n_seqs > 0.5:
            col_scores.append(None)
        else:
            col_scores.append(max_bits - column_entropy(col))
    return col_scores


def conservation_score(alignment):
    vals = [v for v in per_column_conservation(alignment) if v is not None]
    if not vals:
        return 0.0
    return sum(vals) / len(vals)
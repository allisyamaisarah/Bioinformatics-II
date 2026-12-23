import json
from Bio import Entrez
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
from scipy.stats import spearmanr
import streamlit as st

from fetch_data import get_cached_or_fetch_data
from alignment_conservation import (
    build_msa,
    conservation_score,
    per_column_conservation,
    sp_score,
)
from network_analysis import generate_network, get_centralities

Entrez.email = "allisyamaisarah@graduate.utm.my"


# Lab 1
def retrieve_data(id):
    handle = Entrez.efetch(db='protein', id=id, rettype='fasta', retmode='text')
    record = SeqIO.read(handle, 'fasta')
    return record


def get_basic_analysis(sequence):
    length = len(sequence)
    seq_analysis = ProteinAnalysis(str(sequence))
    amino_acid_composition = seq_analysis.count_amino_acids()
    molecular_weight = seq_analysis.molecular_weight()
    isoelectric_point = seq_analysis.isoelectric_point()
    return length, amino_acid_composition, molecular_weight, isoelectric_point


# Lab 2
def global_alignment(seq1, seq2, match, mismatch, gap):
    n = len(seq1)
    m = len(seq2)

    matrix = [[0 for _ in range(m + 1)] for _ in range(n + 1)]
    traceback = [["" for _ in range(m + 1)] for _ in range(n + 1)]

    for i in range(1, n + 1):
        matrix[i][0] = i * gap
        traceback[i][0] = "UP"
    for j in range(1, m + 1):
        matrix[0][j] = j * gap
        traceback[0][j] = "LEFT"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag = matrix[i - 1][j - 1] + match
            else:
                diag = matrix[i - 1][j - 1] + mismatch

            up = matrix[i - 1][j] + gap
            left = matrix[i][j - 1] + gap

            best = max(diag, up, left)
            matrix[i][j] = best

            if best == diag:
                traceback[i][j] = "DIAG"
            elif best == up:
                traceback[i][j] = "UP"
            else:
                traceback[i][j] = "LEFT"

    align1 = ""
    align2 = ""
    path = [(n, m)]
    i, j = n, m

    while i > 0 or j > 0:
        if traceback[i][j] == "DIAG":
            align1 = seq1[i - 1] + align1
            align2 = seq2[j - 1] + align2
            i -= 1
            j -= 1
        elif traceback[i][j] == "UP":
            align1 = seq1[i - 1] + align1
            align2 = "-" + align2
            i -= 1
        else:
            align1 = "-" + align1
            align2 = seq2[j - 1] + align2
            j -= 1
        path.append((i, j))

    score = matrix[n][m]
    return score, align1, align2, matrix, path


def local_alignment(seq1, seq2, match, mismatch, gap):
    n = len(seq1)
    m = len(seq2)

    matrix = [[0 for _ in range(m + 1)] for _ in range(n + 1)]
    traceback = [["" for _ in range(m + 1)] for _ in range(n + 1)]

    max_score = 0
    max_pos = (0, 0)

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            if seq1[i - 1] == seq2[j - 1]:
                diag = matrix[i - 1][j - 1] + match
            else:
                diag = matrix[i - 1][j - 1] + mismatch

            up = matrix[i - 1][j] + gap
            left = matrix[i][j - 1] + gap

            best = max(0, diag, up, left)
            matrix[i][j] = best

            if best == 0:
                traceback[i][j] = "STOP"
            elif best == diag:
                traceback[i][j] = "DIAG"
            elif best == up:
                traceback[i][j] = "UP"
            else:
                traceback[i][j] = "LEFT"

            if best >= max_score:
                max_score = best
                max_pos = (i, j)

    align1 = ""
    align2 = ""
    i, j = max_pos
    path = [(i, j)] if max_score > 0 else []

    while i > 0 and j > 0 and matrix[i][j] > 0:
        if traceback[i][j] == "DIAG":
            align1 = seq1[i - 1] + align1
            align2 = seq2[j - 1] + align2
            i -= 1
            j -= 1
        elif traceback[i][j] == "UP":
            align1 = seq1[i - 1] + align1
            align2 = "-" + align2
            i -= 1
        elif traceback[i][j] == "LEFT":
            align1 = "-" + align1
            align2 = seq2[j - 1] + align2
            j -= 1
        else:
            break
        path.append((i, j))

    return max_score, align1, align2, matrix, path


def highlight_path(matrix, seq1, seq2, path):
    row_labels = ["-"] + [f"{i+1}:{c}" for i, c in enumerate(seq1)]
    col_labels = ["-"] + [f"{j+1}:{c}" for j, c in enumerate(seq2)]
    df = pd.DataFrame(matrix, index=row_labels, columns=col_labels)

    def color_cells(data):
        styles = pd.DataFrame("", index=data.index, columns=data.columns)
        for r, c in path:
            styles.iloc[r, c] = "background-color: yellow; color: black; font-weight: bold;"
        return styles

    return df.style.apply(color_cells, axis=None)


@st.cache_data
def run_all_alignments(families_json):
    families = json.loads(families_json)
    out = {}
    for prot, sp_dict in families.items():
        labels = [f"{sp} ({info['accession']})" for sp, info in sp_dict.items()]
        seqs = [info["seq"] for sp, info in sp_dict.items()]
        msa = build_msa(seqs, global_alignment)
        out[prot] = {
            "labels": labels,
            "msa": msa,
            "sp": sp_score(msa),
            "cons": conservation_score(msa),
            "col_cons": per_column_conservation(msa),
        }
    return out


st.title('SECB3103 Bioinformatics App - Allisya Maisarah')

tab1, tab2, tab3 = st.tabs([
    "Lab 1: Protein Retrieval",
    "Lab 2: Pairwise Alignment",
    "Assignment 1: Conservation & Connectivity",
])


with tab1:
    protein_id = st.text_input('Enter Uniprot ID')
    retrieve = st.button('Retrieve')

    if retrieve:
        if protein_id != "":
            record = retrieve_data(protein_id)
            length, aa_comp, mw, pi = get_basic_analysis(record.seq)

            st.session_state['retrieved_seq'] = str(record.seq)

            col1, col2 = st.columns(2)

            with col1:
                st.subheader("Retrieved Protein")
                st.write(f"Name: {record.name}")
                st.write(f"Description: {record.description}")
                st.write("Sequence:")
                st.write(str(record.seq))

            with col2:
                st.subheader("Basic Protein Analysis")
                st.write(f"Sequence Length: {length}")
                st.write(f"Amino Acids Composition: {aa_comp}")
                st.write(f"Molecular Weight: {mw}")
                st.write(f"Isoelectric Point: {pi}")
        else:
            st.warning('Please enter Uniprot ID')


with tab2:
    st.subheader("Pairwise Sequence Alignment")

    mode = st.radio("Alignment Type", ["Global Alignment", "Local Alignment"])

    col_s1, col_s2, col_s3 = st.columns(3)
    match = col_s1.number_input("Match Score", value=2, step=1)
    mismatch = col_s2.number_input("Mismatch Score", value=-1, step=1)
    gap = col_s3.number_input("Gap Score", value=-2, step=1)

    default_seq1 = st.session_state.get('retrieved_seq', "GATTACA")
    seq1 = st.text_input("Sequence 1", value=default_seq1).strip().upper()
    seq2 = st.text_input("Sequence 2", value="GCATGCU").strip().upper()

    if st.button("Align"):
        if seq1 != "" and seq2 != "":
            if mode == "Global Alignment":
                score, align1, align2, matrix, path = global_alignment(seq1, seq2, match, mismatch, gap)
            else:
                score, align1, align2, matrix, path = local_alignment(seq1, seq2, match, mismatch, gap)

            st.write(f"**Alignment Score:** {score}")
            st.write("**Aligned Sequences:**")
            st.text(f"{align1}\n{align2}")

            st.write("**Alignment Matrix (Yellow = Backtrace Path):**")
            st.dataframe(highlight_path(matrix, seq1, seq2, path))
        else:
            st.warning("Please enter both sequences")


with tab3:
    st.subheader("Assignment 1: Are Well-Connected Proteins Well Conserved?")
    st.write("Matric: A24CS0044 (Last digit 4 -> Seed protein: **CASP3**)")

    col_c1, col_c2 = st.columns([3, 1])
    cache_dir = col_c1.text_input("Cache folder", value="cache_casp3")
    refresh = col_c2.button("Re-fetch Data")

    try:
        bundle = get_cached_or_fetch_data("CASP3", cache_dir=cache_dir, force_refresh=refresh)
    except Exception as e:
        st.error(f"Could not load data: {e}")
        st.stop()

    st.caption(f"Retrieved on: {bundle['retrieved_date']} | Proteins loaded: {len(bundle['proteins'])}")

    net_df = bundle["net_df"]
    G = generate_network(net_df)
    cent_df = get_centralities(G)

    fam_results = run_all_alignments(json.dumps(bundle["families"]))
    cent_df["Conservation"] = cent_df["Protein"].map(
        {p: round(fam_results[p]["cons"], 4) for p in fam_results}
    )

    # 1. PPI data information
    st.markdown("### 1. PPI Data & Network")
    m1, m2 = st.columns(2)
    m1.metric("Nodes", G.number_of_nodes())
    m2.metric("Edges", G.number_of_edges())

    if not net_df.empty:
        cols = [c for c in ["preferredName_A", "preferredName_B", "score", "escore", "dscore", "tscore"] if c in net_df.columns]
        st.dataframe(net_df[cols], use_container_width=True)

    fig_net, ax_net = plt.subplots(figsize=(8, 6))
    pos = nx.spring_layout(G, k=1.4, iterations=100, seed=42)

    node_colors = ["#ff8c42" if n == "CASP3" else "#7ec8e3" for n in G.nodes()]
    node_sizes = [350 + 35 * G.degree(n) for n in G.nodes()]

    nx.draw_networkx_edges(G, pos, ax=ax_net, edge_color="#b0b8c1", width=1.1, alpha=0.7)
    nx.draw_networkx_nodes(
        G, pos, ax=ax_net, node_color=node_colors, node_size=node_sizes, edgecolors="#2b2d42", linewidths=1.0
    )
    nx.draw_networkx_labels(G, pos, ax=ax_net, font_size=8, font_weight="bold")

    ax_net.set_title("CASP3 Subnetwork (score >= 0.7)")
    ax_net.margins(0.15)
    ax_net.axis("off")
    st.pyplot(fig_net)
    plt.close(fig_net)

    # 2. Centrality measures
    st.markdown("### 2. Centrality Measures")
    st.dataframe(cent_df, use_container_width=True)
    st.write(
        "- **Degree:** Number of direct interaction partners (hubs).\n"
        "- **Betweenness:** How often a protein sits on shortest paths between others (connectors).\n"
        "- **Closeness:** How close a protein is to all others in the network.\n"
        "- **Eigenvector:** Importance from being connected to other well-connected proteins.\n"
        "- **PageRank:** Overall link importance based on neighbors."
    )

    # 3. Conservation
    st.markdown("### 3. Multiple Sequence Alignment & Conservation")
    selected_prot = st.selectbox("Choose a protein", options=bundle["proteins"])
    p_data = fam_results[selected_prot]

    s1, s2 = st.columns(2)
    s1.metric("Conservation Score", f"{p_data['cons']:.4f}")
    s2.metric("SP Score", f"{p_data['sp']}")

    st.dataframe(
        pd.DataFrame({"Species (UniProt)": p_data["labels"], "Aligned Sequence": p_data["msa"]}),
        use_container_width=True,
    )

    col_vals = [v if v is not None else 0.0 for v in p_data["col_cons"]]
    fig_col, ax_col = plt.subplots(figsize=(7, 2.3))
    ax_col.plot(range(1, len(col_vals) + 1), col_vals, linewidth=1)
    ax_col.set_xlabel("Column")
    ax_col.set_ylabel("Conservation")
    ax_col.set_title(f"Per-Column Conservation: {selected_prot}")
    st.pyplot(fig_col)
    plt.close(fig_col)

    # 4. Analysis & interpretation
    st.markdown("### 4. Analysis & Interpretation")
    metric_choice = st.selectbox(
        "Choose centrality measure",
        ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"],
    )

    valid_df = cent_df.dropna(subset=["Conservation", metric_choice])
    fig_sc, ax_sc = plt.subplots(figsize=(5.5, 3.8))
    ax_sc.scatter(valid_df[metric_choice], valid_df["Conservation"])
    for _, r in valid_df.iterrows():
        ax_sc.annotate(r["Protein"], (r[metric_choice], r["Conservation"]), fontsize=7)
    ax_sc.set_xlabel(metric_choice)
    ax_sc.set_ylabel("Conservation")
    st.pyplot(fig_sc)
    plt.close(fig_sc)

    corr_rows = []
    for m in ["Degree", "Betweenness", "Closeness", "Eigenvector", "PageRank"]:
        rho, pval = spearmanr(valid_df[m], valid_df["Conservation"])
        corr_rows.append({"Centrality": m, "Spearman r": round(float(rho), 4), "p-value": round(float(pval), 4)})
    st.table(pd.DataFrame(corr_rows))

    st.write(
        "In this 21-protein CASP3 subnetwork, the Spearman correlations show how rank centrality relates to "
        "sequence conservation across the selected homologs, with correlation strength varying depending on which "
        "centrality measure is used. In general, well-connected proteins do not always have higher conservation for "
        "two reasons. First, STRING interactions at a 0.7 cut-off include functional evidence such as co-expression "
        "and text mining rather than only direct physical binding sites that restrict amino acid changes. Second, "
        "analyzing only a 21-protein neighborhood around CASP3 and filtering to human sequences up to 1,000 residues "
        "with at least three reviewed species introduces sampling bias that can shift both centrality and conservation."
    )
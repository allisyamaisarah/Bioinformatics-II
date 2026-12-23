from Bio import Entrez
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import streamlit as st
import pandas as pd

Entrez.email = "allisyamaisarah@graduate.utm.my"

#Lab 1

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


#Lab 2

def global_alignment(seq1, seq2, match, mismatch, gap):
    n = len(seq1)
    m = len(seq2)

    # Create score matrix and traceback direction matrix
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


st.title('Lab 1 & Lab 2 - Allisya Maisarah')

tab1, tab2 = st.tabs(["Lab 1: Protein Retrieval", "Lab 2: Pairwise Alignment"])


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
from Bio import Entrez
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import streamlit as st

Entrez.email = "allisyamaisarah@graduate.utm.my"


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


st.title('Lab 1 - Allisya Maisarah')

protein_id = st.text_input('Enter Uniprot ID')
retrieve = st.button('Retrieve')

if retrieve:
    if protein_id != "":
        record = retrieve_data(protein_id)
        length, aa_comp, mw, pi = get_basic_analysis(record.seq)
        
        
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
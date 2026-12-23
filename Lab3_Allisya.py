import time
import requests
import pandas as pd
import streamlit as st

st.set_page_config(page_title="Lab 3: Sequence Matching", layout="wide")
st.title("Lab 3: Sequence Matching")

SAMPLE_GENOMES = {
    "Escherichia phage lambda (NC_001416.1)": "NC_001416.1",
    "Escherichia phage phiX174 (NC_001422.1)": "NC_001422.1",
}


# ---------- Helper Functions ----------

@st.cache_data(show_spinner=False)
def fetch_genome(accession: str):
    """Fetch a genome in FASTA format from NCBI nuccore."""
    accession = accession.strip()
    if not accession:
        return None, None, "Please enter a valid NCBI accession."

    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text",
    }

    try:
        resp = requests.get(url, params=params, timeout=20)
    except requests.RequestException as e:
        return None, None, f"Network error while contacting NCBI: {e}"

    text = resp.text.strip()
    if resp.status_code != 200 or not text.startswith(">"):
        return (
            None,
            None,
            f"Accession '{accession}' was not found on NCBI. Please check the ID and try again.",
        )

    lines = text.splitlines()
    description = lines[0][1:].strip()
    sequence = "".join(line.strip() for line in lines[1:]).upper()

    if not sequence:
        return None, None, f"No sequence data returned for '{accession}'."

    return description, sequence, None


def gc_content(seq: str) -> float:
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq) * 100


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA string."""
    complement = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(complement)[::-1]


def parse_fastq(uploaded_file, max_reads: int):
    """Parse up to max_reads from a FASTQ file (4 lines per read)."""
    lines = uploaded_file.getvalue().decode("utf-8", errors="ignore").splitlines()
    reads = []
    for i in range(0, len(lines) - 3, 4):
        if len(reads) >= max_reads:
            break
        header = lines[i].strip()
        seq = lines[i + 1].strip().upper()
        name = header[1:].split()[0] if header.startswith("@") else header.split()[0]
        reads.append((name, seq))
    return reads


def naive(p: str, t: str) -> list[int]:
    """Naive exact pattern matching. Returns list of 0-based offsets."""
    n, m = len(t), len(p)
    if m == 0 or m > n:
        return []
    occurrences = []
    for i in range(n - m + 1):
        match = True
        for j in range(m):
            if t[i + j] != p[j]:
                match = False
                break
        if match:
            occurrences.append(i)
    return occurrences


def boyer_moore(p: str, t: str) -> list[int]:
    """Boyer-Moore exact pattern matching using the bad character rule."""
    n, m = len(t), len(p)
    if m == 0 or m > n:
        return []

    bad_char = {ch: idx for idx, ch in enumerate(p)}
    occurrences = []
    shift = 0
    while shift <= n - m:
        j = m - 1
        while j >= 0 and p[j] == t[shift + j]:
            j -= 1

        if j < 0:
            occurrences.append(shift)
            if shift + m < n:
                next_ch = t[shift + m]
                shift += m - bad_char.get(next_ch, -1)
            else:
                shift += 1
        else:
            mismatch_ch = t[shift + j]
            shift += max(1, j - bad_char.get(mismatch_ch, -1))

    return occurrences


def run_matching(reads, genome_seq: str, algo_name: str):
    """Run selected algorithm on forward and reverse complement of each read."""
    matcher = naive if algo_name == "Naive" else boyer_moore
    t0 = time.perf_counter()
    results = []
    for name, seq in reads:
        fwd_offsets = matcher(seq, genome_seq)
        rc_seq = revcomp(seq)
        rev_offsets = matcher(rc_seq, genome_seq)

        if fwd_offsets:
            strand = "forward"
            offsets = fwd_offsets
            matched_seq = seq
        elif rev_offsets:
            strand = "reverse"
            offsets = rev_offsets
            matched_seq = rc_seq
        else:
            strand = "none"
            offsets = []
            matched_seq = seq

        results.append(
            {
                "name": name,
                "seq": seq,
                "matched_seq": matched_seq,
                "matched": len(offsets) > 0,
                "count": len(offsets),
                "strand": strand,
                "offsets": offsets,
            }
        )
    elapsed = time.perf_counter() - t0
    return results, elapsed


# ---------- UI Tabs ----------

tab1, tab2, tab3 = st.tabs(["Genome", "Matching", "Report"])

# ==================== TAB 1: GENOME ====================
with tab1:
    st.subheader("1. Select or Enter a Genome")
    mode = st.radio(
        "Choose genome source:",
        ["Sample genome", "Custom NCBI accession"],
        horizontal=True,
    )

    if mode == "Sample genome":
        choice = st.selectbox("Sample genomes", list(SAMPLE_GENOMES.keys()))
        accession = SAMPLE_GENOMES[choice]
    else:
        accession = st.text_input("Enter NCBI accession (e.g., NC_001416.1)", value="")

    if st.button("Fetch Genome", type="primary"):
        with st.spinner("Downloading genome from NCBI..."):
            desc, seq, err = fetch_genome(accession)
        if err:
            st.error(err)
        else:
            st.session_state["genome_accession"] = accession.strip()
            st.session_state["genome_description"] = desc
            st.session_state["genome_seq"] = seq
            st.success(f"Loaded {accession.strip()} successfully!")

    if "genome_seq" in st.session_state:
        seq = st.session_state["genome_seq"]
        st.markdown("---")
        st.write(f"**Description:** {st.session_state['genome_description']}")
        col1, col2, col3 = st.columns(3)
        col1.metric("Accession", st.session_state["genome_accession"])
        col2.metric("Length (bases)", f"{len(seq):,}")
        col3.metric("GC Content", f"{gc_content(seq):.2f}%")


# ==================== TAB 2: MATCHING ====================
with tab2:
    st.subheader("2. Match Reads to Genome")
    if "genome_seq" not in st.session_state:
        st.warning("Please fetch a genome in Tab 1 (Genome) first.")
    else:
        genome_seq = st.session_state["genome_seq"]
        uploaded_file = st.file_uploader(
            "Upload reads file (.fastq / .fq)", type=["fastq", "fq", "txt"]
        )
        max_reads = st.number_input(
            "Number of reads to match", min_value=1, max_value=15000, value=100, step=10
        )
        algo_choice = st.radio(
            "Algorithm", ["Naive", "Boyer-Moore", "Both"], horizontal=True
        )

        if uploaded_file is not None and st.button("Run Matching", type="primary"):
            reads = parse_fastq(uploaded_file, int(max_reads))
            if not reads:
                st.error("No reads found in the uploaded file.")
            else:
                st.session_state["num_reads"] = len(reads)
                st.session_state["algo_choice"] = algo_choice

                timings = {}
                if algo_choice in ("Naive", "Both"):
                    res_naive, t_naive = run_matching(reads, genome_seq, "Naive")
                    st.session_state["res_naive"] = res_naive
                    timings["Naive"] = t_naive
                else:
                    st.session_state.pop("res_naive", None)

                if algo_choice in ("Boyer-Moore", "Both"):
                    res_bm, t_bm = run_matching(reads, genome_seq, "Boyer-Moore")
                    st.session_state["res_bm"] = res_bm
                    timings["Boyer-Moore"] = t_bm
                else:
                    st.session_state.pop("res_bm", None)

                st.session_state["timings"] = timings
                st.success(f"Finished matching {len(reads)} reads.")

        def render_results_table(results, elapsed, label):
            st.markdown(f"#### {label}")
            st.metric("Execution time", f"{elapsed:.4f} s")
            rows = [
                {
                    "Read": r["name"],
                    "Matches?": "Yes" if r["matched"] else "No",
                    "Count": r["count"],
                    "Strand": r["strand"],
                    "Offsets": ", ".join(map(str, r["offsets"])) if r["offsets"] else "-",
                }
                for r in results
            ]
            st.dataframe(pd.DataFrame(rows), use_container_width=True, height=300)

        if "timings" in st.session_state:
            algo_used = st.session_state["algo_choice"]
            if algo_used == "Both":
                c1, c2 = st.columns(2)
                with c1:
                    render_results_table(
                        st.session_state["res_naive"],
                        st.session_state["timings"]["Naive"],
                        "Naive",
                    )
                with c2:
                    render_results_table(
                        st.session_state["res_bm"],
                        st.session_state["timings"]["Boyer-Moore"],
                        "Boyer-Moore",
                    )
                primary_res = st.session_state["res_bm"]
            elif algo_used == "Naive":
                render_results_table(
                    st.session_state["res_naive"],
                    st.session_state["timings"]["Naive"],
                    "Naive",
                )
                primary_res = st.session_state["res_naive"]
            else:
                render_results_table(
                    st.session_state["res_bm"],
                    st.session_state["timings"]["Boyer-Moore"],
                    "Boyer-Moore",
                )
                primary_res = st.session_state["res_bm"]

            st.markdown("---")
            st.markdown("#### Visualise a Matched Read")
            matched_reads = [r for r in primary_res if r["matched"]]
            if not matched_reads:
                st.info("No reads matched this genome.")
            else:
                selected_name = st.selectbox(
                    "Choose a matched read to align against the genome:",
                    [r["name"] for r in matched_reads],
                )
                chosen = next(r for r in matched_reads if r["name"] == selected_name)
                off = chosen["offsets"][0]
                genome_slice = genome_seq[off : off + len(chosen["matched_seq"])]
                match_bar = "".join(
                    "|" if a == b else " "
                    for a, b in zip(genome_slice, chosen["matched_seq"])
                )
                st.write(f"**Offset:** `{off}` | **Strand:** `{chosen['strand']}`")
                st.code(
                    f"Genome : {genome_slice}\n"
                    f"         {match_bar}\n"
                    f"Read   : {chosen['matched_seq']}",
                    language="text",
                )


# ==================== TAB 3: REPORT ====================
with tab3:
    st.subheader("3. Summary Report")
    if "timings" not in st.session_state or "genome_seq" not in st.session_state:
        st.info("Run matching in Tab 2 first to generate the report.")
    else:
        algo_used = st.session_state["algo_choice"]
        results = st.session_state.get("res_bm") or st.session_state.get("res_naive")
        total = len(results)

        matched = sum(1 for r in results if r["matched"])
        unmatched = total - matched
        fwd_count = sum(1 for r in results if r["strand"] == "forward")
        rev_count = sum(1 for r in results if r["strand"] == "reverse")

        st.write(
            f"**Genome:** {st.session_state['genome_accession']} — "
            f"{st.session_state['genome_description']}"
        )
        st.write(f"**Reads analysed:** {total} | **Algorithm(s):** {algo_used}")

        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Matched", f"{matched} ({matched/total*100:.1f}%)")
        m2.metric("Unmatched", f"{unmatched} ({unmatched/total*100:.1f}%)")
        m3.metric("Forward strand", f"{fwd_count} ({fwd_count/total*100:.1f}%)")
        m4.metric("Reverse complement", f"{rev_count} ({rev_count/total*100:.1f}%)")

        st.markdown("**Execution Time**")
        for alg, elapsed in st.session_state["timings"].items():
            st.write(f"- **{alg}:** `{elapsed:.4f}` seconds")

        report_df = pd.DataFrame(
            [
                {
                    "name": r["name"],
                    "strand": r["strand"],
                    "offsets": ";".join(map(str, r["offsets"])),
                }
                for r in results
            ]
        )
        st.dataframe(report_df, use_container_width=True, height=300)

        csv_data = report_df.to_csv(index=False).encode("utf-8")
        st.download_button(
            label="Download Report as CSV",
            data=csv_data,
            file_name=f"{st.session_state['genome_accession']}_matching_report.csv",
            mime="text/csv",
        )
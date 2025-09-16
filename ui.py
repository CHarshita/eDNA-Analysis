# frontend/UI.py

import streamlit as st
import requests

st.set_page_config(page_title="eDNA Biodiversity Analyzer", page_icon="🧬", layout="wide")

# The URL where your FastAPI backend is running
API_URL = "http://127.0.0.1:8000/analyze/"

# --- UI Layout ---
st.title("🧬 Professional eDNA Analysis Pipeline")
st.write("Automatically clusters environmental DNA sequences and provides a *Percent Identity Score* for each BLAST annotation.")
st.markdown("---")

# Sidebar for controls
with st.sidebar:
    st.header("⚙ Analysis Parameters")
    uploaded_file = st.file_uploader("1. Choose a FASTA file", type=['fasta', 'fa', 'fna'])
    k_value = st.slider("2. Select k-mer size", min_value=2, max_value=8, value=4, help="The length of the DNA sequence fragments (k-mers) to analyze.")
    analyze_button = st.button("Run Full Analysis", type="primary")

# Main panel for results
if analyze_button:
    if uploaded_file is not None:
        # Prepare data for the API request
        files = {'file': (uploaded_file.name, uploaded_file.getvalue(), uploaded_file.type)}
        data = {'k': k_value}
        
        with st.spinner("Performing AI clustering and BLAST annotation... This may take a moment."):
            st.info("Communicating with NCBI BLAST... please be patient.", icon="📡")
            try:
                # Send the request to the backend
                response = requests.post(API_URL, files=files, data=data)

                if response.status_code == 200:
                    results = response.json()
                    st.success("✅ Analysis Complete!")
                    
                    # Display summary metrics
                    st.subheader("📊 Analysis Summary")
                    col1, col2, col3 = st.columns(3)
                    col1.metric("File Analyzed", results.get('filename', 'N/A'))
                    col2.metric("Total Sequences", results.get('total_sequences_processed', '0'))
                    col3.metric("Clusters Discovered", results.get('num_clusters_found', '0'), help="Excludes outliers identified as noise.")

                    st.subheader("🔬 Cluster Results")
                    cluster_data = results.get('cluster_results', {})
                    if cluster_data:
                        for cluster_name, cluster_info in sorted(cluster_data.items()):
                            annotation = cluster_info.get('annotation', 'N/A')
                            confidence = cluster_info.get('confidence', 'N/A')
                            sequences = cluster_info.get('sequences', [])
                            
                            expander_title = f"{cluster_name}** ({len(sequences)} sequences) — Confidence: *{confidence}*"
                            
                            with st.expander(expander_title):
                                st.write(f"*Best Match Annotation:* {annotation}")
                                st.write("*Sequence IDs in this cluster:*")
                                st.json(sequences) # Display sequence IDs in a nice, scrollable box
                    else:
                        st.warning("No cluster data was returned from the analysis.")

                else:
                    st.error(f"Error from API (Status code {response.status_code})")
                    st.json(response.json()) # Show the error message from the backend

            except requests.exceptions.ConnectionError:
                st.error("Connection Error: Could not connect to the backend API. Is the server running?", icon="🚨")
            except Exception as e:
                st.error(f"An unexpected error occurred: {e}")
    else:
        st.warning("Please upload a FASTA file before running the analysis.", icon="⚠")

# frontend/dashboard.py

import streamlit as st
import requests
import plotly.express as px

st.set_page_config(page_title="eDNA Biodiversity Dashboard", page_icon="📊", layout="wide")

# --- NEW: Custom CSS to make fonts and spacing smaller ---
st.markdown("""
<style>
    /* Reduce font size for the main title */
    h1 {
        font-size: 2.2rem !important;
    }
    /* Reduce font size for subheaders */
    h2 {
        font-size: 1.5rem !important;
    }
    /* Make the Streamlit metric values smaller */
    [data-testid="stMetricValue"] {
        font-size: 1.75rem !important;
    }
    /* Reduce vertical padding for components */
    .stApp {
        padding-top: 2rem;
    }
</style>
""", unsafe_allow_html=True)

API_URL = "http://127.0.0.1:8000/analyze/"

st.title("📊 eDNA Analysis Dashboard")
st.write("Automatically clusters eDNA sequences and provides a real-time summary of identified organisms.")
st.markdown("---",)


with st.sidebar:
    st.header("⚙ Analysis Parameters")
    uploaded_file = st.file_uploader("1. Choose a FASTA file", type=['fasta', 'fa', 'fna'])
    k_value = st.slider("2. Select k-mer size", min_value=2, max_value=8, value=4)
    analyze_button = st.button("Run Full Analysis", type="primary")

if analyze_button:
    if uploaded_file is not None:
        files = {'file': (uploaded_file.name, uploaded_file.getvalue(), uploaded_file.type)}
        data = {'k': k_value}
        
        with st.spinner("Performing AI clustering and BLAST annotation... This may take a moment."):
            try:
                response = requests.post(API_URL, files=files, data=data)

                if response.status_code == 200:
                    results = response.json()
                    st.success("✅ Analysis Complete!")

                    st.subheader("📊 Analysis Summary")
                    left_col, right_col = st.columns([1.2, 1]) # Give a bit more space to metrics

                    with left_col:
                        st.metric("File Analyzed", results.get('filename', 'N/A'))
                        st.metric("Total Sequences", results.get('total_sequences_processed', '0'))
                        st.metric("Clusters Discovered", results.get('num_clusters_found', '0'))

                    with right_col:
                        known_count = 0
                        unknown_count = 0
                        cluster_data = results.get('cluster_results', {})
                        for cluster_name, cluster_info in cluster_data.items():
                            num_sequences = len(cluster_info.get('sequences', []))
                            annotation = cluster_info.get('annotation', 'N/A')
                            if cluster_name == "Noise / Outliers" or "No significant match" in annotation:
                                unknown_count += num_sequences
                            else:
                                known_count += num_sequences
                        
                        if known_count > 0 or unknown_count > 0:
                            pie_data = {
                                'Category': ['Known Organisms', 'Unknown'],
                                'Count': [known_count, unknown_count]
                            }
                            fig = px.pie(pie_data, names='Category', values='Count', 
                                         title='Organism Identification',
                                         color_discrete_sequence=['#4CAF50', '#F44336'], hole=0.3)
                            # --- NEW: Set a fixed, smaller height for the chart ---
                            fig.update_layout(height=250, margin=dict(l=0, r=0, t=40, b=0), showlegend=True)
                            st.plotly_chart(fig, use_container_width=True)

                    st.markdown("---")
                    st.subheader("Cluster Details")
                    cluster_data = results.get('cluster_results', {})
                    if cluster_data:
                        for cluster_name, cluster_info in sorted(cluster_data.items()):
                            annotation = cluster_info.get('annotation', 'N/A')
                            confidence = cluster_info.get('confidence', 'N/A')
                            sequences = cluster_info.get('sequences', [])
                            expander_title = f"{cluster_name} ({len(sequences)} sequences) — Confidence: {confidence}"
                            with st.expander(expander_title):
                                st.write(f"**Best Match Annotation:** {annotation}")
                                st.write("**Sequence IDs in this cluster:**")
                                st.json(sequences)

                else:
                    st.error(f"Error from API (Status code {response.status_code})")
                    st.json(response.json())

            except requests.exceptions.ConnectionError:
                st.error("Connection Error: Could not connect to the backend API.", icon="🚨")
            except Exception as e:
                st.error(f"An unexpected error occurred: {e}")
    else:
        st.warning("Please upload a FASTA file before running the analysis.", icon="⚠")
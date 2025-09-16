# backend/main.py

from fastapi import FastAPI, UploadFile, File, Form
from Bio import SeqIO
from collections import Counter
import re
from io import StringIO
import uvicorn
import numpy as np

# Import machine learning and scientific libraries
from sklearn.feature_extraction import DictVectorizer
from hdbscan import HDBSCAN
from sklearn.metrics import pairwise_distances

# Import Biopython's BLAST libraries
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML

# 1. Create the FastAPI app object
app = FastAPI(
    title="eDNA Analysis API",
    description="An API with a precomputed cosine metric for robust clustering and BLAST annotation."
)

# 2. Define all helper functions
def generate_kmers(sequence, k):
    """Generates all possible k-mers for a given DNA sequence."""
    return re.findall(r'(?=(.{{{k}}}))'.format(k=k), sequence)

def process_fasta_file(file_contents, k):
    """Parses a FASTA file string, generates k-mer counts, and stores original sequences."""
    kmer_data, sequence_ids, original_sequences = [], [], {}
    fasta_file = StringIO(file_contents) # Treat the string contents as a file
    for record in SeqIO.parse(fasta_file, "fasta"):
        sequence_ids.append(record.id)
        sequence_str = str(record.seq).upper()
        original_sequences[record.id] = sequence_str
        kmers = generate_kmers(sequence_str, k)
        if kmers:
            kmer_counts = Counter(kmers)
            kmer_data.append(dict(kmer_counts))
    return sequence_ids, kmer_data, original_sequences

def run_blast_search(sequence):
    """Runs an online BLAST search and returns the top hit's identity and name."""
    try:
        print(f"📡 Sending sequence to NCBI BLAST... (this is the slow part)")
        result_handle = NCBIWWW.qblast(program="blastn", database="nt", sequence=sequence)
        blast_record = NCBIXML.read(result_handle)
        print("✅ BLAST search complete.")
        if blast_record.alignments:
            top_alignment = blast_record.alignments[0]
            top_hsp = top_alignment.hsps[0]
            # Check for a significant match (low E-value)
            if top_hsp.expect < 0.001:
                percent_identity = (top_hsp.identities / top_hsp.align_length) * 100
                readable_name = top_alignment.title.split(' ', 1)[1] if ' ' in top_alignment.title else top_alignment.title
                return readable_name, f"{percent_identity:.2f}% Match"
        return "No significant match found.", "N/A"
    except Exception as e:
        print(f"BLAST search failed: {e}")
        return "BLAST search failed.", "Error"

# 3. Define the main API endpoint
@app.post("/analyze/")
async def analyze_edna(file: UploadFile = File(...), k: int = Form(...)):
    try:
        contents = await file.read()
        contents_str = contents.decode("utf-8")
        sequence_ids, kmer_data, original_sequences = process_fasta_file(contents_str, k)
        
        if not kmer_data:
            return {"error": "No valid FASTA sequences found."}

        # Vectorize, calculate distance matrix, and cluster
        X = DictVectorizer(sparse=False).fit_transform(kmer_data)
        distance_matrix = pairwise_distances(X, metric='cosine')
        clusterer = HDBSCAN(min_cluster_size=2, metric='precomputed', min_samples=1)
        cluster_labels = clusterer.fit_predict(distance_matrix)

        # Organize results into a dictionary
        clustered_results = {}
        for i, seq_id in enumerate(sequence_ids):
            label = int(cluster_labels[i])
            cluster_name = "Noise / Outliers" if label == -1 else f"Cluster {label}"
            if cluster_name not in clustered_results:
                clustered_results[cluster_name] = {"annotation": "N/A", "confidence": "N/A", "sequences": []}
            clustered_results[cluster_name]["sequences"].append(seq_id)

        # Run BLAST on a representative sequence from each valid cluster
        for cluster_name, cluster_data in clustered_results.items():
            if cluster_name != "Noise / Outliers" and cluster_data["sequences"]:
                rep_seq_id = cluster_data["sequences"][0]
                rep_sequence = original_sequences[rep_seq_id]
                annotation, confidence = run_blast_search(rep_sequence)
                clustered_results[cluster_name]["annotation"] = annotation
                clustered_results[cluster_name]["confidence"] = confidence
        
        return {
            "filename": file.filename, "k_value": k,
            "num_clusters_found": len(np.unique(cluster_labels)) - (1 if -1 in cluster_labels else 0),
            "cluster_results": clustered_results,
            "total_sequences_processed": len(sequence_ids)
        }
    except Exception as e:
        return {"error": f"An error occurred: {str(e)}"}

# 4. Add the uvicorn runner for direct execution (optional, but good for testing)
if __name__ == '__main__':
    uvicorn.run(app, host="127.0.0.1", port=8000)

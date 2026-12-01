import os
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

# Create result folder
os.makedirs("result", exist_ok=True)

# Read input files in the current folder
pcoa = pd.read_csv("pcoa_coordinates_and_clusters.csv")
jc_dist = pd.read_csv("pairwise_distances_jc69.csv", index_col=0)
raw_dist = pd.read_csv("pairwise_distances_raw.csv", index_col=0)
sequences = list(SeqIO.parse("all_sequences.fasta", "fasta"))

# Store DNA sequences in a dictionary by sequence ID
seq_dict = {}
for record in sequences:
    seq_dict[record.id] = record

# Bacterial start and stop codons
start_codons = ["ATG", "GTG", "TTG"]
stop_codons = ["TAA", "TAG", "TGA"]

all_candidates = []
rep_summary = []
rep_records = []

# Loop through each cluster
cluster_ids = sorted(set(pcoa["cluster_id"]))

for cid in cluster_ids:
    cluster_rows = pcoa[pcoa["cluster_id"] == cid]
    member_ids = list(cluster_rows["new_header"])

    # Find the most common sequence length in this cluster
    length_counts = {}
    for sid in member_ids:
        seq_len = len(seq_dict[sid].seq)
        if seq_len in length_counts:
            length_counts[seq_len] = length_counts[seq_len] + 1
        else:
            length_counts[seq_len] = 1

    modal_length = 0
    max_count = 0
    for length_val in length_counts:
        if length_counts[length_val] > max_count:
            max_count = length_counts[length_val]
            modal_length = length_val

    # Evaluate each sequence in the cluster
    cluster_candidates = []
    for sid in member_ids:
        dna_seq = seq_dict[sid].seq
        dna_str = str(dna_seq).upper()
        seq_len = len(dna_str)
        gc_pct = round(gc_fraction(dna_seq) * 100, 2)

        first_codon = dna_str[0:3]
        last_codon = dna_str[-3:]

        # Check for internal stop codons in forward frame 0 (bacterial code table 11)
        if seq_len % 3 == 0:
            protein = str(dna_seq.translate(table=11, to_stop=False))
            internal_stops = protein[:-1].count("*")
        else:
            internal_stops = -1

        # A sequence is eligible if it has the modal length and an intact coding frame
        is_eligible = (
            seq_len == modal_length
            and seq_len % 3 == 0
            and first_codon in start_codons
            and last_codon in stop_codons
            and internal_stops == 0
        )

        # Calculate mean within-cluster JC69 and raw distances (excluding itself)
        other_ids = [oid for oid in member_ids if oid != sid]
        mean_jc69 = jc_dist.loc[sid, other_ids].mean()
        mean_raw = raw_dist.loc[sid, other_ids].mean()

        outlet_id = "outlet_" + sid.split("_outlet_")[1]

        cluster_candidates.append({
            "cluster_id": cid,
            "seq_header": sid,
            "outlet_id": outlet_id,
            "length_bp": seq_len,
            "modal_length_bp": modal_length,
            "gc_content_pct": gc_pct,
            "first_codon": first_codon,
            "last_codon": last_codon,
            "internal_stops": internal_stops,
            "eligible": is_eligible,
            "mean_jc69_distance": round(mean_jc69, 6),
            "mean_raw_distance": round(mean_raw, 6),
        })

    # Rank candidates: eligible sequences first, then lowest mean JC69 distance
    cand_df = pd.DataFrame(cluster_candidates)
    cand_df = cand_df.sort_values(
        by=["eligible", "mean_jc69_distance", "seq_header"],
        ascending=[False, True, True]
    )

    best = cand_df.iloc[0]
    best_id = best["seq_header"]
    cand_df["selected"] = cand_df["seq_header"] == best_id

    for i in range(len(cand_df)):
        all_candidates.append(cand_df.iloc[i].to_dict())

    outlets = sorted(set(cand_df["outlet_id"]))

    rep_summary.append({
        "cluster_id": cid,
        "cluster_size": len(member_ids),
        "n_eligible": int(cand_df["eligible"].sum()),
        "outlets": ";".join(outlets),
        "representative_id": best_id,
        "outlet_id": best["outlet_id"],
        "length_bp": int(best["length_bp"]),
        "modal_length_bp": int(modal_length),
        "gc_content_pct": best["gc_content_pct"],
        "first_codon": best["first_codon"],
        "last_codon": best["last_codon"],
        "mean_jc69_distance": best["mean_jc69_distance"],
        "mean_raw_distance": best["mean_raw_distance"],
    })

    rep_records.append(seq_dict[best_id])

# Save tables and representative FASTA to result/
all_candidates_df = pd.DataFrame(all_candidates)
rep_summary_df = pd.DataFrame(rep_summary)

all_candidates_df.to_csv("result/all_candidates_ranking_by_cluster.csv", index=False)
rep_summary_df.to_csv("result/representative_sequences_table.csv", index=False)
SeqIO.write(rep_records, "result/representative_dna_sequences.fasta", "fasta")

print(rep_summary_df[["cluster_id", "cluster_size", "representative_id", "length_bp", "mean_jc69_distance"]])

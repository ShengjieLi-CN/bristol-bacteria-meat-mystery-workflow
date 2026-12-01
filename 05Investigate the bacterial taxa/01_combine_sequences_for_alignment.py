import os
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# Create result folder
os.makedirs("result", exist_ok=True)

# Read protein FASTA files and cluster summary in the current folder
rep_records = list(SeqIO.parse("representative_proteins.fasta", "fasta"))
ref_records = list(SeqIO.parse("reference_sequences.fasta", "fasta"))
outgroup_records = list(SeqIO.parse("outgroup_sequence.fasta", "fasta"))
orf_summary = pd.read_csv("orf_and_protein_summary.csv")

# Map representative ID to cluster ID
cluster_map = {}
for i in range(len(orf_summary)):
    sid = orf_summary.iloc[i]["representative_id"]
    cid = int(orf_summary.iloc[i]["cluster_id"])
    cluster_map[sid] = cid

combined_records = []
summary_rows = []

# Add the 5 representative protein sequences with Cluster prefix
for rec in rep_records:
    cid = cluster_map[rec.id]
    new_id = f"Cluster{cid}_{rec.id}"
    clean_rec = SeqRecord(rec.seq, id=new_id, description="")
    combined_records.append(clean_rec)
    summary_rows.append({
        "tip_label": new_id,
        "role": f"Representative (Cluster {cid})",
        "length_aa": len(rec.seq)
    })

# Add the 20 BLASTP reference sequences
for rec in ref_records:
    clean_rec = SeqRecord(rec.seq, id=rec.id, description="")
    combined_records.append(clean_rec)
    summary_rows.append({
        "tip_label": rec.id,
        "role": "Reference",
        "length_aa": len(rec.seq)
    })

# Add the outgroup sequence
for rec in outgroup_records:
    clean_rec = SeqRecord(rec.seq, id=rec.id, description="")
    combined_records.append(clean_rec)
    summary_rows.append({
        "tip_label": rec.id,
        "role": "Outgroup",
        "length_aa": len(rec.seq)
    })

# Save combined FASTA and summary table to result/
SeqIO.write(combined_records, "result/combined_26_proteins.fasta", "fasta")

summary_df = pd.DataFrame(summary_rows)
summary_df.to_csv("result/sequence_list_26.csv", index=False)

print("Total sequences combined:", len(combined_records))
print(summary_df)

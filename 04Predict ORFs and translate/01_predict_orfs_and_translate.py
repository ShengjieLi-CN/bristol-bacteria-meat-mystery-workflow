import os
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils.ProtParam import ProteinAnalysis

# Create result folder
os.makedirs("result", exist_ok=True)

# Read representative DNA sequences and cluster table in the current folder
sequences = list(SeqIO.parse("representative_dna_sequences.fasta", "fasta"))
rep_table = pd.read_csv("representative_sequences_table.csv")

# Map sequence ID to cluster ID
cluster_map = {}
for i in range(len(rep_table)):
    sid = rep_table.iloc[i]["representative_id"]
    cid = int(rep_table.iloc[i]["cluster_id"])
    cluster_map[sid] = cid

aa_sequences = []
results = []

for record in sequences:
    dna_seq = record.seq
    dna_str = str(dna_seq).upper()

    best_orf = ""
    best_frame = None
    frame_lengths = []

    # Check all three forward reading frames using bacterial genetic code (table 11)
    for frame in range(3):
        sub_seq = dna_seq[frame:]
        # Ignore leftover bases at the end if length is not divisible by 3
        trim_len = (len(sub_seq) // 3) * 3
        sub_seq = sub_seq[:trim_len]

        protein = sub_seq.translate(table=11, to_stop=False)
        fragments = str(protein).split("*")
        longest_in_frame = max(fragments, key=len)
        frame_lengths.append(len(longest_in_frame))

        if len(longest_in_frame) > len(best_orf):
            best_orf = longest_in_frame
            best_frame = frame

    # In bacteria, GTG and TTG act as alternative start codons and encode Met (M) at position 1
    first_codon = dna_str[0:3]
    last_codon = dna_str[-3:]
    if best_frame == 0 and first_codon in ["GTG", "TTG"]:
        best_orf = "M" + best_orf[1:]

    # Calculate protein properties using Biopython ProteinAnalysis
    prot = ProteinAnalysis(best_orf)

    cid = cluster_map[record.id]
    aa_record = SeqRecord(
        Seq(best_orf),
        id=record.id,
        description=f"Cluster_{cid} frame={best_frame} start={first_codon} stop={last_codon} length_aa={len(best_orf)}"
    )
    aa_sequences.append(aa_record)

    results.append({
        "cluster_id": cid,
        "representative_id": record.id,
        "dna_length_bp": len(dna_str),
        "gc_content_pct": round(gc_fraction(dna_seq) * 100, 2),
        "first_codon": first_codon,
        "last_codon": last_codon,
        "frame0_longest_aa": frame_lengths[0],
        "frame1_longest_aa": frame_lengths[1],
        "frame2_longest_aa": frame_lengths[2],
        "best_frame": best_frame,
        "protein_length_aa": len(best_orf),
        "molecular_weight_da": round(prot.molecular_weight(), 2),
        "isoelectric_point": round(prot.isoelectric_point(), 2),
        "gravy": round(prot.gravy(), 4),
    })

# Save translated protein FASTA and summary table to result/
SeqIO.write(aa_sequences, "result/representative_proteins.fasta", "fasta")

summary_df = pd.DataFrame(results)
summary_df.to_csv("result/orf_and_protein_summary.csv", index=False)

print(summary_df[["cluster_id", "representative_id", "best_frame", "frame0_longest_aa", "frame1_longest_aa", "frame2_longest_aa", "protein_length_aa"]])

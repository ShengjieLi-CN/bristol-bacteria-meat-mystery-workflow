import os
import pandas as pd
import matplotlib.pyplot as plt
from Bio import AlignIO, Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

# Create result folder
os.makedirs("result", exist_ok=True)

# 1. Load aligned protein sequences
alignment = AlignIO.read("combined_26_proteins_aligned.fasta", "fasta")

# Clean problematic characters ('?' -> 'X') as in the Biopython practical
cleaned_records = []
for record in alignment:
    cleaned_seq = Seq(str(record.seq).replace("?", "X"))
    cleaned_record = SeqRecord(
        cleaned_seq,
        id=record.id,
        name=record.name,
        description=record.description
    )
    cleaned_records.append(cleaned_record)

cleaned_alignment = MultipleSeqAlignment(cleaned_records)

# 2. Compute pairwise BLOSUM62 distance matrix
calculator = DistanceCalculator("blosum62")
dm = calculator.get_distance(cleaned_alignment)

# Save distance matrix as CSV using Pandas
dist_rows = []
for i in range(len(dm.names)):
    row = {}
    for j in range(len(dm.names)):
        row[dm.names[j]] = round(dm[i, j], 6)
    dist_rows.append(row)

dist_df = pd.DataFrame(dist_rows, index=dm.names)
dist_df.to_csv("result/blosum62_distance_matrix.csv")

# 3. Construct Neighbour-Joining (NJ) phylogenetic tree
constructor = DistanceTreeConstructor()
nj_tree = constructor.nj(dm)

# 4. Reroot the tree using Escherichia coli as outgroup
outgroup_name = "WP_195184466.1_Escherichia_coli"
outgroup = nj_tree.find_any(name=outgroup_name)
nj_tree.root_with_outgroup(outgroup)

# Split the branch between ingroup and outgroup evenly (midpoint root between them)
ingroup_terms = [
    t for t in nj_tree.get_terminals()
    if t.name != outgroup_name
]
ingroup_clade = nj_tree.common_ancestor(ingroup_terms)
ingroup_clade.name = "Ingroup"
X = ingroup_clade.branch_length
ingroup_clade.branch_length = X / 2
outgroup.branch_length = X / 2

# Clear internal 'Inner*' node labels
for clade in nj_tree.get_nonterminals():
    if clade.name != "Ingroup":
        clade.name = ""

# Order branches neatly from top to bottom
nj_tree.ladderize()

# 5. Print ASCII tree for checking
Phylo.draw_ascii(nj_tree)

# 6. Export tree in NEXUS format (and Newick)
Phylo.write(nj_tree, "result/nj_tree.nex", "nexus")
Phylo.write(nj_tree, "result/nj_tree.nwk", "newick")

# 7. Plot rooted NJ tree with aligned tip labels and cluster annotations
# Use the same cluster colours as fig2_pcoa_by_cluster.png
cluster_colors = {
    1: "#1B9E77",
    2: "#7570B3",
    3: "#E7298A",
    4: "#D99B00",
    5: "#D95F02",
}

cluster_info = {
    1: "Cluster 1 (n=22)\nLactobacillaceae",
    2: "Cluster 2 (n=17)\nStaphylococcaceae\n(Outlets 01 & 02 only)",
    3: "Cluster 3 (n=22)\nMicrococcaceae",
    4: "Cluster 4 (n=22)\nDermabacteraceae",
    5: "Cluster 5 (n=17)\nBifidobacteriaceae",
}

# Assign each tip to its cluster (0 = outgroup)
tip_to_cluster = {
    "WP_195184466.1_Escherichia_coli": 0,
    "Cluster1_seq092_outlet_08": 1,
    "WP_058011659.1_Lactiplantibacillus_plantarum": 1,
    "WP_260210480.1_Lactiplantibacillus_pentosus": 1,
    "WP_057706104.1_Lactiplantibacillus_xiangfangensis": 1,
    "WP_057807779.1_Pediococcus_ethanolidurans": 1,
    "Cluster2_seq068_outlet_01": 2,
    "WP_327759653.1_Staphylococcus_aureus": 2,
    "WP_031787941.1_Staphylococcus_argenteus": 2,
    "WP_161375408.1_Staphylococcus_epidermidis": 2,
    "WP_325889311.1_Mammaliicoccus_sciuri": 2,
    "Cluster3_seq033_outlet_05": 3,
    "WP_012751038.1_Micrococcus_luteus": 3,
    "WP_184169854.1_Micrococcus_endophyticus": 3,
    "WP_135028799.1_Micrococcus_flavus": 3,
    "WP_278856784.1_Kocuria_palustris": 3,
    "Cluster4_seq074_outlet_05": 4,
    "WP_114328543.1_Brachybacterium_alimentarium": 4,
    "WP_193116781.1_Brachybacterium_tyrofermentans": 4,
    "WP_096798595.1_Brachybacterium_ginsengisoli": 4,
    "WP_065247378.1_Dermabacter_vaginalis": 4,
    "Cluster5_seq053_outlet_02": 5,
    "WP_013582405.1_Bifidobacterium_longum": 5,
    "WP_251868742.1_Bifidobacterium_breve": 5,
    "WP_195546325.1_Bifidobacterium_adolescentis": 5,
    "WP_415694640.1_Gardnerella_vaginalis": 5,
}

def hide_labels(clade):
    return ""

def format_tip_label(name):
    if name == outgroup_name:
        return "Escherichia coli (WP_195184466.1) [Outgroup]"
    elif name.startswith("Cluster"):
        parts = name.split("_")
        cid = parts[0].replace("Cluster", "")
        seq_part = parts[1] + "_" + parts[2] + "_" + parts[3]
        return f"★ Cluster {cid} rep: {seq_part}"
    else:
        parts = name.split("_")
        acc = parts[0] + "_" + parts[1]
        species = parts[2] + " " + parts[3]
        return f"{species} ({acc})"

fig = plt.figure(figsize=(13, 9))
ax = fig.add_subplot(1, 1, 1)

# Draw tree branches first without default labels
Phylo.draw(nj_tree, axes=ax, label_func=hide_labels, do_show=False)

terminals = nj_tree.get_terminals()
max_x = max(nj_tree.distance(t) for t in terminals)
x_label = max_x + 0.025
x_bar = x_label + 0.235

# Track top and bottom y-positions for each cluster
cluster_y = {1: [], 2: [], 3: [], 4: [], 5: []}

for y, tip in enumerate(terminals, start=1):
    x_tip = nj_tree.distance(tip)
    cid = tip_to_cluster[tip.name]
    label_text = format_tip_label(tip.name)

    # Draw dotted alignment guide line from tip to aligned label column
    ax.plot([x_tip, x_label - 0.005], [y, y], linestyle=":", color="lightgrey", linewidth=0.9)

    if tip.name.startswith("Cluster"):
        col = cluster_colors[cid]
        ax.scatter(x_tip, y, color=col, s=45, zorder=5)
        ax.text(x_label, y, label_text, va="center", fontsize=9.5, fontweight="bold", color=col)
    elif cid == 0:
        ax.text(x_label, y, label_text, va="center", fontsize=9.5, fontweight="bold", color="#444444")
    else:
        ax.text(x_label, y, label_text, va="center", fontsize=9.5, color="#222222")

    if cid in cluster_y:
        cluster_y[cid].append(y)

# Lightly highlight Cluster 2 (S. aureus, restricted to outlets 01 & 02)
c2_top = min(cluster_y[2]) - 0.45
c2_bottom = max(cluster_y[2]) + 0.45
ax.axhspan(c2_top, c2_bottom, color=cluster_colors[2], alpha=0.08, zorder=0)

# Draw right-side cluster brackets and labels
for cid in [1, 2, 3, 4, 5]:
    y_top = min(cluster_y[cid]) - 0.3
    y_bottom = max(cluster_y[cid]) + 0.3
    y_mid = (y_top + y_bottom) / 2
    col = cluster_colors[cid]

    # Vertical bracket line and short horizontal caps
    ax.plot([x_bar, x_bar], [y_top, y_bottom], color=col, linewidth=2.2)
    ax.plot([x_bar - 0.006, x_bar], [y_top, y_top], color=col, linewidth=1.8)
    ax.plot([x_bar - 0.006, x_bar], [y_bottom, y_bottom], color=col, linewidth=1.8)

    ax.text(x_bar + 0.010, y_mid, cluster_info[cid], va="center", fontsize=9, fontweight="bold", color=col)

# Clean up axes appearance
ax.set_xlim(-0.01, x_bar + 0.14)
ax.set_ylim(len(terminals) + 0.8, 0.2)
ax.set_xticks([0.0, 0.1, 0.2, 0.3])
ax.set_yticks([])
ax.set_ylabel("")
ax.set_xlabel("BLOSUM62 evolutionary distance", fontsize=10)
ax.set_title("Rooted Neighbour-Joining Tree of Bacterial RpoB Protein Sequences (BLOSUM62)", fontsize=12, fontweight="bold")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)

plt.tight_layout()
plt.savefig("result/fig3_rooted_nj_tree.png", dpi=300)
plt.close()

print("Saved rooted NJ tree to result/nj_tree.nex and result/fig3_rooted_nj_tree.png")

from Bio import AlignIO
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
import matplotlib.pyplot as plt
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd

# CONFIGURATION
ALIGNED_FILE = "3cox_aligned.aln-fasta"
START_POS = 0  # First amino acid position to show
END_POS = 30  # Last amino acid position to show

AA_COLORS = {
    "A": "#6EFFEC",
    "V": "#99FF99",
    "L": "#33CC33",
    "I": "#009900",
    "M": "#FFFF00",
    "F": "#666699",
    "W": "#CC66FF",
    "P": "#FFCC99",
    "G": "#CCCCCC",
    "S": "#FF9966",
    "T": "#FFCC66",
    "C": "#FFFF66",
    "Y": "#66CCCC",
    "N": "#66CC99",
    "Q": "#339999",
    "D": "#FF3333",
    "E": "#CC0000",
    "K": "#3366CC",
    "R": "#003399",
    "H": "#6699FF",
    "-": "#FFFFFF",
}

alignment = AlignIO.read(ALIGNED_FILE, "fasta")
sub_align = alignment[:, START_POS:END_POS]
num_seqs = len(sub_align)
seq_len = sub_align.get_alignment_length()

consensus, conservation = [], []
for col in range(seq_len):
  column_chars = [rec.seq[col] for rec in sub_align if rec.seq[col] != "-"]
  if not column_chars:
    consensus.append("-")
    conservation.append(0)
    continue
  counts = pd.Series(column_chars).value_counts()
  top_aa = counts.index[0]
  freq = counts.iloc[0] / num_seqs
  consensus.append(top_aa if freq >= 0.5 else "X")
  conservation.append(freq * 100)

fig = plt.figure(figsize=(12, num_seqs * 0.45 + 3.2))
gs = gridspec.GridSpec(
    4, 1, height_ratios=[num_seqs, 0.8, 1.2, 2.2], hspace=0.18
)

# Panel A: Color-Coded Alignment
ax_aln = fig.add_subplot(gs[0])
ax_aln.set_ylim(0, num_seqs)
ax_aln.invert_yaxis()

for row_idx, record in enumerate(sub_align):
  for col_idx, aa in enumerate(record.seq):
    color = AA_COLORS.get(aa, "#FFFFFF")
    x_offset = col_idx + (col_idx // 10) * 0.3
    rect = patches.Rectangle(
        (x_offset, row_idx), 1, 1, facecolor=color, edgecolor="none"
    )
    ax_aln.add_patch(rect)
    ax_aln.text(
        x_offset + 0.5,
        row_idx + 0.55,
        aa,
        ha="center",
        va="center",
        fontsize=11,
        fontweight="bold",
        family="monospace",
    )

  res_count = len(str(record.seq).replace("-", ""))
  ax_aln.text(
      seq_len + (seq_len // 10) * 0.3 + 0.3,
      row_idx + 0.55,
      str(res_count),
      va="center",
      fontsize=10,
  )

max_x = seq_len + (seq_len // 10) * 0.3
ax_aln.set_xlim(0, max_x)
ax_aln.set_yticks(np.arange(num_seqs) + 0.5)
ax_aln.set_yticklabels(
    [rec.id.replace("_", " ") for rec in sub_align],
    fontstyle="italic",
    fontsize=11,
)
ax_aln.xaxis.tick_top()
ax_aln.set_xticks(
    [i + (i // 10) * 0.3 + 0.5 for i in range(9, seq_len, 10)]
)
ax_aln.set_xticklabels([str(i + 1) for i in range(9, seq_len, 10)])
for spine in ax_aln.spines.values():
  spine.set_visible(False)
ax_aln.tick_params(axis="y", length=0)

# Panel B: Consensus
ax_cons = fig.add_subplot(gs[1])
ax_cons.set_xlim(0, max_x)
ax_cons.set_ylim(0, 1)
for col_idx, aa in enumerate(consensus):
  x_offset = col_idx + (col_idx // 10) * 0.3
  ax_cons.text(
      x_offset + 0.5,
      0.5,
      aa,
      ha="center",
      va="center",
      fontsize=11,
      fontweight="bold",
      family="monospace",
  )
ax_cons.set_yticks([0.5])
ax_cons.set_yticklabels(["Consensus"], fontsize=11)
ax_cons.set_xticks([])
for spine in ax_cons.spines.values():
  spine.set_visible(False)
ax_cons.tick_params(axis="y", length=0)

# Panel C: Conservation
ax_bar = fig.add_subplot(gs[2])
ax_bar.set_xlim(0, max_x)
ax_bar.set_ylim(0, 100)
ax_bar.set_facecolor("#EAEAEA")
for col_idx, val in enumerate(conservation):
  x_offset = col_idx + (col_idx // 10) * 0.3
  ax_bar.bar(
      x_offset + 0.5,
      val,
      width=0.95,
      color="#F4A4A4",
      edgecolor="#333333",
      linewidth=0.5,
  )
ax_bar.set_yticks([0, 100])
ax_bar.set_yticklabels(["0%", "100%"], fontsize=8)
ax_bar.set_ylabel(
    "Conservation", rotation=0, labelpad=45, va="center", fontsize=11
)
ax_bar.set_xticks([])

# Panel D: Conservation Logo 
ax_logo = fig.add_subplot(gs[3])
LOGO_YMAX = 4.32
ax_logo.set_xlim(0, max_x)
ax_logo.set_ylim(0, LOGO_YMAX)

for col_idx in range(seq_len):
  x_offset = col_idx + (col_idx // 10) * 0.3
  col_chars = [rec.seq[col_idx] for rec in sub_align if rec.seq[col_idx] != "-"]
  if not col_chars:
    continue

  counts = pd.Series(col_chars).value_counts()
  probs = counts / num_seqs

  non_gap_probs = counts / len(col_chars)
  entropy = -(non_gap_probs * np.log2(non_gap_probs)).sum()
  total_bits = (np.log2(20) - entropy) * (len(col_chars) / num_seqs)

  sorted_items = sorted(probs.items(), key=lambda x: x[1])
  y_cursor = 0.0

  for aa, freq in sorted_items:
    letter_height = freq * total_bits
    if letter_height <= 0.02:
      continue

    tp = TextPath((0, 0), aa, size=1, prop={"weight": "bold", "family": "sans-serif"})
    bbox = tp.get_extents()
    scale_x = 0.85 / bbox.width
    scale_y = letter_height / bbox.height

    transform = (
        Affine2D()
        .translate(-bbox.xmin, -bbox.ymin)
        .scale(scale_x, scale_y)
        .translate(x_offset + 0.075, y_cursor)
    )
    patch = patches.PathPatch(
        tp.transformed(transform),
        facecolor=AA_COLORS.get(aa, "#000000"),
        edgecolor="none",
    )
    ax_logo.add_patch(patch)
    y_cursor += letter_height

ax_logo.set_ylabel(
    "Conservation logo", rotation=0, labelpad=48, va="center", fontsize=11
)
ax_logo.set_yticks([0, LOGO_YMAX])
ax_logo.set_yticklabels(["0%", "100%"], fontsize=8)
ax_logo.set_xticks([])
for spine in ["top", "right"]:
  ax_logo.spines[spine].set_visible(False)

# title for the figure
fig.suptitle("COX3 gene", fontsize=14, fontweight="bold", y=0.98)

# Save and display the figure
plt.savefig("cox3_alignment.png", dpi=300, bbox_inches="tight")
print("Saved diagram as cox3_alignment.png!")
plt.show()

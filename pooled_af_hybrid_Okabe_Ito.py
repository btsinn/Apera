import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# 1. Load dataset
df3 = pd.read_csv('pooled_population_allele_frequencies.tsv', sep='\t')

# 2. Reshape into long format
sample_cols = [f'sample{i}.AF' for i in range(1, 11)]
df_tidy = df3.melt(
    id_vars=['CHROM', 'POS', 'REF', 'ALT'],
    value_vars=sample_cols,
    var_name='Sample',
    value_name='AF',
)

# 3. Explode tri-allelic sites
expanded_rows = []
for idx, row in df_tidy.iterrows():
  alts = str(row['ALT']).split(',')
  afs = str(row['AF']).split(',')
  for alt, af in zip(alts, afs):
    expanded_rows.append({
        'POS': row['POS'],
        'REF': row['REF'],
        'ALT': alt,
        'Sample': row['Sample'],
        'AF': float(af),
    })

df_expanded = pd.DataFrame(expanded_rows)
df_expanded['Pool_Num'] = (
    df_expanded['Sample'].str.extract(r'(\d+)').astype(int)
)

# 4. Separate diallelic vs. multiallelic positions
diallelic_pos = sorted(df3[~df3['ALT'].str.contains(',')]['POS'].unique())
multiallelic_pos = sorted(df3[df3['ALT'].str.contains(',')]['POS'].unique())
unique_pools = sorted(df_expanded['Pool_Num'].unique())
all_positions = sorted(df3['POS'].unique())

# 5. Define Okabe-Ito Colorblind Palette (14 distinct colors)
okabe_ito_colors = [
    '#E69F00',
    '#56B4E9',
    '#009E73',
    '#F0E442',
    '#0072B2',
    '#D55E00',
    '#CC79A7',
    '#999999',
    '#E1BE6A',
    '#40B0A6',
    '#D16103',
    '#5C5C5C',
    '#85B22E',
    '#525252',
]

allele_color_map = {}
color_idx = 0

for pos in all_positions:
  row = df3[df3['POS'] == pos].iloc[0]
  alts = row['ALT'].split(',')
  for alt in alts:
    label = f'POS {pos} ({row["REF"]}>{alt})'
    allele_color_map[(pos, alt)] = (okabe_ito_colors[color_idx], label)
    color_idx += 1

# 6. Build Plot
fig, ax = plt.subplots(figsize=(12, 5.5), dpi=300)

bar_width = 0.06
num_cats = len(all_positions)

for pool_idx, pool in enumerate(unique_pools):
  offsets = np.linspace(
      -bar_width * (num_cats - 1) / 2, bar_width * (num_cats - 1) / 2, num_cats
  )

  for cat_idx, pos in enumerate(all_positions):
    x_pos = pool + offsets[cat_idx]
    sub = df_expanded[
        (df_expanded['Pool_Num'] == pool) & (df_expanded['POS'] == pos)
    ]

    if pos in diallelic_pos:
      # Individual Bar
      row = sub.iloc[0]
      val = row['AF']
      c, _ = allele_color_map[(pos, row['ALT'])]
      ax.bar(
          x_pos,
          val,
          width=bar_width * 0.85,
          color=c,
          edgecolor='black',
          linewidth=0.4,
      )
    else:
      # Stacked Bar for Tri-allelic positions (POS 94 & POS 270)
      bottom = 0
      for _, row in sub.iterrows():
        val = row['AF']
        c, _ = allele_color_map[(pos, row['ALT'])]
        ax.bar(
            x_pos,
            val,
            bottom=bottom,
            width=bar_width * 0.85,
            color=c,
            edgecolor='black',
            linewidth=0.4,
        )
        bottom += val

# Reference threshold line (1 individual = 1.67%)
ax.axhline(
    1 / 60,
    color='darkred',
    linestyle='--',
    linewidth=1,
    label='1 Indiv. Threshold (1.67%)',
)

# 7. Legend setup INSIDE the plot at UPPER LEFT (2 columns)
legend_elements = [
    mpatches.Patch(facecolor=color, edgecolor='black', label=label)
    for (pos, alt), (color, label) in allele_color_map.items()
]
legend_elements.append(
    plt.Line2D(
        [0],
        [0],
        color='darkred',
        linestyle='--',
        linewidth=1,
        label='1 Indiv. Threshold (1.67%)',
    )
)

ax.legend(
    handles=legend_elements,
    loc='upper left',
    fontsize=6.5,
    title='Variant Alleles',
    title_fontsize=7.5,
    ncol=2,
    framealpha=0.9,
)

ax.set_xticks(unique_pools)
ax.set_xticklabels([f'Pool {p}' for p in unique_pools], fontsize=8)
ax.set_xlabel('Population Pool', fontsize=9, labelpad=8)
ax.set_ylabel('Alternate Allele Frequency (AF)', fontsize=9, labelpad=8)

# Title excluded as requested for figure presentation
ax.set_ylim(0, 0.85)

plt.tight_layout()
plt.savefig(
    'Figure_HybridBarChart_OkabeIto_NoTitle.png', dpi=300, bbox_inches='tight'
)
plt.savefig(
    'Figure_HybridBarChart_OkabeIto_NoTitle.pdf', bbox_inches='tight'
)

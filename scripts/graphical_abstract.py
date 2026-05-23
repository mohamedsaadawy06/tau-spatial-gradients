"""
Professional graphical abstract for Molecular and Cellular Neuroscience.
Portrait format: 531 x 1328 px (h x w) at ~300 DPI = ~1.77 x 4.43 inches.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 6,
    'axes.facecolor': 'white',
    'figure.facecolor': 'white',
})

fig, axes = plt.subplots(4, 1, figsize=(1.77, 4.43), dpi=300,
                         gridspec_kw={'height_ratios': [1, 0.9, 0.9, 1.1], 'hspace': 0.35})
fig.patch.set_facecolor('white')

colors = {
    'tau': '#E65100',
    'gfap': '#d62728',
    'myelin': '#1f77b4',
    'neuron': '#9467bd',
    'text': '#333333',
    'muted': '#888888',
}

# ============ Panel 1: Title + Concept ============
ax = axes[0]
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')

# Title
ax.text(5, 9.5, 'Astrocyte spatial gradients\naround tau pathology', ha='center', fontsize=6.5,
        fontweight='bold', color=colors['text'], linespacing=1.2)

# Tissue schematic with spots
tissue = mpatches.FancyBboxPatch((0.8, 1.0), 8.4, 6.5, boxstyle="round,pad=0.2",
                                  facecolor='#FAFAFA', edgecolor='#CCCCCC', linewidth=1)
ax.add_patch(tissue)

# Visium-like grid
np.random.seed(42)
for row in range(5):
    for col in range(6):
        x = 1.8 + col * 1.2
        y = 2.0 + row * 1.15
        is_tau = np.random.random() < 0.55
        if is_tau:
            intensity = np.random.uniform(0.3, 0.85)
            c = plt.cm.Oranges(intensity)
            s = np.random.uniform(6, 12)
        else:
            c = '#D5D5D5'
            s = 5
        ax.scatter(x, y, s=s, color=c, edgecolors='none', alpha=0.85)

# Annotation
ax.annotate('pTau IF per spot', xy=(2.5, 2.5), xytext=(8.5, 8.0), ha='center', fontsize=4.5,
            color=colors['tau'], fontweight='bold',
            arrowprops=dict(arrowstyle='->', color=colors['tau'], lw=0.7))

# Gradient arrow overlay
ax.annotate('', xy=(1.5, 7.5), xytext=(8.5, 7.5),
            arrowprops=dict(arrowstyle='->', color=colors['text'], lw=1.5))
ax.text(5, 7.8, 'Distance from tau', ha='center', fontsize=4.5, color=colors['text'])

# Sample info
ax.text(5, 0.5, 'Visium_SPG_AD: 2 AD donors\nBr3880 (13K spots) + Br3854 (6K spots)',
        ha='center', fontsize=4.5, color=colors['muted'], linespacing=1.3)

# ============ Panel 2: Gradient Discovery ============
ax = axes[1]
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')

ax.text(5, 9.5, 'Spatial gradient in Br3880', ha='center', fontsize=6, fontweight='bold', color=colors['text'])

# Gradient bar
grad = np.linspace(0.1, 0.9, 100).reshape(1, -1)
ax.imshow(grad, aspect='auto', cmap=plt.cm.RdYlBu_r, extent=[2, 8, 3, 7], alpha=0.85)

# Gene labels
ax.text(2, 7.5, 'GFAP +0.38***', fontsize=5, fontweight='bold', color=colors['gfap'])
ax.text(2, 6.5, 'MBP +0.39***', fontsize=5, fontweight='bold', color=colors['myelin'])
ax.text(2, 3.0, 'GAP43 -0.17***', fontsize=5, fontweight='bold', color=colors['neuron'])
ax.text(2, 2.0, 'SLC1A2 -0.09***', fontsize=5, fontweight='bold', color=colors['neuron'])

# Direction labels on gradient
ax.text(1.5, 6.5, 'Lower\nnear tau', ha='center', fontsize=4.5, color=colors['text'])
ax.text(1.5, 3.5, 'Higher\nnear tau', ha='center', fontsize=4.5, color=colors['text'])

# Tau specificity badge
badge = mpatches.FancyBboxPatch((3, 1.0), 4, 1.2, boxstyle="round,pad=0.1",
                                 facecolor='#FFF3E0', edgecolor=colors['tau'], linewidth=0.8)
ax.add_patch(badge)
ax.text(5, 1.6, 'Tau-specific vs Abeta', ha='center', fontsize=5, fontweight='bold', color=colors['tau'])

# ============ Panel 3: Replication ============
ax = axes[2]
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')

ax.text(5, 9.5, 'Multi-donor replication', ha='center', fontsize=6, fontweight='bold', color=colors['text'])

# Mini bar chart
bar_x = [1.5, 3.5, 5.5, 7.5]
bar_h = [0.38, 0.14, 0.16, 0.24]
bar_labels = ['Br3880', 'Br3854', 'Br3873', 'Br3874']
bar_colors = [colors['gfap'], colors['gfap'], '#ff7f0e', colors['myelin']]

for xi, h, label, c in zip(bar_x, bar_h, bar_labels, bar_colors):
    ax.bar(xi, h, width=0.6, color=c, edgecolor='black', linewidth=0.5)
    ax.text(xi, h + 0.03, '***', ha='center', fontsize=5, fontweight='bold')
    ax.text(xi, -0.05, label, ha='center', fontsize=4.5)

ax.set_ylabel('GFAP rho', fontsize=5)
ax.set_ylim(0, 0.48)
ax.set_xlim(0.5, 9.5)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(0.5)
ax.spines['bottom'].set_linewidth(0.5)
ax.tick_params(axis='y', labelsize=4)
ax.set_yticks([0, 0.2, 0.4])

# VIM note
ax.text(5, 0.4, 'VIM also replicates across donors', ha='center', fontsize=4.5,
        color=colors['muted'], style='italic')

# ============ Panel 4: Conclusion ============
ax = axes[3]
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')

# Main finding box
box = mpatches.FancyBboxPatch((0.8, 2.5), 8.4, 5.5, boxstyle="round,pad=0.2",
                               facecolor='#F5F8FF', edgecolor='#1565C0', linewidth=1.2)
ax.add_patch(box)

ax.text(5, 7.5, 'GFAP gradient = robust', ha='center', fontsize=6.5, fontweight='bold', color=colors['gfap'])
ax.text(5, 6.8, 'conserved astrocyte response', ha='center', fontsize=6, color=colors['text'])

# Line
ax.plot([2, 8], [6.0, 6.0], color='#CCCCCC', linewidth=0.5)

ax.text(5, 5.3, 'Myelin (MBP) & neuronal (GAP43)\ngradients: Br3880-specific', ha='center', fontsize=5,
        color=colors['muted'], linespacing=1.3)
ax.text(5, 3.8, 'Tau-specific (not Abeta):\nconfirmed in 2 AD donors', ha='center', fontsize=5,
        color=colors['tau'], linespacing=1.3)

# Bottom tag
ax.text(5, 0.5, 'Mol Cell Neurosci | Open-access spatial transcriptomics',
        ha='center', fontsize=4, color='#BBBBBB', style='italic')

plt.savefig(r'C:\Users\MM\Desktop\gene-tau coppling\data\figures\graphical_abstract.png',
            dpi=300, facecolor='white', edgecolor='none')
plt.close()
print('Saved: graphical_abstract.png (portrait, professional)')

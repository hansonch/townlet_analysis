from matplotlib import pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import scipy.stats as stats


basedonor = 'RUES1'

df = pd.read_csv(f'./data/12donor_growthmetrics_{basedonor}.csv', header=0, delimiter= ',')

################################
# Fig 2f: Batch correlation plot

col1 = np.random.choice(range(1, 10001), size=10000, replace=False)
col2 = np.random.choice(range(1, 10001), size=10000, replace=False)

# Create the DataFrame
df_random = pd.DataFrame({'Batch 1': col1, 'Batch 2': col2})


# Initialize new columns in df_random
df_random['Spearman'] = 0.0
df_random['Pearson'] = 0.0

# Loop through each row in df_random
for i in range(len(df_random)):
    # Extract subsets
    subset1 = df.loc[(df['iter'] == df_random.iloc[i, 0]) & (df['batch'] == 1), 'growtheffect']
    subset2 = df.loc[(df['iter'] == df_random.iloc[i, 1]) & (df['batch'] == 2), 'growtheffect']
    
    # Calculate correlations
    Spearman, _ = stats.spearmanr(subset1, subset2)
    Pearson, _ = stats.pearsonr(subset1, subset2)
    
    # Store correlations in df_random
    df_random.loc[i, 'Spearman'] = Spearman
    df_random.loc[i, 'Pearson'] = Pearson


df_long = pd.melt(df_random, 
                  id_vars=df_random.columns.drop(['Spearman', 'Pearson']), 
                  value_vars=['Spearman', 'Pearson'],
                  var_name='method', 
                  value_name='correlation')

plt.figure(figsize=(2,2))
plt.rcParams['font.size'] = 8
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial']

g = sns.histplot(df_long, x='correlation', hue='method', alpha=0.4, bins=35, palette=['tab:blue', 'tab:green'])
plt.xlabel('Batch correlation')
plt.ylabel('')

sns.despine()
plt.ylim(0,plt.ylim()[1]*1.1)
ylim = plt.ylim()

dx=0.004
mval = 0.942
c = 'darkblue'
plt.axvline(mval, ls='--', c=c, lw=1.25)
plt.text(x=mval+dx, y=ylim[1]*0.93, s= f'{mval}', ha='left', c=c)


mval = 0.937
c = 'darkgreen'
plt.axvline(mval, ls='--', c=c, lw=1.5)
plt.text(x=mval+2.5*dx, y=ylim[1]*0.65, s= f'{mval}', ha='left', c=c)

ax = plt.gca()
handles, labels = ax.get_legend_handles_labels()

g.get_legend().set_title(None)
g.get_legend().set_frame_on(False)

plt.tight_layout()

ax = plt.gca()

# Set spine (axis line) linewidth
for spine in ax.spines.values():
    spine.set_linewidth(0.7)

# Set tick line width for both major and minor ticks (x and y)
ax.tick_params(axis='both', which='major', width=0.5)
ax.tick_params(axis='both', which='minor', width=0.5)

leg = g.get_legend()

if leg is not None:
    leg.set_title(None)
    leg.set_frame_on(False)

    # Loop through legend handles (colored boxes)
    for handle in leg.legendHandles:
        # Make the marker square by setting marker to a square symbol
        # But seaborn usually uses Patch objects for hue legend, so:
        if hasattr(handle, 'set_marker'):
            handle.set_marker('s')  # 's' is square marker for Line2D handles
        
        # Set the edge linewidth (border width)
        if hasattr(handle, 'set_linewidth'):
            handle.set_linewidth(0.25)
        elif hasattr(handle, 'set_edgecolor'):
            # For Patch objects (usually the case for colored boxes)
            handle.set_edgecolor('black')  # Optional: set edge color
            handle.set_linewidth(0.25)


savename = f'./fig2_12donor/plots/fig2e_batchcor_hist_random_{basedonor}.png'
plt.savefig(savename, dpi=300)
plt.savefig(savename.replace('.png','.svg'), dpi=300)

#################################
# Fig 2d: proliferation effect violin plot

df = pd.read_csv(f'./data/12donor_growthmetrics_{basedonor}.csv', header=0, delimiter= ',')
df = df[df['donor'] != basedonor]
df_sorted = df.sort_values('eta')

# Get the unique donor order from the sorted dataframe
donor_order = df_sorted['donor'].unique()

pal = sns.color_palette('muted', 11)  # deep, muted, bright, pastel, dark, colorblind, hls, husl
pal = pal.as_hex()

df2 = pd.DataFrame(data=pal, columns=['cls'])
df2['donor'] = df.donor.unique()
df2.to_csv('data/colors_12donor.csv', index=False)

plt.rcParams['font.size'] = 8
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial']

plt.figure(figsize=(4,2))
legend_colors = ['grey',tuple([0.8]*3)]
sns.violinplot(df, x='donor', y='beta0', hue='batch', split=True, inner=None, palette=legend_colors, order=donor_order, linewidth=0.3, scale='area')

plt.axhline(0, ls='--', c=(0.3,0.3,0.3), lw=1)

cticks= 0.2
plt.xticks(rotation=45, ha='center', color=tuple([cticks]*3))
plt.yticks(color=tuple([cticks]*3))
sns.despine()
plt.xlabel('')
plt.ylabel('Growth effect')

# Get the handles and labels
handles, labels = ax.get_legend_handles_labels()

# Create the legend with custom labels, position, and title
plt.legend(handles=handles, 
           labels=['1 (left)', '2 (right)'], 
           loc='upper left', 
           frameon=False, 
           title='Batch')

colors = df.cls.unique()
ax = plt.gca()

# set left colors
for i, violin in enumerate(ax.collections[0::2]):
    violin.set_facecolor(pal[i])

import matplotlib.colors as mcolors

# set right colors
for i, violin in enumerate(ax.collections[1::2]):
    alpha = 0.3
    color = pal[i]
    rgba = mcolors.to_rgba(color, alpha)
    violin.set_facecolor(rgba)

plt.tight_layout()
plt.subplots_adjust(right=0.85) 

# Baseline donor label
ax.text(1.07, 0.45, f'{basedonor}\n(baseline)', 
        transform=ax.transAxes,
        va='center',  # Vertical alignment
        ha='center',  # Horizontal alignment
        )

ax = plt.gca()

# Set spine (axis line) linewidth
for spine in ax.spines.values():
    spine.set_linewidth(0.7)

# Set tick line width for both major and minor ticks (x and y)
ax.tick_params(axis='both', which='major', width=0.5)
ax.tick_params(axis='both', which='minor', width=0.5)

leg = g.get_legend()

if leg is not None:
    leg.set_title(None)
    leg.set_frame_on(False)

    # Loop through legend handles (colored boxes)
    for handle in leg.legendHandles:
        # Make the marker square by setting marker to a square symbol
        # But seaborn usually uses Patch objects for hue legend, so:
        if hasattr(handle, 'set_marker'):
            handle.set_marker('s')  # 's' is square marker for Line2D handles
        
        # Set the edge linewidth (border width)
        if hasattr(handle, 'set_linewidth'):
            handle.set_linewidth(0.25)
        elif hasattr(handle, 'set_edgecolor'):
            # For Patch objects (usually the case for colored boxes)
            handle.set_edgecolor('black')  # Optional: set edge color
            handle.set_linewidth(0.25)

savename = f'./fig2_12donor/plots/fig2b_donorgrowth_{basedonor}.png'
plt.savefig(savename, dpi=300)
plt.savefig(savename.replace('.png','.svg'), dpi=300)
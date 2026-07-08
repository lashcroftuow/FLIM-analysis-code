#this script just needs to plot the average of the descriptive statistics for each replicate so that laz can do stats on it (a barplot per parameter i guess)

import os, re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from loguru import logger

if __name__ == '__main__':

    input_folder = r'C:\Users\LAZ\OneDrive - University of Wollongong\Honours\FLIM Analysis\FLIM_lifetime_workflow\python_results'
    output_folder = r'C:\Users\LAZ\OneDrive - University of Wollongong\Honours\FLIM Analysis\FLIM_lifetime_workflow\python_results\3_collated_reps_NSC'

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    new_rc_params = {'text.usetex': False,
    'svg.fonttype': 'none'
    }
    plt.rcParams.update(new_rc_params)

    filepaths = [[f'{root}/{name}' for name in files if 'stats_for_plotting.csv' in name] for root, dirs, files in os.walk(f'{input_folder}/')]
    filepaths = [item for sublist in filepaths for item in sublist]

    collated_data = []
    for paths in filepaths:
        paths = paths.replace('\\', '/')
        df = pd.read_csv(f'{paths}')
        df.drop([col for col in df.columns.tolist() if 'Unnamed: 0' in col], axis=1, inplace=True)
        collated_data.append(df)

    collated_data = pd.concat(collated_data)

    #just picked random colours - personalise as you please. First value is the box, second is the scatter plot colour.
    param_colour_dict = {
        'total_lt_range':['#E85D04','#FAA307'], 
        'median_liftime':['#023E8A', '#90E0EF'], 
        'iqr':['#590D22', '#FFCCD5']
    }

    #now plot all the parameters and all the treatments. 
    #You definitely won't need to plot all parameters. You can experiment here with making this only plot parameters you;re interested in. You can also experiment withplotting some treatments together and others in another group (you might not want all treatments on the same graph.)
    #can also map colours to particular parameters if you want to
    params_to_plot = ['total_lt_range', 'median_liftime', 'iqr']

    for parameter, df in collated_data.groupby('parameter'):
        if parameter in params_to_plot:
            # Exclude 'mCh' group
            df = df[df['treatment'] != 'mCh'].copy()
            df = df[df['treatment'].str.contains('HEK|NSC', case=False, na=False)].copy()
            Fig, ax = plt.subplots(figsize=(10,6))
            if parameter == 'median_liftime':
                # Plot circles
                ax = sns.scatterplot(
                    data=df, x='treatment', y='value',
                    color=param_colour_dict[parameter][1], s=150, edgecolor='black', alpha=0.9, zorder=2
                )
                plt.ylim(1.4, 2.8)
            else:
                # Original barplot + scatter for other parameters
                ax = sns.barplot(
                    data=df, x='treatment', y='value',
                    color=param_colour_dict[parameter][0], linewidth=2, edgecolor='black',
                    errcolor='black', capsize=0.2
                )
                ax = sns.scatterplot(
                    data=df, x='treatment', y='value',
                    color=param_colour_dict[parameter][1], s=150, edgecolor='black', alpha=0.9, zorder=2
                )
                
            # Calculate mean and SEM for each treatment
            stats = df.groupby('treatment')['value'].agg(['mean', 'sem']).reset_index()
            x_positions = np.arange(len(stats))

            # Draw disconnected horizontal lines for the mean
            for xpos, mean in zip(x_positions, stats['mean']):
                ax.hlines(mean, xpos-0.2, xpos+0.2, color='black', linewidth=2, zorder=4)
                ax.text(xpos, mean + 0.02, f"{mean:.2f}", color='black', ha='center', va='bottom')

            # Plot mean and SEM as horizontal lines with error bars
            ax.errorbar(
                x=x_positions,
                y=stats['mean'],
                yerr=stats['sem'],
                fmt='-', color='black', linewidth=2, capsize=5, label='Mean ± SEM', zorder=3
                )
                # Set x-ticks to match treatments
            ax.set_xticks(x_positions)
            ax.set_xticklabels(stats['treatment'], rotation=90)

        plt.title(f'{parameter}')
        plt.xlabel(f'Variant')
        plt.ylabel(f'{parameter}')
        plt.xticks(rotation=90)
        plt.savefig(os.path.join(output_folder, f'3_collated_treatments_{parameter}.png'))
        plt.savefig(os.path.join(output_folder, f'3_collated_treatments_{parameter}.svg'))
        plt.close()

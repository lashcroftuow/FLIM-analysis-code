#script which reads in multiple replicates of a FLIM treatment (one variant), interpolates the photon densities at time (ns) so they have a smooth curve, normalises the area under the curve for each treatment to 1, and then finds the average distribution of the replicates to give the distribution for that treatment. 

import os, re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from loguru import logger
from scipy.interpolate import PchipInterpolator


def read_clean_cols(input_folder, set_file):
    df = pd.DataFrame(pd.read_excel(f'{input_folder}{set_file}'))
    df = pd.read_excel(f'{input_folder}{set_file}', usecols=[0, 1])
    df.columns = ['time(ns)', 'photon_density']
    df = df[1:]
    df['time(ns)'].astype(float)
    df['filename'] = set_file
    return df

def interpolate_photon_density(df, lifetime_common):
    lifetime_raw = np.asarray(df['time(ns)'])
    photon_density_raw = np.asarray(df['photon_density'])
    pchip = PchipInterpolator(lifetime_raw, photon_density_raw, extrapolate=False)

        #to avoid it returning NaN values when the interpolation is outside of the original range, need to tell it to pad with zeros instead
    valid_range = (lifetime_common >= lifetime_raw.min()) & (lifetime_common <= lifetime_raw.max())

    photon_interp = np.full_like(lifetime_common, fill_value=0.0, dtype=float)
        #this interpolates the values onto the COMMON XAXIS WE DEFINED ABOVE
        
    photon_interp[valid_range] = pchip(lifetime_common[valid_range])
    hold = pd.DataFrame([lifetime_common, photon_interp]).T
    return photon_interp,hold

if __name__ == '__main__':

    #input your current treatment (The variant)
    var_of_interest = 'NSC WT'
    input_folder = r'C:\Users\LAZ\OneDrive - University of Wollongong\Honours\FLIM Analysis\FLIM_lifetime_workflow\raw_data' + f'\\{var_of_interest}\\'
    output_folder = r'C:\Users\LAZ\OneDrive - University of Wollongong\Honours\FLIM Analysis\FLIM_lifetime_workflow\python_results' + f'\\{var_of_interest}\\1_combine_curves\\'

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)


    #set parameters which define the limits of your data (min and max time in ns)
    min_time = 1.4
    max_time = 2.8

    new_rc_params = {'text.usetex': False,
    'svg.fonttype': 'none'
    }
    plt.rcParams.update(new_rc_params)
    #find the files in your treatment
    filepaths = [filename for filename in os.listdir(input_folder)]

    replicate_dfs = []
    replicate_dfs_truncated = []
    for i, filepath in enumerate(filepaths):
        #loop over each of the replicates and read them in, truncate them and then assign a column with replicate number. 
        df = read_clean_cols(input_folder, set_file = filepaths[i])
        df['replicate'] = f'replicate_{i+1}'
        replicate_dfs.append(df)
        #filter to match your current graphs
        df = df[(df['time(ns)']>min_time)&(df['time(ns)']<max_time)]
        replicate_dfs_truncated.append(df)
    replicate_dfs = pd.concat(replicate_dfs)
    replicate_dfs.to_csv(f'{output_folder}1_combined_replicates.csv')
    replicate_dfs_truncated = pd.concat(replicate_dfs_truncated)
    replicate_dfs_truncated.to_csv(f'{output_folder}1_combined_replicates_truncated_raw.csv')

    #in order to interpolate, we need to define a 'common lifetime x axis'. We need to get this based on all of the replicates so define that here: 
    all_lifetimes = replicate_dfs_truncated['time(ns)'].values
    lifetime_common = np.arange(all_lifetimes.min(), all_lifetimes.max(), 0.01)

    #need to interpolate each of the individual replicates so start with the first dataframe we defined above:
    interpolated_curves = []
    for replicate, df in replicate_dfs_truncated.groupby('replicate'):
        df
        photon_interp, hold = interpolate_photon_density(df, lifetime_common)

        #now, we want to normalise the area under each curve to 1. this '/' math operator essentially means: x = x/np.sum(x)
        photon_interp /= np.sum(photon_interp)
        
        hold.columns = ['time(ns)', 'interpolated_photon_density']
        hold['normalised_interped_density'] = photon_interp
        hold['replicate'] = replicate
        interpolated_curves.append(hold)

    interpolated_curves = pd.concat(interpolated_curves)
        
    # Example: df has ['replicate', 'normalised_val', 'x'] columns
    # Ensure ordering is correct
    interpolated_curves = interpolated_curves.sort_values(['time(ns)', 'replicate'])

    # Pivot so replicates become columns
    pivot_interp = interpolated_curves.pivot(index='time(ns)', columns='replicate', values='normalised_interped_density')

    # Row-wise mean across replicates
    pivot_interp['mean_normalised'] = pivot_interp.mean(axis=1)

    # If you want back in original format with mean as a new column
    pivot_interp = pivot_interp.reset_index()

    #save file
    pivot_interp.to_csv(f'{output_folder}1_{var_of_interest}_combined_interped_normed_lifetimes.csv')


    #visualise your plots. saves as svg to edit in inkscape or illustrator. 
    Fig, ax = plt.subplots()
    sns.lineplot(data=pivot_interp, x='time(ns)', y='mean_normalised', color='purple', label='Mean')
    sns.scatterplot(data=pivot_interp, x='time(ns)', y='mean_normalised', color='purple')
    # Plot each replicate if it exists
    for i in range(1, 5):  # supports up to 4 replicates
        col = f'replicate_{i}'
        if col in pivot_interp.columns:
            sns.lineplot(data=pivot_interp, x='time(ns)', y=col, label=col)
            sns.scatterplot(data=pivot_interp, x='time(ns)', y=col)
    plt.title(f'Interpolated lifetime curves for {var_of_interest}')
    plt.savefig(f'{output_folder}1_combine_interp_dist_curves.png')
    plt.savefig(f'{output_folder}1_combine_interp_dist_curves.svg')
    plt.show()
    plt.close(Fig)

# Plot only the mean curve
    Fig2, ax2 = plt.subplots()
    sns.lineplot(data=pivot_interp, x='time(ns)', y='mean_normalised', color='purple', label='Mean')
    sns.scatterplot(data=pivot_interp, x='time(ns)', y='mean_normalised', color='purple')
    plt.title(f'Mean interpolated lifetime curve for {var_of_interest}')
    plt.savefig(f'{output_folder}1_combine_interp_mean_only.png')
    plt.savefig(f'{output_folder}1_combine_interp_mean_only.svg')
    plt.show()
    plt.close(Fig2)

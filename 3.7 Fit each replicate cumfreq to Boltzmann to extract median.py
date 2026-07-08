#this script needs to truncate the data based on a percentage (not as arbitrary)
#create a cumulative sum of data to get SPREAD of data and fit this. Then use this fit to solve the equation of the line to get the expected lifetime at particular descriptive stats (interquartile range and median i.e. descriptive stats of our distribution) for each replicate
#plot these stats  on top of our data (cumsum and the original raw curve)


from scipy.optimize import curve_fit
import os, re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from loguru import logger
def boltzmann(x, bottom, top, V50, slope):
    return bottom + (top - bottom) / (1 + np.exp((V50 - x) / slope))

def truncation_filter(test_filter_val, exclude_below, combined_raw_data):
    combined_w_filter = []
    for replicate, df in combined_raw_data.groupby('replicate'):
        #trying to decide a good threshold value to exclude below
        #what is the avg background photon count at the lifetimes above our actual main signal?
        
        if test_filter_val==True:
            bground_region = np.mean(df['photon_density'][(df['time(ns)']>4)&(df['time(ns)']<5)])
            #what is the background below our main signal?
            lower_bground = np.mean(df['photon_density'][(df['time(ns)']>0)&(df['time(ns)']<1)])
            #what's the average of these two background regions
            avg = np.mean([lower_bground, bground_region])

            #print for each replicate the % that this background makes up of the total signal
            #print(f'The average background for replicate {replicate} is ' + str(avg/max(df['photon_density'])*100) + "% of the maximum photon density" )
            
            #now filter using this

            maximum_phot_dens = df['photon_density'].max()
            filter_val = exclude_below*maximum_phot_dens
            filtered_df = df[df['photon_density']>filter_val]
            combined_w_filter.append(filtered_df)

            #plot each replicate alone
            #Fig, ax = plt.subplots()
            #sns.lineplot(data=filtered_df, x='time(ns)', y='photon_density', color='rebeccapurple')
            #plt.title(f'{replicate}, filtered by {exclude_below}% of max photon density')

        #repeat the filter for the condition where you don't want to plot it
        maximum_phot_dens = df['photon_density'].max()
        filter_val = exclude_below*maximum_phot_dens
        filtered_df = df[df['photon_density']>filter_val]
        combined_w_filter.append(filtered_df)

    combined_w_filter = pd.concat(combined_w_filter)

    if test_filter_val == True:
        Fig, ax = plt.subplots()
        ax = sns.lineplot(data=combined_w_filter, x='time(ns)', y='photon_density', hue='replicate', palette='Reds')
        plt.title(f'all replicates, filtered by {exclude_below}% of max photon density')
        plt.savefig(f'{output_folder}all_replicates.svg')
    return combined_w_filter

def normalise_AUC(df):
    df = df.sort_values('time(ns)')  # ensure ascending time order     
        #convert data to arrays
    trunc_photon_dens = np.asarray(df['photon_density'])
    timescale = np.asarray(df['time(ns)'])

        #now normalise the truncated photon density array, so that the area under the curve is 1
    norm_trunc_photon_dens = trunc_photon_dens / np.sum(trunc_photon_dens)
    return timescale,norm_trunc_photon_dens

def cumulative_sum_photondens(replicate, timescale, norm_trunc_photon_dens):
    csum = np.cumsum(norm_trunc_photon_dens)
    cumsum_df = pd.DataFrame()
    cumsum_df['time(ns)'] = timescale
    cumsum_df['replicate'] = replicate
    cumsum_df['cumsum_photondensity'] = csum
    return csum,cumsum_df

def plot_cumulative_sum_single(replicate, timescale, csum):
    Fig, ax = plt.subplots()
    sns.lineplot(x=timescale, y=csum, estimator=None, color='purple')
    plt.title(f'Normalised, truncated photon density cumulative sum ({replicate})')
    plt.xlabel(f'Time (ns)')
    plt.ylabel(f'Cumulative sum')

def fit_raw_data(boltzmann, timescale, csum):
    """This function calls on the actual boltzmann algorithm function defined above. It fits your cumulative sum data to a boltzmann and then generates a smooth fitted curve using the fit parameters that are generated. Then it gives those back to you.

    Args:
        boltzmann (func): function defining the boltzmann curve and paramters
        timescale (array): x values (time in nanoseconds as an array)
        csum (array): cumulative sum values for every time value

    Returns:
        _type_: data from fit
    """

    x = timescale
    y_data = csum
    # Perform the curve fit
    params, covariance = curve_fit(boltzmann, x, y_data)

    # Extract fitted parameters
    bottom, top, v50, slope = params
        # Generate smooth x-axis for the fit (need more data points to smooth this out)
    x_fit = np.linspace(np.min(x), np.max(x), 200)
        #generate a smooth y data using our fitted x axis values and the parameters (expanded)
    y_fit = boltzmann(x_fit, *params)
    return x,y_data,params,bottom,top,v50,slope,x_fit,y_fit

def goodness_of_fit(boltzmann, x, y_data, params):
    residuals = y_data - boltzmann(x, *params)
    ss_res = np.sum(residuals**2)
    ss_tot = np.sum((y_data - np.mean(y_data))**2)
    r_squared = 1 - (ss_res / ss_tot)
    return r_squared

def plot_fits(output_folder, var_of_interest, boltzmann, goodness_of_fit, replicate, x, y_data, params, x_fit, y_fit, save_fig=False):
    """takes all the fitting output and then plots your data with a smoothed, fitted curve over the top, and the rsq value also.

    Args:
        boltzmann (_type_): _description_
        goodness_of_fit (_type_): _description_
        replicate (_type_): _description_
        x (_type_): _description_
        y_data (_type_): _description_
        params (_type_): _description_
        x_fit (_type_): _description_
        y_fit (_type_): _description_
    """
    #plots yoru data
    plt.plot(x, y_data, 'o', label=f"Rep {replicate} data", markersize=4)

        # Plot fitted curve
    plt.plot(x_fit, y_fit, '-', label=f"Rep {replicate} fit")

        # Optional: compute R²
    r_squared = goodness_of_fit(boltzmann, x, y_data, params)

    plt.title(f"Rep {replicate} — R² = {r_squared:.3f}")
    plt.legend()
    plt.xlabel("Time (ns)")
    plt.ylabel("Cumulative photon density")
    plt.savefig(f'{output_folder}replicate_fit_{var_of_interest}_{replicate}.svg')
    if save_fig ==True:
        plt.savefig(f'{output_folder}{var_of_interest}_{replicate}_fit_cumsum.png')
    plt.show()
    return r_squared

def boltzmann_solve_for_x(bottom, top, v50, slope, y):
    x = v50 - slope * np.log((top - bottom) / (y - bottom) - 1)
    return x

if __name__ == '__main__':

    #input your current treatment (The variant)
    var_of_interest = 'FL1'
    input_folder = r'C:\Users\LAZ\OneDrive - University of Wollongong\Honours\FLIM Analysis\FLIM_lifetime_workflow\python_results' + f'\\{var_of_interest}/1_combine_curves/\\'
    output_folder = r'C:\Users\LAZ\OneDrive - University of Wollongong\Honours\FLIM Analysis\FLIM_lifetime_workflow\python_results' + f'\\{var_of_interest}/2_curve_stats/'

    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    #define a numeric value here which will be what fraction of the maximum signal you want to exclude (i.e. define a filter which says at which point your data of interest begins - eg. if this value is 0.05, you exclude all data that is less that 5% of your maximum photon density).
    exclude_below = 0.005

    new_rc_params = {'text.usetex': False,
    'svg.fonttype': 'none'
    }
    plt.rcParams.update(new_rc_params)

    #read in raw data from combined replicates
    combined_raw_data = pd.read_csv(f'{input_folder}1_combined_replicates.csv')
    combined_raw_data.drop([col for col in combined_raw_data.columns.tolist() if 'Unnamed: 0' in col], axis=1, inplace=True)

    #if you toggle 'False' this section will be skipped. If you make this value True then it will proceed and essentially lets you plot each replicate and then all on the same axes to decide your exclusion filter (i.e. instead of just excluding stuff you can plot this filter and see how it looks at different exclusion values. You can Try this at a few values before deciding.) Once you've decided just run the next section and if you don't want it to plot, change this to False.
    test_filter_val = True

    combined_w_filter = truncation_filter(test_filter_val, exclude_below, combined_raw_data)


    # need to normalise the raw stuff (not the interpolated data) and find the cumulative sum
    cumsums = []
    fit_params = []
    #loop over replicates and a)normalise and turn into a cumulative sum. b) fit this c) extract stats about the lifetimes in that replicate d) plot rep-wise, and save to plot accumulated (all reps with error) data for later.
    for replicate, df in combined_w_filter.groupby('replicate'):
        timescale, norm_trunc_photon_dens = normalise_AUC(df)
        #calculate the average of the normalised truncated photon density to compare against stats computed later
        #tau_avg = np.sum(timescale * norm_trunc_photon_dens)
        #try creating a cumulative frequency distribution so we can compute IQR instead of std dev
        csum, cumsum_df = cumulative_sum_photondens(replicate, timescale, norm_trunc_photon_dens)
        plot_cumulative_sum_single(replicate, timescale, csum)
        #append to a group dataframe so we have it all together.
        cumsums.append(cumsum_df)

        #now we are goin to fit these cumulative sums to a boltzmann to get out values of interest    
        #define specific data for fitting
        x, y_data, params, bottom, top, v50, slope, x_fit, y_fit = fit_raw_data(boltzmann, timescale, csum)

        # Plot original data and output the goodness of fit
        #if you want these fits to save to your output folder change the save_fig to True
        rsquared = plot_fits(output_folder, var_of_interest, boltzmann, goodness_of_fit, replicate, x, y_data, params, x_fit, y_fit, save_fig=False)

        #now solve for quartiles: this is the x value at y= 0.25 and y=0.75. Then can use these for IQR between them.
        quartile_one = boltzmann_solve_for_x(bottom, top, v50, slope, y=0.25)
        quartile_three = boltzmann_solve_for_x(bottom, top, v50, slope, y=0.75)
        iqr = quartile_three-quartile_one

        median = boltzmann_solve_for_x(bottom, top, v50, slope, y=0.5)
        #range of lifetimes
        lt_range = boltzmann_solve_for_x(bottom, top, v50, slope, y=0.99) - boltzmann_solve_for_x(bottom, top, v50, slope, y=0.01)


        # append these parameters and stats onto a dictionary inside our list we made outside the loop, so we can access them later.
        fit_params.append({
            "bottom": bottom,
            "top": top,
            "v50": v50,
            "slope": slope,
            "R²": rsquared,
            'quartile_one':quartile_one, 
            'quartile_three':quartile_three,
            'iqr' : iqr,
            'median_liftime':median, 
            'total_lt_range':lt_range,
            "replicate": replicate,
            'treatment':var_of_interest,
                })


        

    #combine all the cumulative sum data from all reps
    cumsums = pd.concat(cumsums)
    #turn list of dictionaries into a dataframe
    fit_params = pd.DataFrame(fit_params)

    #plot all cumulative sums on the same plot so we can compare the data between reps directly
    Fig, ax = plt.subplots()
    sns.lineplot(data=cumsums, x='time(ns)', y='cumsum_photondensity', estimator=None, hue='replicate')
    plt.title(f'Normalised, truncated photon density Combined cumulative sums (all reps)')
    plt.xlabel(f'Time (ns)')
    plt.ylabel(f'Cumulative sum')

    #save data
    cumsums.to_csv(f'{output_folder}2_cumsum_vs_time_{var_of_interest}.csv')
    fit_params.to_csv(f'{output_folder}2_fit_parameters_{var_of_interest}.csv')

    #turn data into longform for plotting
    fit_results_long = fit_params.melt(
    id_vars=["replicate", "treatment"],
    var_name="parameter",
    value_name="value"
    )
    #save this. This is the one we will smoosh together with all of the treatments to plot all treatments together.
    fit_results_long.to_csv(f'{output_folder}2_{var_of_interest}_stats_for_plotting.csv')
    
    #subset for sensible parameters to plot
    plot_params = fit_results_long[fit_results_long['parameter'].isin(['median_liftime', 'iqr', 'total_lt_range'])]

    #plot a quick summary to look over (all three reps together)
    Fig, ax = plt.subplots(figsize=(5,6))
    sns.barplot(data=plot_params, x='parameter', y='value', palette='Blues', linewidth=2, edgecolor='black', capsize=0.2)
    sns.scatterplot(data=plot_params, x='parameter', y='value', palette='Blues', s=100, ax=ax)
    plt.title(f'parameter summary {var_of_interest}')
    plt.xlabel(f'Parameter')
    plt.ylabel(f'Parameter value')
    plt.savefig(f'{output_folder}2_lifetime_parameter_summary.png')



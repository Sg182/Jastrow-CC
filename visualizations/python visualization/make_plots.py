#%%
# Our libs
import sys
import pickle
import numpy as np
#from os.path import dirname, join as pjoin
from scipy.io import loadmat

sys.path.append('.../')
from plotutils import PlotAGP

%load_ext autoreload
%autoreload 2

#%% System size:
M    = 20
N    = int(M/2)

# save tag
tag = 'J1'
tag = 'J2'
tag = 'J1J2'

# save plots? set true for yes.
save_plots = False

# Dictionary to save:
read_dir = '../../outputs/'+tag+'/'+str(M)+'L'+str(N)+'P/'

#% loads data
data_loaded = loadmat(read_dir+'Final.mat')
default_rangeG = data_loaded['solutions']['range'][:,0][0][0] - 1
computed_energy = data_loaded['solutions']['E'][:,0][0].T[0]

#%% energy error
r = default_rangeG[4:]
fig, ax = PlotAGP(M, N).plt_EnergyError(
    computed_energy, label='ST-JAGP', G_range=r,
    #yaxis_range = (-0.01, .2),
    title= str(M)+' levels, '+str(N)+' pairs')

if save_plots:
    tag = 'no_reg' #''
    plotname = save_dir + \
        ("plots/"+'errE_'+tag+str(M)+'L'+str(N)+'P'+'.pdf')
    fig.savefig(plotname)     

#%% correlation error 
r = default_rangeG[4:]
fig, ax = PlotAGP(M, N).plt_EnergyCorr(
    computed_energy, label='ST-JAGP', G_range=r,
    title= str(M)+' levels, '+str(N)+' pairs')

if save_plots:
    tag = 'no_reg' #''
    plotname = save_dir + \
        ("plots/"+'corrE_'+tag+str(M)+'L'+str(N)+'P'+'.pdf')     
    fig.savefig(plotname)     
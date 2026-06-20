# Standard libraries 
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator

# Our libraries 
from getdata import AGPdata

class PlotAGP:
    """
    Facilitates making plots frequently needed for AGP related calculations.

    Args:
        NumLevels: number of levels 
        NumPairs: number of pairs    
    """

    def __init__(self, NumLevels, NumPairs):

        self.M = NumLevels
        self.N = NumPairs

        # Instantiate 'AGPdata' to get data for this system
        AGP_data = AGPdata(self.M, self.N)
        self.E_FCI  = AGP_data.E_FCI
        self.E_HF   = AGP_data.E_HF
        self.E_PBCS = AGP_data.E_PBCS
        self.G      = AGP_data.G
        self.G_Gc   = AGP_data.G_Gc
        self.G_size = len(self.G)

        # Correlation energy of PBCS
        self.corE_AGP = (self.E_PBCS - self.E_HF)/(self.E_FCI - self.E_HF)

        # Energy error of PBCS
        self.errE_AGP = (self.E_PBCS - self.E_FCI)

        # Miscellaneous constants
        self.MARKER_SIZE = 10        
        self.FONT_SIZE = 15

    def plt_EnergyError(self, energy, title = 'Energy error', label = 
    None, G_range = None, yaxis_range = None):
        """
        Plots the input energy error along with that of AGP as a function of
        G/Gc (or G).

        Args:
            energy(array): NumPy array of energy calculations. 
            title(str): the title of the plot.
            label(str): the label associated with input energy.
            G_range(array): the range of values of G_Gc(G). Must contain  
                the indices to array of G_Gc(G).
            yaxis_range (tuple): the limits of the y-axis, i,e, (min, max)

        Returns:
            'fig', 'ax' pointers of the plot.
        """ 

        # Useful variables       
        if G_range is None:
            errE_AGP = self.errE_AGP
            errE = (energy - self.E_FCI)
            zeroline = np.zeros(self.G_size)
            G_Gc = self.G_Gc

        else:
            errE_AGP = self.errE_AGP[G_range]
            errE = (energy - self.E_FCI)[G_range]
            zeroline = np.zeros(self.G_size)[G_range]
            G_Gc = self.G_Gc[G_range]

        # Makes a figure and with labels      
        fig, ax = plt.subplots()        
        ax.set(title = title)
        ax.set_xlabel(r'$G/G_c$', fontsize= self.FONT_SIZE)
        ax.set_ylabel(
            r'$ (E-E_{exact}) / \Delta \epsilon$', 
            fontsize = self.FONT_SIZE
        )

        # The constant lines
        plt.axvline(x=0, linestyle = '--', c = 'grey')        
        ax.plot(G_Gc, zeroline, linestyle = '--', c = 'grey') 

        # Plots the AGP curve. 
        ex_agp_curve = self.errE_AGP[G_range[0]:G_range[-1]+1]
        ex_G_Gc  = self.G_Gc[G_range[0]:G_range[-1]+1]
        ax.plot(ex_G_Gc, ex_agp_curve, c = 'r', label= 'AGP')
        ax.plot(G_Gc, errE_AGP, '.', markersize = self.MARKER_SIZE, c = 'r')
        
        # Make the energy plot
        ax.plot(G_Gc, errE, '.-', markersize = self.MARKER_SIZE, c = 'b')
        ax.plot(G_Gc, errE, '--', markersize = self.MARKER_SIZE, c = 'b')

        # limits the range of y-axis in the plot 
        if yaxis_range is not None:
            ax.set(ylim = yaxis_range)                

        # Defines the legend manually and puts it on the plot
        custom_lines = [
            Line2D([0], [0], marker = '.', color='r', lw=1),
            Line2D([0], [0], marker = '.', color='b', lw=1),
        ]
        ax.legend(custom_lines, ['AGP', label, '= 0'])

        # Marigins inside the figure and minor ticks
        ax.yaxis.set_minor_locator(AutoMinorLocator())
        ax.margins(x=0, y = 0.03)        

        return fig, ax


    def plt_EnergyCorr(self, energy, title = 'Correlation error', 
    label = None, G_range = None, yaxis_range = None):
        """
        Plots the input energy correlation error along with that of AGP as 
        a function of G/Gc (or G).

        Args:
            energy(array): NumPy array of energy calculations. 
            title(str): the title of the plot.
            label(str): the label associated with input energy.
            G_range(array): the range of values of G_Gc(G). Must contain  
                the indices to array of G_Gc(G).
            yaxis_range (tuple): the limits of the y-axis, i,e, (min, max)

        Returns:
            'fig', 'ax' pointers of the plot.
        """ 

        # Useful variables       
        if G_range is None:
            FCI_corr = (self.E_FCI - self.E_HF)
            corr_AGP = (self.E_PBCS - self.E_HF)/FCI_corr  
            corr_E   = (energy - self.E_HF)/FCI_corr            
            oneline  = np.ones(self.G_size)
            G_Gc = self.G_Gc

        else:
            FCI_corr = (self.E_FCI - self.E_HF)[G_range]
            corr_AGP = (self.E_PBCS[G_range] - self.E_HF[G_range])/FCI_corr                
            corr_E = ((energy - self.E_HF)[G_range])/FCI_corr     
            oneline  = np.ones(self.G_size)[G_range]
            G_Gc = self.G_Gc[G_range]

        # Makes a figure and plots the constants  
        fig, ax= plt.subplots()       
        ax.set(title = title)
        ax.set_xlabel('$G/G_c$', fontsize=self.FONT_SIZE)
        ax.set_ylabel(
            r'$ E_{c} / E_{c}^{exact}$', 
            fontsize = self.FONT_SIZE,
        ) 

        # The constant lines
        plt.axvline(x=0, linestyle = '--', c = 'grey')        
        ax.plot(G_Gc, oneline, linestyle = '--', c = 'grey')        

        # Plots the AGP curves 
        ex_agp_curve = self.corE_AGP[G_range[0]:G_range[-1]+1]
        ex_G_Gc  = self.G_Gc[G_range[0]:G_range[-1]+1]
        ax.plot(ex_G_Gc, ex_agp_curve, c = 'r', label= 'AGP')
        ax.plot(G_Gc, corr_AGP, '.', markersize = self.MARKER_SIZE, c = 'r')
        
        # Make the energy plot
        ax.plot(G_Gc, corr_E, '.-', markersize = self.MARKER_SIZE, c = 'b')

        # limits the range of y-axis in the plot 
        if yaxis_range is not None:
            ax.set(ylim = yaxis_range)                

        # Defines the legend manually and puts it on the plot
        custom_lines = [
            Line2D([0], [0], marker = '.', color='b', lw=1),            
            Line2D([0], [0], marker = '.', color='r', lw=1),
        ]
        ax.legend(custom_lines, [label, 'AGP'], loc = 4)  
        
        # Marigins inside the figure and minor ticks
        ax.yaxis.set_minor_locator(AutoMinorLocator())
        ax.margins(x=0, y = 0.012)

        return fig, ax        
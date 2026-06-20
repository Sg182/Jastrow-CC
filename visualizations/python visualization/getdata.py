from os.path import dirname, join as pjoin
from scipy.io import loadmat

class AGPdata:
    """
    Class to read AGP data from memory. These are AGP RDMs, Etas, etc. already 
    computed and stored as MATLAB data types. This class facilitates getting
    those values.

    To change the general directory of where all the data is stored, go to the
    class's attribute

    Attributes:
        M (int): Number of levels
        N (int): Number of pairs
        E_FCI  (array): precomputed FCI energies for every value of G. 
        E_HF   (array): precomputed HF energies for every value of G
        E_PBCS (array): precomputed PBCS energies for every value of G
        G (array): an array of all values of G in the pairing Hamtiltonain.
        G_Gc (array): G/Gc where Gc is the critical value of G.    

    Author: Armin Khamoshi
    Last modified: 5/15/202
    """        
    # The directory where all the data is stored. Modified the following 
    # if path has changed
    MainDir = '/home/ak88/Documents/MATLAB codes/AGP RDMs'

    def __init__(self, NumLevels, NumPairs): 
        """
        The constructor of the class.

        Args:
            NumLevels: number of levels 
            NumPairs: number of pairs
        """
        self.M = NumLevels
        self.N = NumPairs

        # Extract these info from memory
        self.E_FCI  = []
        self.E_HF   = []
        self.E_PBCS = []
        self.G      = []
        self.G_Gc   = []
        self.Load_EnergyInfo()

    def Load_eta(self, G):
        """
        Loads the precomputed array of eta for a given G from the hard-drive. 

        Args:
            G (float): the value of G.
        
        Returns:
            Eta = Numpy array of length 'NumLevels'.
        """
        
        # Define the for this specific system size
        path = self.MainDir + (
                '/' + str(self.M) + ' Levels/Etas'
        )

        # The name of the .mat file, '<filename>.mat'
        filename = ('Eta_' 
                    + str(self.M) + 'L'+ str(self.N)  + 'P_'
                    + f'{G:+.2f}' 
                    + '.mat'
        )

        # Load data
        address = pjoin(path, filename)
        data = loadmat(address)

        # Extract eta form the class
        Eta = data['Eta'][:,0]

        return Eta

    def Load_Z02(self, G):
        """
        Loads the Z02 density matrix, i.e. <P!P>, from the disk. 

        Args:
            G (float): the value of G.
        
        Returns:
            Eta = Numpy array of length 'NumLevels'.        
        """

        # Define the for this specific system size
        path = self.MainDir + (
                '/' + str(self.M) + ' Levels/RDMs/2-RDMs'
        )

        # The name of the .mat file, '<filename>.mat'
        filename = ('twoRDM_' 
                    + str(self.M) + 'L'+ str(self.N)  + 'P_'
                    + f'{G:+.2f}' 
                    + '.mat'
        )

        # Load data
        address = pjoin(path, filename)
        data = loadmat(address)

        # Extract eta form the class
        RDM = data['RDM']

        return RDM

    def Load_Z04(self, G):
        """
        Loads the Z04 density matrix, i.e. <P!P!PP>, from the disk. 

        Args:
            G (float): the value of G.
        
        Returns:
            Eta = Numpy array of length 'NumLevels'.        
        """

        # Define the for this specific system size
        path = self.MainDir + (
                '/' + str(self.M) + ' Levels/RDMs/4-RDMs'
        )

        # The name of the .mat file, '<filename>.mat'
        filename = ('fourRDM_' 
                    + str(self.M) + 'L'+ str(self.N)  + 'P_'
                    + f'{G:+.2f}' 
                    + '.mat'
        )

        # Load data
        address = pjoin(path, filename)
        data = loadmat(address)

        # Extract eta form the class
        RDM = data['RDM']

        return RDM

    def Load_Z06(self, G):
        """
        Loads the Z06 density matrix, i.e. <P!P!P!PPP>, from the disk. 

        Args:
            G (float): the value of G.
        
        Returns:
            Eta = Numpy array of length 'NumLevels'.        
        """

        # Define the for this specific system size
        path = self.MainDir + (
                '/' + str(self.M) + ' Levels/RDMs/6-RDMs'
        )

        # The name of the .mat file, '<filename>.mat'
        filename = ('sixRDM_' 
                    + str(self.M) + 'L'+ str(self.N)  + 'P_'
                    + f'{G:+.2f}' 
                    + '.mat'
        )

        # Load data
        address = pjoin(path, filename)
        data = loadmat(address)

        # Extract eta form the class
        RDM = data['RDM']

        return RDM        


    def Load_EnergyInfo(self):
        """
        Gets the FCI, HF, and PBCS energies as well as the values of G and 
        G/Gc from the hard-drive and stores them as the attributes of the 
        class.

        Args: None

        Returns:
            data(dict): The raw data dictionary read from the hard-drive. This 
                function also updates the attribute of the class automatically.
        """
        # Define the for this specific system size
        path = self.MainDir + (
                '/' + str(self.M) + ' Levels'
        )
        
        # The name of the .mat file, '<filename>.mat'
        filename = ('E_plot.mat')

        # Load data
        address = pjoin(path, filename)
        data = loadmat(address)

        # Extract data
        self.E_FCI  = data['E_FCI'][:,0]
        self.E_HF   = data['E_HF'][:,0]
        self.E_PBCS = data['E_PBCS'][:,0]
        self.G      = data['G'][:,0]
        self.G_Gc   = data['G_Gc'][:,0]

        return data
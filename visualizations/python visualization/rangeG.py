import numpy as np

def get_rangeG(M):
    """
    Returns a set of predfined values of G based on the number of 
    levels.
    """
    if M <= 12:
        return np.arange(2, 60, 3) 

    elif M == 16:     
        arr = np.array([ 2,  5,  8, 11, 14, 17, 20, 23, 26, 29, 33, 35, 37, 39, 41, 44, 47, 50, 53, 56, 59])
        return arr

    elif M == 20:
        arr = np.array([ 2,  5,  8, 11, 14, 17, 20, 23, 26, 29, 32, 34, 35, 37, 39, 41, 44, 47, 50, 53, 56, 59])        
        return arr        

    elif M == 40:
        arr = np.array([ 2,  5,  8, 11, 14, 17, 20, 23, 26, 29, 32, 33, 34, 35, 36, 37, 41, 44, 47, 50, 53, 56, 59])        
        return arr
    
    else:
        raise Exception('Undefined M')

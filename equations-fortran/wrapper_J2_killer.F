#include "fintrf.h"
#include "fintrf.h"

      subroutine mexFunction(nlhs, plhs, nrhs, prhs)
      
C-----------------------<< DECLERATIONS >>--------------------------
c     Uses the following modules:
      use utilities 
      use buildRDMs 
      use energyEq
      use residualEq

c     There will be no implicit variables in this code     
      implicit none 

C     mexFunction arguments:      
      mwPointer plhs(*), prhs(*)
      integer nlhs,nrhs
      
C     Declare your functions here:        
      mwPointer mxGetPr  
      mwPointer mxCreateDoubleScalar
      mwPointer mxCreateDoubleMatrix
      
C     Declare FORTRAN data types here:
      mwPointer in_ptr, out_ptr 
      mwSize size, dim1, dim2 

c     Variables needed for the computation:
      integer*8 na                          !Number of levels
      integer*8 np                          !Number of pairs 
      integer*8 mu, p,q,r,s                 !Loop variables:
      integer*8 id                          !To index inputs and outputs
      real*8 SystemSize(2)                  !To contain na, np from the  inputs      
      real*8 Energy                         !Temporary variable

      real*8 temp(3)
C-----------------------<< MATLAB → FORTRAN >>--------------------------
      
C     Get the pointer to an input argument of 'mexFunction',  
C     and import its content into another variable :
      
      ! The index associated with the order of inputs
      id = 0

c     Import 'Number of levels':
      id = id + 1
      in_ptr = mxGetPr(prhs(id))
      size = 2
      call mxCopyPtrToReal8(in_ptr, SystemSize, size)   
      na = Int( SystemSize(1), 8 )
      np = Int( SystemSize(2), 8 )
      NLevels = na
      NPairs = np

c     Import 'e':
      allocate(e(na))
      id = id + 1
      in_ptr = mxGetPr(prhs(id))
      size = na
      call mxCopyPtrToReal8(in_ptr, e, size)      

C     Import 'G':
      id = id + 1
      in_ptr = mxGetPr(prhs(id))
      size = 1
      call mxCopyPtrToReal8(in_ptr, G, size)            

c     Import 'eta':     
      allocate( gems(na) )
      id = id + 1 
      in_ptr = mxGetPr(prhs(id))
      size = na
      call mxCopyPtrToReal8(in_ptr, gems, size)   

c     Import 'z02':  
      allocate( z02(na,na) )
      id = id + 1
      in_ptr = mxGetPr(prhs(id))
      size = na*na
      call mxCopyPtrToReal8(in_ptr, z02, size) 

c     Import 'z04':  
      allocate( z04(na,na,na,na) ) 
      id = id + 1
      in_ptr = mxGetPr(prhs(id))
      size = na*na*na*na
      call mxCopyPtrToReal8(in_ptr, z04, size)       

c     Import 'alpha-1':
      allocate(alpha_1(na))
      id = id + 1      
      in_ptr = mxGetPr(prhs(id))
      size = na
      call mxCopyPtrToReal8(in_ptr, alpha_1, size)    

c     Import 'alpha-2':
      allocate(alpha_2(na, na))
      id = id + 1      
      in_ptr = mxGetPr(prhs(id))
      size = na*na
      call mxCopyPtrToReal8(in_ptr, alpha_2, size)              

C---------------------<< ENERGY CALCULATIONS >>-------------------------

      ! Builds the following matrices needed for computation
      call build_Gpq()
      call build_Gam()
      call build_Zt02()
      call build_Zt13()
      call build_Zt24()

      ! Computes the energy
      Energy = get_energy()

      ! Residuals for J1 equations
      allocate(residuals(na*(na-1)/2) )
      call get_J2res_Killer(Energy, residuals)

C-----------------------<< FORTRAN → MATLAB  >>-------------------------

C     Output (1):
      id = 0 
      id = id + 1 
      plhs(id) = mxCreateDoubleScalar(Energy)
      
C     Output (2):
      id = id + 1 
      dim1 = 1
      dim2 = na*(na-1)/2
      plhs(id) = mxCreateDoubleMatrix(dim1, dim2, 0) 
      out_ptr = mxGetPr(plhs(id))     
      size = dim1*dim2     
      call mxCopyReal8ToPtr(residuals, out_ptr , size)       

c     Deallocate all the dynamical variables and end the program
      call DeallocateAll()      
           
      return 
      end
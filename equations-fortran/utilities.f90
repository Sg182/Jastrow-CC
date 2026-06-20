Module utilities 

    implicit none 

    ! Some global variables
    integer*8 NLevels                               !Number of levels; PARAMETER  
    integer*8 NPairs                                !Number of pairs 
    real*8 G                                        !The order parameter. 
    real*8, allocatable:: Gpq(:,:)                  !G --> Gpq
    real*8, allocatable:: e(:)                      !Energy levels.      
    real*8, allocatable:: gems(:)                   !Array of geminals coefficients
    real*8, allocatable:: z02(:,:)                  !<P! P> RDM.
    real*8, allocatable:: z04(:,:,:,:)              !<P!P! PP> RDM.               
    real*8, allocatable:: zt02(:,:)                 !<P! P> RDM, over JAGP
    real*8, allocatable:: zt13(:,:,:)               !<P! N P> RDM over JAGP               
    real*8, allocatable:: zt24(:,:,:,:)             !<P! NN P> RDM over JAGP
    real*8, allocatable:: delt(:,:)                 !Kronecker delta as matrix
    real*8, allocatable :: alpha_1(:)               !Amplitudes of J1
    real*8, allocatable :: alpha_2(:,:)             !Amplitudes in J2    
    real*8, allocatable :: Gam(:,:)                 
    real*8, allocatable :: residuals(:)                               

    contains 

    subroutine build_Gpq()
        
        implicit none

        ! local vairables 
        integer*8 p,q

        ! allocates memeory for Gpq
        allocate(Gpq(NLevels,NLevels))

        ! Populate matrix elements
        !$omp parallel default(shared)

        !$omp do schedule(dynamic)

        do p = 1, NLevels
            do q = 1, p
                Gpq(p,q) = G*EXP(alpha_1(q)-alpha_1(p))
                Gpq(q,p) = G*EXP(alpha_1(p)-alpha_1(q))
            end do
        end do    

        !$omp end do

        !$omp end parallel           


    end subroutine build_Gpq

    subroutine build_Gam()
        
        implicit none

        ! local vairables 
        integer*8 p,q
        real*8 temp

        ! allocates memeory for Gpq
        allocate(Gam(NLevels,NLevels))
        Gam = 0.0d0

        ! Populate matrix elements
        do p = 1, NLevels
            do q = 1, p-1
                temp = 2.0d0/( (gems(p)-gems(q))*(gems(p)+gems(q)) )
                Gam(p,q) = (gems(p)**2) * temp
                Gam(q,p) = (gems(q)**2) * temp * (-1.0d0)
            end do                
        end do         


    end subroutine build_Gam

    function Z11(p) result(output)
        
        implicit none

        ! local vairables 
        integer*8 p
        real*8 output

        output = 2.0d0*Z02(p,p)

    end function Z11

    function Z22(p,q) result(output)
        
        implicit none

        ! local vairables 
        integer*8 p,q
        real*8 output

        ! Since <NpNp> = 2<Np> = 4<P!P>
        if ( p==q ) then
            output = 4.0d0*Z02(p,p)
            return 
        end if

        output = 2.0d0*(Gam(p,q)*Z02(q,q) + Gam(q,p)*Z02(p,p))
        
        return 

    end function Z22

    function Z33(p,q,r) result(output)
        
        implicit none

        ! local vairables 
        integer*8 p,q,r
        real*8 output

        ! Since <NpNp> = 2<Np> = 4<P!P>
        if (p==q .AND. p/=r) then
            output = 2.0d0*Z22(p,r)
            return 
        end if

        if (p==r .AND. p/=q) then
            output = 2.0d0*Z22(p,q)
            return 
        end if

        if (q==r .AND. p/=q) then
            output = 2.0d0*Z22(p,q)
            return 
        end if        

        if (p==q .AND. q==r) then
            output = 4.0d0*Z02(p,p)
            return 
        end if                

        output = Gam(q,p)*Z22(p,r) + Gam(p,q)*Z22(r,q)
        return 

    end function Z33    

    function Ztf02(p,q, eta) result(output)
        
        implicit none

        ! local vairables 
        integer*8 p,q
        integer*8 IndBra(1), IndKet(1)
        real*8 eta(NLevels)
        real*8 output

        IndBra = p
        IndKet = q
        output = AGPDensityMatrix(  &
            eta, NLevels, NPairs, INT(1, 8), IndBra, IndKet)

        return 

    end function Ztf02   
    
    function Ztf13(p,q,r, eta) result(output)
        
        implicit none

        ! local vairables 
        integer*8 p,q,r
        integer*8 IndBra(2), IndKet(2)
        real*8 eta(NLevels)
        real*8 output

        IndBra = (/p, q/)
        IndKet = (/q, r/)            
        output = 2.0d0*AGPDensityMatrix(  &
            eta, NLevels, NPairs, INT(2, 8), IndBra, IndKet)

        return 

    end function Ztf13   
    
    function Ztf04(p,q,r,s, eta) result(output)
        
        implicit none

        ! local vairables 
        integer*8 p,q,r,s
        integer*8 IndBra(2), IndKet(2)
        real*8 eta(NLevels)
        real*8 output

        IndBra = (/p, q/)
        IndKet = (/r, s/)            
        output = AGPDensityMatrix(  &
            eta, NLevels, NPairs, INT(2, 8), IndBra, IndKet)

        return 

    end function Ztf04       

    ! Computes any arbitary overlap <AGP|P!P!...PP...|AGP>
    Real*8 Function AGPDensityMatrix(Eta,NLevels,NPairs,LenInd,IndBra,IndKet)

        Implicit None
        
        ! Input variables
        Integer*8, Intent(In) :: NLevels, NPairs, LenInd
        Integer*8, Intent(In) :: IndBra(LenInd), IndKet(LenInd)
        Real*8, Intent(In)    :: Eta(NLevels)

        ! Intermediate variables
        !Real*8 :: PreFac, Fac
        Real*8  :: PreFac
        Integer :: I, J, I1, I2, K, M        
        Real*8  :: ESFS(NLevels,NPairs+1)
        Real*8  :: xScr(NLevels)
        Real*8  :: EtaTmp(NLevels)         
        
        ! If two indices are repeated, the density matrix is zero
        Do I = 1,LenInd
        Do J = 1,I-1
            If(IndBra(I) == IndBra(J) .or. IndKet(I) == IndKet(J)) Then
            AGPDensityMatrix = 0.0d0
            Return
            End If
        End Do
        End Do
        
        ! Dimensioning
        K = NPairs - LenInd
        M = NLevels
        
        ! Compute the prefactor.  I can dispense with the N!, right?
        ! While we're at it, zero out the Etas we're creating/destroying
        ! PreFac = Fac(NPairs)
        ! PreFac = PreFac*PreFac
        PreFac = 1.0d0

        EtaTmp = Eta
        Do I = 1,LenInd
            I1 = IndBra(I)
            I2 = IndKet(I)
            PreFac = PreFac*Eta(I1)*Eta(I2)
            EtaTmp(I1) = 0.0d0
            EtaTmp(I2) = 0.0d0
        End Do
        
        ! Set xScr
        xScr = EtaTmp*EtaTmp
        
        ! Initialize the ESF array, recur, and we're done
        ESFS = 0.0d0
        ESFS(:,1) = 1.0d0
        ESFS(1,2) = xScr(1)
        Do I = 2,M
            Do J = Max(1,I+K-M), Min(I,K)
                ESFS(I,J+1) = ESFS(I-1,J+1) + xScr(I)*ESFS(I-1,J)
            End Do
        End Do

        ! The output
        AGPDensityMatrix = PreFac*ESFS(M,K+1)
        Return
        
    End Function AGPDensityMatrix            

!------------------------------<< Kronecker delta >>-------------------------------- 

    ! Kronecker delta function without logic statements:
    function cdelt(i, j) result(retval)
        
        implicit none

        ! Variables
        integer*8 :: i,j
        integer*8 :: retval

        !Kronecker deltat:
        retval = int(( abs(i+j) - abs(i-j) )/( abs(i+j) + abs(i-j) ), 8)       
        
        return 
    end function cdelt   
    
!-----------------------<< Deallocate all dynamic variables >>------------------------    

    subroutine DeallocateAll()
        
        implicit none

        ! Deallocated all the dynamic variables only if they were allocated
        if ( allocated(e) ) then
            deallocate(e)    
        end if

        if ( allocated(Gpq) ) then
            deallocate(Gpq)    
        end if        

        if ( allocated(gems) ) then
            deallocate(gems)    
        end if

        if ( allocated(z02) ) then
            deallocate(z02)    
        end if
        
        if ( allocated(z04) ) then
            deallocate(z04)    
        end if

        if ( allocated(zt02) ) then
            deallocate(zt02)    
        end if        

        if ( allocated(zt13) ) then
            deallocate(zt13)    
        end if
        
        if ( allocated(zt24) ) then
            deallocate(zt24)    
        end if        

        if ( allocated(delt) ) then
            deallocate(delt)    
        end if                

        if ( allocated(alpha_1) ) then
            deallocate(alpha_1)    
        end if          
        
        if ( allocated(alpha_2) ) then
            deallocate(alpha_2)    
        end if                  

        if ( allocated(Gam)) then
            deallocate(Gam)    
        end if          

        if ( allocated(residuals)) then
            deallocate(residuals)    
        end if          

        return 
    end subroutine DeallocateAll    

end module utilities
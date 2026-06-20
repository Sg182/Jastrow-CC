Module buildRDMs 
    
    ! Uses the following modules:
    use utilities   

    implicit none 

    contains 

    subroutine build_Zt02()

        ! Define local variables 
        integer*8 p,q
        integer*8 IndBra(1), IndKet(1)
        real*8 eta(NLevels)

        ! Allocate RDMs:
        allocate(zt02(NLevels, NLevels))
        zt02(:,:) = 0.0d0

        ! Populate matrix elements
        !$omp parallel default(shared)

        !$omp do collapse(2) schedule(static) private(IndBra, IndKet, eta)

        do p = 1, NLevels
            do q = 1, NLevels

                ! eta(r) --> eta(r) Exp(alpha2(q,r) - alpha2(p,r))
                eta = gems(:) * EXP(alpha_2(q,:) - alpha_2(p,:)) 

                ! Computes the RDM
                IndBra = p
                IndKet = q       
                zt02(p,q) = AGPDensityMatrix( &
                    eta, NLevels, NPairs, INT(1, 8), IndBra, IndKet)
            end do
        end do

        !$omp end do

        !$omp end parallel   

        return 

    end subroutine

    subroutine build_Zt13()

        ! Define local variables 
        integer*8 p, q, r
        integer*8 IndBra(2), IndKet(2)
        real*8 eta(NLevels)

        ! Allocate RDMs:
        allocate(zt13(NLevels,NLevels,NLevels))
        zt13(:,:,:) = 0.0d0

        ! Populate matrix elements
        !$omp parallel default(shared)

        !$omp do collapse(2) schedule(static) private(IndBra, IndKet, eta)

        do p = 1, NLevels
            do q = 1, NLevels

                ! eta(r) --> eta(r) Exp(alpha2(q,r) - alpha2(p,r))
                eta = gems(:) * EXP(alpha_2(q,:) - alpha_2(p,:)) 

                ! Computes the RDM
                do r = 1, NLevels
                    IndBra = (/p, r/)
                    IndKet = (/r, q/)              
                    zt13(p, r, q) = 2.0d0*AGPDensityMatrix(  &
                        eta, NLevels, NPairs, INT(2, 8), IndBra, IndKet)
                end do
            end do
        end do

        !$omp end do

        !$omp end parallel   

        return 

    end subroutine      

    subroutine build_Zt24()

        ! Define local variables 
        integer*8 p, q, r, s
        integer*8 IndBra(3), IndKet(3)
        real*8 eta(NLevels)

        ! Allocate RDMs:
        allocate(zt24(NLevels,NLevels,NLevels,NLevels))
        zt24(:,:,:,:) = 0.0d0

        ! Populate matrix elements
        !$omp parallel default(shared)

        !$omp do collapse(3) schedule(dynamic) private(IndBra, IndKet, eta)

        do p = 1, NLevels
            do q = 1, NLevels
                do r = 1, NLevels                    
                    eta = gems(:)*EXP(alpha_2(q,:) - alpha_2(p,:)) 
                    do s = 1, r-1
                        IndBra = (/p, r, s/)
                        IndKet = (/r, s, q/)              
                        zt24(p,r,s,q) =  4.0d0*AGPDensityMatrix( &
                            eta, NLevels, NPairs, INT(3,8), IndBra, IndKet) &
                            + 2.0d0*cdelt(r,s)*zt13(p,r,q)
                    end do
                end do
            end do
        end do                

        !$omp end do

        !$omp end parallel   

        return 

    end subroutine          

    ! ! Computes any arbitary overlap <AGP|P!P!...PP...|AGP>
    ! Real*8 Function AGPDensityMatrix(Eta,NLevels,NPairs,LenInd,IndBra,IndKet)

    !     Implicit None
        
    !     ! Input variables
    !     Integer*8, Intent(In) :: NLevels, NPairs, LenInd
    !     Integer*8, Intent(In) :: IndBra(LenInd), IndKet(LenInd)
    !     Real*8, Intent(In)    :: Eta(NLevels)

    !     ! Intermediate variables
    !     !Real*8 :: PreFac, Fac
    !     Real*8  :: PreFac
    !     Integer :: I, J, I1, I2, K, M        
    !     Real*8  :: ESFS(NLevels,NPairs+1)
    !     Real*8  :: xScr(NLevels)
    !     Real*8  :: EtaTmp(NLevels)         
        
    !     ! If two indices are repeated, the density matrix is zero
    !     Do I = 1,LenInd
    !     Do J = 1,I-1
    !         If(IndBra(I) == IndBra(J) .or. IndKet(I) == IndKet(J)) Then
    !         AGPDensityMatrix = 0.0d0
    !         Return
    !         End If
    !     End Do
    !     End Do
        
    !     ! Dimensioning
    !     K = NPairs - LenInd
    !     M = NLevels
        
    !     ! Compute the prefactor.  I can dispense with the N!, right?
    !     ! While we're at it, zero out the Etas we're creating/destroying
    !     ! PreFac = Fac(NPairs)
    !     ! PreFac = PreFac*PreFac
    !     PreFac = 1.0d0

    !     EtaTmp = Eta
    !     Do I = 1,LenInd
    !         I1 = IndBra(I)
    !         I2 = IndKet(I)
    !         PreFac = PreFac*Eta(I1)*Eta(I2)
    !         EtaTmp(I1) = 0.0d0
    !         EtaTmp(I2) = 0.0d0
    !     End Do
        
    !     ! Set xScr
    !     xScr = EtaTmp*EtaTmp
        
    !     ! Initialize the ESF array, recur, and we're done
    !     ESFS = 0.0d0
    !     ESFS(:,1) = 1.0d0
    !     ESFS(1,2) = xScr(1)
    !     Do I = 2,M
    !         Do J = Max(1,I+K-M), Min(I,K)
    !             ESFS(I,J+1) = ESFS(I-1,J+1) + xScr(I)*ESFS(I-1,J)
    !         End Do
    !     End Do

    !     ! The output
    !     AGPDensityMatrix = PreFac*ESFS(M,K+1)
    !     Return
        
    ! End Function AGPDensityMatrix        

end module  
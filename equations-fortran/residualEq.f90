Module residualEq

    ! Uses the following modules:
    use utilities 

    Implicit None

    Contains

    subroutine get_J1res(energy, output)

        implicit none

        ! local variables 

        real*8, intent(in) :: Energy
        real*8, intent(out)::  output(NLevels)

        ! The residual equation for J1
        output = NpH() - Energy*Np_ev()
        
        return 

    end subroutine get_J1res

    subroutine get_J2res(energy, output)

        implicit none

        ! local variables 

        real*8, intent(in) :: Energy
        real*8, intent(out):: output(NLevels*(NLevels-1)/2)

        ! The residual equation for J2
        output = NpNqH()-Energy*NpNq_ev()
        
        return 

    end subroutine get_J2res    

    subroutine get_J1J2res(energy, output)

        implicit none

        ! local variables 

        real*8, intent(in) :: Energy
        real*8, intent(out):: output(NLevels*(NLevels+1)/2)

        ! The residual equation for J1 + J2
        output(1:NLevels) = NpH() - Energy*Np_ev()
        output(NLevels+1:size(output)) = NpNqH()-Energy*NpNq_ev()
        
        return 

    end subroutine get_J1J2res        

    subroutine get_J1J2res_PQ(energy, output)

        implicit none

        ! local variables 

        real*8, intent(in) :: Energy
        real*8, intent(out):: output(NLevels*(NLevels+1)/2)

        ! The residual equation for J1 + J2
        output(1:NLevels) = NpH() - Energy*Np_ev()
        output(NLevels+1:size(output)) = pq_qpH()-Energy*PdagpPq_ev()
        
        return 

    end subroutine get_J1J2res_PQ           
    
    subroutine get_J2res_pairhopper(energy, output)

        implicit none

        ! local variables 

        real*8, intent(in) :: Energy
        real*8, intent(out):: output(NLevels*(NLevels-1)/2)

        ! The residual equation
        output = pairhopper_H()
        
        return 

    end subroutine get_J2res_pairhopper               


    subroutine get_J2res_Killer(energy, output)

        implicit none

        ! local variables 

        real*8, intent(in) :: Energy
        real*8, intent(out):: output(NLevels*(NLevels-1)/2)

        ! The residual equation
        output = Kpq_H()
        
        return 

    end subroutine get_J2res_Killer                   

    function Np_ev()

        implicit none

        integer*8 p
        real*8 Np_ev(NLevels)

        Np_ev(:) = 0.0d0
        do p = 1, NLevels
            Np_ev(p) = 2.0d0*Z02(p,p)
        end do

        return 
        
    end function Np_ev

    function PdagpPq_ev()

        implicit none

        integer*8 p, q, mu
        real*8 PdagpPq_ev(NLevels*(NLevels-1)/2)

        PdagpPq_ev(:) = 0.0d0

        !$omp parallel default(shared)

        !$omp do schedule(dynamic) private(mu) 

        do p = 1, NLevels
            do q = 1, p-1
                mu = p*(p-1)/2 - (p - q - 1);
                PdagpPq_ev(mu) = Z02(p,q) + Z02(q,p)
            end do
        end do

        !$omp end do

        !$omp end parallel   

        return 
        
    end function PdagpPq_ev    

    function NpNq_ev()

        implicit none

        integer*8 p, q, mu
        real*8 NpNq_ev(NLevels*(NLevels-1)/2)

        NpNq_ev(:) = 0.0d0

        !$omp parallel default(shared)

        !$omp do schedule(dynamic) private(mu) 

        do p = 1, NLevels
            do q = 1, p-1
                mu = p*(p-1)/2 - (p - q - 1);
                NpNq_ev(mu) = Z22(p,q)
            end do
        end do

        !$omp end do

        !$omp end parallel   

        return 
        
    end function NpNq_ev        

    function NpH()
        
        implicit none
        
        integer*8 p,q,r
        real*8 NpH(NLevels)

        NpH(:) = 0.0d0
        
        !$omp parallel default(shared)

        !$omp do collapse(2) schedule(static) reduction(+:NpH)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                NpH(r) = NpH(r) + e(p)*Z22(r, p)
            end do
        end do        

        !$omp end do

        !$omp do collapse(3) schedule(static) reduction(+:NpH)
        
        ! 2-body contraction
        do r = 1, NLevels
            do p = 1, NLevels
                do q = 1, NLevels
                    NpH(r) = NpH(r) - Gpq(p,q)*Zt13(p,r,q)                    
                end do  
            end do            
        end do
        
        !$omp end do

        !$omp do collapse(2) schedule(static) reduction(+:NpH)

        do r = 1, NLevels
            do p = 1, NLevels
                NpH(r) = NpH(r) - 2.0d0*Gpq(r,p)*Zt02(r,p)
            end do            
        end do     

        !$omp end do

        !$omp end parallel   

        return 

    end function NpH

    function NpNqH()
        
        implicit none
        
        integer*8 p,q,r,s, mu
        real*8 NpNqH(NLevels*(NLevels-1)/2)

        NpNqH(:) = 0.0d0
        
        !$omp parallel default(shared)

        !$omp do collapse(2) schedule(dynamic) private(mu) reduction(+:NpNqH)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                do s=1, r-1
                    mu = r*(r-1)/2 - (r - s - 1)
                    NpNqH(mu) = NpNqH(mu) + e(p)*Z33(r, s, p)
                end do
            end do
        end do        

        !$omp end do

        !$omp do collapse(3) schedule(dynamic) private(mu) reduction(+:NpNqH)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                do q=1, NLevels
                    do s=1, r-1
                        mu = r*(r-1)/2 - (r - s - 1)
                        NpNqH(mu) = NpNqH(mu) - Gpq(p,q)*( & 
                            + 4*cdelt(p,s)*cdelt(r,s)*zt02(p,q) &
                            + 2*cdelt(p,s)*zt13(p,r,q) &
                            + 2*cdelt(p,r)*zt13(p,s,q) &
                            + zt24(p,r,s,q) & 
                        )
                    end do
                end do
            end do
        end do        

        !$omp end do        

        !$omp end parallel   

        return 

    end function NpNqH


    function pq_qpH() result(output)
        
        implicit none
        
        integer*8 p,q,r,s, mu
        real*8 eta(NLevels)
        real*8 output(NLevels*(NLevels-1)/2)

        real*8 beta

        output(:) = 0.0d0
        
        !$omp parallel default(shared)

        !$omp do collapse(2) schedule(dynamic) private(mu) reduction(+:output)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                do s=1, r-1
                    mu = r*(r-1)/2 - (r - s - 1)
                    output(mu) = output(mu) + 2.0d0*e(p)*( &
                        + Z04(r,p,p,s) &
                        + cdelt(p,s)*Z02(r,s) &
                        + Z04(s,p,p,r) & 
                        + cdelt(p,r)*Z02(s,r) &

                    )
                end do
            end do
        end do        

        !$omp end do        

        !$omp do collapse(3) schedule(dynamic) private(mu,eta,beta) reduction(+:output)        

        do r=1, NLevels
            do p=1, NLevels
                do q=1, NLevels
                    eta = gems(:) * EXP(alpha_2(q,:) - alpha_2(p,:))
                    do s=1, r-1

                        ! Computes Beta{pq}{rs} = J(qs-ps)/J(qr-pr)
                        beta = alpha_2(q,s)-alpha_2(p,s) - &
                            (alpha_2(q,r)-alpha_2(p,r))
                        beta = EXP(beta)

                        ! Forms the output
                        mu = r*(r-1)/2 - (r - s - 1)
                        output(mu) = output(mu) - Gpq(p,q)*( & 
                        + cdelt(p,r)*ztf02(q,s, eta)/beta & 
                        - cdelt(p,r)*ztf13(q,p,s, eta)/beta & 
                        + ztf04(p,s,q,r, eta)/beta &  
                        + cdelt(p,s)*ztf02(q,r, eta)*beta & 
                        - cdelt(p,s)*ztf13(q,p,r, eta)*beta & 
                        + ztf04(p,r,q,s, eta)*beta &
                        )
                    end do
                end do
            end do
        end do                

        !$omp end do        

        !$omp end parallel   

        return 

    end function pq_qpH    


    function pairhopper_H() result(output)
        
        implicit none
        
        integer*8 p,q,r,s, mu
        real*8 eta(NLevels)
        real*8 beta
        real*8 output(NLevels*(NLevels-1)/2)

        output(:) = 0.0d0
        
        !$omp parallel default(shared)

        !$omp do collapse(2) schedule(dynamic) private(mu) reduction(+:output)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                do s=1, r-1
                    mu = r*(r-1)/2 - (r - s - 1)
                    output(mu) = output(mu) - 2.0d0*e(p)*( &
                        + cdelt(p,r)*Z02(p,s) &                    
                        - cdelt(p,s)*Z02(p,r) &
                    )
                end do
            end do
        end do        

        !$omp end do        

        !$omp do collapse(3) schedule(dynamic) private(mu,eta,beta) reduction(+:output)
        
        do r=1, NLevels
            do p=1, NLevels
                do q=1, NLevels
                    eta = gems(:) * EXP(alpha_2(q,:) - alpha_2(p,:))
                    do s=1, r-1

                        ! Computes Beta{pq}{rs} = J(qs-ps)/J(qr-pr)
                        beta = alpha_2(q,s)-alpha_2(p,s) - &
                            (alpha_2(q,r)-alpha_2(p,r))
                        beta = EXP(beta)

                        ! Forms the output
                        mu = r*(r-1)/2 - (r - s - 1)
                        output(mu) = output(mu) + Gpq(p,q)*( & 
                        - cdelt(p,s)*ztf02(q,r, eta)*beta & 
                        + cdelt(p,s)*ztf13(q,p,r, eta)*beta & 
                        - ztf04(p,r,q,s, eta)*beta &         
                        + cdelt(p,r)*ztf02(q,s, eta)/beta & 
                        - cdelt(p,r)*ztf13(q,p,s, eta)/beta & 
                        + ztf04(p,s,q,r, eta)/beta &        
                        )
                    end do
                end do
            end do
        end do        

        !$omp end do                

        !$omp end parallel   

        return 

    end function pairhopper_H        


    function Kpq_H() result(output)
        
        implicit none
        
        integer*8 p,q,r,s, mu
        real*8 eta(NLevels)
        real*8 beta
        real*8 output(NLevels*(NLevels-1)/2)

        output(:) = 0.0d0
        
        !$omp parallel default(shared)

        !*********************
        ! 1-body contraction
        !*********************
        !$omp do collapse(2) schedule(dynamic) private(mu) reduction(+:output)
        
        do r=1, NLevels
            do p=1, NLevels
                do s=1, r-1
                    mu = r*(r-1)/2 - (r - s - 1)
                    output(mu) = output(mu) + (0.50d0)*e(p)*( &
                        + 4*cdelt(p,r)*Z02(p,s)*(gems(s)*gems(s)) &
                        + 4*cdelt(p,s)*Z02(p,r)*(gems(r)*gems(r)) &
                        + 4*Z04(r,p,p,s)*(gems(r)*gems(r)) &
                        + 4*Z04(r,p,p,s)*(gems(s)*gems(s)) &
                        - Z22(p,r)*(gems(r)*gems(s)) &
                        - Z22(p,s)*(gems(r)*gems(s)) &
                        + Z33(p,r,s)*(gems(r)*gems(s)) &
                    )
                end do
            end do
        end do        

        !$omp end do        


        !*********************
        ! 2-body contraction
        !*********************
        ! eta(r)^2 <r!s H> + eta(s)^2 <s!r H>
        !$omp do collapse(3) schedule(dynamic) private(mu,eta,beta) reduction(+:output)
        
        do r=1, NLevels
            do p=1, NLevels
                do q=1, NLevels
                    eta = gems(:) * EXP(alpha_2(q,:) - alpha_2(p,:))
                    do s=1, r-1

                        ! Computes Beta{pq}{rs} = J(qs-ps)/J(qr-pr)
                        beta = alpha_2(q,s)-alpha_2(p,s) - &
                            (alpha_2(q,r)-alpha_2(p,r))
                        beta = EXP(beta)

                        ! Flatten index
                        mu = r*(r-1)/2 - (r - s - 1)

                        ! Output
                        output(mu) = output(mu)-(gems(r)*gems(r))*( & 
                        + cdelt(p,s)*ztf02(q,r, eta) & 
                        - cdelt(p,s)*ztf13(q,p,r, eta) & 
                        + ztf04(p,r,q,s, eta) &  
                        )*Gpq(p,q)*beta & 
                        -(gems(s)*gems(s))*( & 
                        + cdelt(p,r)*ztf02(q,s, eta) & 
                        - cdelt(p,r)*ztf13(q,p,s, eta) & 
                        + ztf04(p,s,q,r, eta) &        
                        )*Gpq(p,q)/beta
                    end do
                end do
            end do
        end do        

        !$omp end do                

        ! (1/2) eta(r)*eta(s) <NpNq H>
        !$omp do collapse(3) schedule(dynamic) private(mu) reduction(+:output)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                do q=1, NLevels
                    do s=1, r-1
                        mu = r*(r-1)/2 - (r - s - 1)
                        output(mu) = output(mu) - Gpq(p,q)*( & 
                            + 4*cdelt(p,s)*cdelt(r,s)*zt02(q,r) &
                            + 2*cdelt(p,s)*zt13(p,r,q) &
                            + 2*cdelt(p,r)*zt13(p,s,q) &
                            + zt24(p,r,s,q) & 
                        )*gems(r)*gems(s)/2.0d0
                    end do
                end do
            end do
        end do        

        !$omp end do                

        ! (1/2) eta(r)*eta(s) < -Nr-Ns H >
        !$omp do collapse(3) schedule(dynamic) private(mu) reduction(+:output)
        
        ! 1-body contraction
        do r=1, NLevels
            do p=1, NLevels
                do q=1, NLevels
                    do s=1, r-1
                        mu = r*(r-1)/2 - (r - s - 1)
                        output(mu) = output(mu) + Gpq(p,q)*(& 
                        + 2*cdelt(p,r)*zt02(p,q) + zt13(p,r,q) &
                        + 2*cdelt(p,s)*zt02(p,q) + zt13(p,s,q) &
                        )*gems(r)*gems(s)/2.0d0
                    end do
                end do
            end do
        end do        

        !$omp end do  

        !$omp end parallel   

        return 

    end function Kpq_H            

end module residualEq    
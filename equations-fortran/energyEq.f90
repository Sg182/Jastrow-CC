Module energyEq

    ! Uses the following modules:
    use utilities      

    Implicit None

    Contains

        function get_energy() result(Energy)
            
            implicit none
            
            ! Define local variables             
            integer*8 p,q

            ! output
            real*8 Energy

            !$omp parallel default(shared)

            !$omp single
      
            Energy = 0.0d0
      
            !$omp end single
            
      
            !$omp do schedule(static) reduction(+:Energy)
            
            do p=1, NLevels
                Energy = Energy + ( &
                    2 * e(p) * Z02(p, p)&
                )
            end do

            !$omp end do

            !$omp do collapse(2) schedule(static) reduction(+:Energy)

            do p=1, NLevels
                do q=1, NLevels

                    Energy = Energy - Gpq(p,q)*Zt02(p, q)
                    
                end do                
            end do            
            
            !$omp end do

            !$omp end parallel     

            return 
            
        end function get_energy


end module energyEq
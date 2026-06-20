mex FFLAGS="\$FFLAGS -fopenmp" LDFLAGS="\$LDFLAGS -fopenmp" -c utilities.f90 buildRDMs.f90 energyEq.f90 residualEq.f90;
mex wrapper_J1.F utilities.o buildRDMs.o energyEq.o residualEq.o
mex wrapper_J2.F utilities.o buildRDMs.o energyEq.o residualEq.o
mex wrapper_J1J2.F utilities.o buildRDMs.o energyEq.o residualEq.o
mex wrapper_J1J2_PQ.F utilities.o buildRDMs.o energyEq.o residualEq.o
mex wrapper_J2_pairhopper.F utilities.o buildRDMs.o energyEq.o residualEq.o
mex wrapper_J2_killer.F utilities.o buildRDMs.o energyEq.o residualEq.o

% Removes useless files
!rm *.o *mod

clc
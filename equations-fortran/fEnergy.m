function output = fEnergy(eta, z02, z04, Eps, N, G, J1_amps, J2_amps)

% Gets the system size
M = length(eta);

% Computes the energy by calling the wrapper of J1. (This is the cheapest)
[output, ~] = wrapper_J1([M, N], Eps, G, eta, z02, z04, J1_amps, J2_amps);
end